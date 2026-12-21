struct AnalyticZernike{T,M<:AbstractMatrix{T},I<:AbstractMatrix{Int}} <: AbstractMatrix{T}
    polar::M
    orders::I
    normalization::M
    cache::M
    normalized::Bool
end

Base.size(a::AnalyticZernike) = (size(a.polar, 1), size(a.orders, 1))
Base.similar(a::AnalyticZernike, ::Type{T}, dims::Dims) where {T} = similar(a.polar, T, dims)
Base.dataids(a::AnalyticZernike) = (Base.dataids(a.polar)..., Base.dataids(a.orders)...,
    Base.dataids(a.normalization)..., Base.dataids(a.cache)...)

# r^m P_k^(0,m)(2r²-1), k=(n-m)/2. No factorials or radial tables.
@inline function _radial_jacobi(r::T, n, m) where {T}
    k = (n - m) ÷ 2
    a = r^m
    k == 0 && return a
    x = 2*r*r - one(T)
    b = a * ((m+2)*x - m) / 2
    for j in 2:k
        h = 2j + m
        u = (h-1) * (h*(h-2)*x - m*m)
        v = 2*(j-1)*(j+m-1)*h
        a, b = b, (u*b - v*a) / (2*j*(j+m)*(h-2))
    end
    return b
end

@inline function _zernike_entry(i, j, polar, orders, normalization, cache)
    @inbounds begin
        slot = orders[j, 3]
        slot > 0 && return cache[i, slot]
        r, theta = polar[i, 1], polar[i, 2]
        n, m = orders[j, 1], orders[j, 2]
        value = zero(r)
        if r >= zero(r)
            angle = abs(m)*theta
            value = _radial_jacobi(r, n, abs(m)) * (m < 0 ? sin(angle) : cos(angle))
        end
        # The sampled optic centers the entire masked column, including exterior zeros.
        return (value * normalization[j, 1] - normalization[j, 2]) / normalization[j, 3]
    end
end

function Base.getindex(a::AnalyticZernike, i::Int, j::Int)
    @boundscheck checkbounds(a, i, j)
    return _zernike_entry(i, j, a.polar, a.orders, a.normalization, a.cache)
end

"""
    prepare_zernike_map(tel, basis::ZernikeOpticBasis; cached=Int[])

Borrow no telescope storage. Freeze polar pupil coordinates, radial and angular
orders, and population normalization. Optionally retain selected one-based
column positions in the supplied order. Apply the map and its adjoint with
mul! on the telescope device. The sampled optic remains the default.
"""
function prepare_zernike_map(tel::Telescope, basis::ZernikeOpticBasis; cached=Int[])
    prototype = pupil_reflectivity(tel)
    T = eltype(prototype)
    n, k = tel.params.resolution, length(basis.mode_ids)
    allunique(cached) && all(i -> i isa Integer && 1 <= i <= k, cached) ||
        throw(InvalidConfiguration("invalid cached mode positions"))
    isfinite(T(basis.scale)) || throw(InvalidConfiguration("nonfinite modal scale"))
    pupil = vec(Array(pupil_mask(tel)))
    any(pupil) || throw(InvalidConfiguration("empty Zernike support"))
    polar = zeros(T, n*n, 2)
    for i in eachindex(pupil)
        x = (2mod(i-1, n) + 1 - n) / n
        y = (2div(i-1, n) + 1 - n) / n
        polar[i, 1] = pupil[i] ? hypot(x, y) : -1
        polar[i, 2] = atan(y, x)
    end
    orders = zeros(Int, k, 3)
    normdata = zeros(T, k, 3)
    cache = zeros(T, n*n, length(cached))
    column = zeros(T, n*n)
    for (j, id) in enumerate(basis.mode_ids)
        orders[j, 1], orders[j, 2] = _sequential_zernike_nm(id)
        normdata[j, 1] = basis.scale
        normdata[j, 3] = one(T)
        slot = findfirst(==(j), cached)
        if basis.normalize_modes || !isnothing(slot)
            for i in eachindex(column)
                column[i] = _zernike_entry(i, j, polar, orders, normdata, cache)
            end
            if basis.normalize_modes
                values = column[pupil]
                σ = std(values; corrected=false)
                normdata[j, 2] = mean(values)
                normdata[j, 3] = σ > eps(T) ? σ : one(T)
            end
            if !isnothing(slot)
                cache[:, slot] .= (column .- normdata[j, 2]) ./ normdata[j, 3]
                orders[j, 3] = slot
            end
        end
    end
    all(isfinite, normdata) && all(isfinite, cache) ||
        throw(InvalidConfiguration("invalid Zernike normalization"))
    upload(a) = copyto!(similar(prototype, eltype(a), size(a)), a)
    return AnalyticZernike(upload(polar), upload(orders), upload(normdata), upload(cache), basis.normalize_modes)
end

@inline function _zernike_row(i, x, polar, orders, normalization, cache, transposed)
    acc = zero(eltype(x))
    @inbounds for j in eachindex(x)
        row, col = transposed ? (j, i) : (i, j)
        acc += x[j] * _zernike_entry(row, col, polar, orders, normalization, cache)
    end
    return acc
end

@kernel function _zernike_kernel!(y, x, polar, orders, normalization, cache, transposed)
    i = @index(Global, Linear)
    @inbounds y[i] = _zernike_row(i, x, polar, orders, normalization, cache, transposed)
end

function _zernike_mul!(y, a, x, transposed)
    Base.require_one_based_indexing(y, x)
    size(a) == (transposed ? (length(x), length(y)) : (length(y), length(x))) ||
        throw(DimensionMismatchError("Zernike dimensions"))
    compute_device(y) == compute_device(x) == compute_device(a.polar) ||
        throw(InvalidConfiguration("Zernike device mismatch"))
    (Base.mightalias(y, x) || Base.mightalias(y, a)) &&
        throw(InvalidConfiguration("aliased Zernike output"))
    args = (x, a.polar, a.orders, a.normalization, a.cache, transposed)
    style = execution_style(y)
    if style isa ScalarCPUStyle
        for i in eachindex(y)
            y[i] = _zernike_row(i, args...)
        end
    else
        launch_kernel!(style, _zernike_kernel!, y, args...; ndrange=length(y))
    end
    return y
end

LinearAlgebra.mul!(y::AbstractVector{T}, a::AnalyticZernike{T}, x::AbstractVector{T}) where {T} =
    _zernike_mul!(y, a, x, false)
LinearAlgebra.mul!(y::AbstractVector{T}, a::Adjoint{T,<:AnalyticZernike{T}}, x::AbstractVector{T}) where {T} =
    _zernike_mul!(y, parent(a), x, true)

"""Construct a modal optic using a prepared Zernike map with matching pupil geometry."""
function ModalControllableOptic(tel::Telescope, a::AnalyticZernike{T}; labels=:zernike) where {T}
    prototype = pupil_reflectivity(tel)
    length(prototype) == size(a, 1) && eltype(prototype) === T &&
        compute_device(prototype) == compute_device(a.polar) ||
        throw(InvalidConfiguration("incompatible Zernike map"))
    all((view(a.polar, :, 1) .>= zero(T)) .== vec(pupil_mask(tel))) ||
        throw(InvalidConfiguration("Zernike pupil support mismatch"))
    opd = fill!(similar(prototype), zero(T))
    coefs = fill!(similar(prototype, size(a, 2)), zero(T))
    state = ModalControllableOpticState(opd, vec(opd), a, coefs)
    params = ModalControllableOpticParams(_validate_modal_labels(labels, size(a, 2)), a.normalized)
    return ModalControllableOptic{typeof(params),typeof(state),typeof(backend(tel))}(params, state)
end
