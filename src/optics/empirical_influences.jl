# Coordinates are already registered on the OPD grid. A zero border keeps
# bilinear translation continuous when a footprint crosses a pixel boundary.
struct _EmpiricalBasis{T}
    padded::FixedSizeMatrixDefault{T}
    centers::FixedSizeMatrixDefault{Float64}
    support::FixedSizeMatrixDefault{Bool}
end

function _empirical_basis(kernel::AbstractMatrix{<:Real}, centers::AbstractMatrix{<:Real},
        support::AbstractMatrix{Bool}, ::Type{T}) where {T<:Union{Float32,Float64}}
    Base.require_one_based_indexing(kernel, centers, support)
    all(a -> execution_style(a) isa ScalarCPUStyle, (kernel, centers, support)) ||
        throw(UnsupportedAlgorithm("empirical influence preparation requires CPU arrays"))
    all(isodd, size(kernel)) && size(centers, 1) == 2 && size(centers, 2) > 0 &&
        size(support, 1) == size(support, 2) && any(support) ||
        throw(DimensionMismatchError("expected an odd kernel, 2 × sites and square support"))
    padded = zeros(T, size(kernel, 1)+2, size(kernel, 2)+2)
    padded[2:end-1, 2:end-1] .= kernel
    positions = Matrix{Float64}(centers)
    all(isfinite, padded) && any(!iszero, padded) && all(isfinite, positions) ||
        throw(InvalidConfiguration("invalid empirical kernel or actuator centers"))
    return _EmpiricalBasis{T}(FixedSizeMatrixDefault(padded),
        FixedSizeMatrixDefault(positions), FixedSizeMatrixDefault(Matrix(support)))
end

@inline function _footprint(B::_EmpiricalBasis{T}, k) where {T}
    # The fractional displacement is constant over a translated kernel.
    axes = ntuple(2) do axis
        n = size(B.support, axis)
        width = size(B.padded, axis)
        center = clamp(B.centers[axis, k], -width, n+width)
        anchor = ceil(Int, center)
        shift = (width+1)÷2 - anchor
        pixels = max(1, 1-shift):min(n, width-1-shift)
        (; pixels, shift, weight=T(anchor-center))
    end
    return (; pixels=CartesianIndices((axes[1].pixels, axes[2].pixels)),
        shift=CartesianIndex(axes[1].shift, axes[2].shift),
        x=axes[1].weight, y=axes[2].weight)
end

@inline function _empirical_sample(B::_EmpiricalBasis{T}, window, pixel) where {T}
    @inbounds B.support[pixel] || return zero(T)
    K = B.padded
    i, j = Tuple(pixel + window.shift)
    x, y = window.x, window.y
    # Both interpolation endpoints are within the padded kernel by construction.
    @inbounds return (1-y) * ((1-x)*K[i, j] + x*K[i+1, j]) +
        y * ((1-x)*K[i, j+1] + x*K[i+1, j+1])
end

"""
    empirical_influence_basis(kernel, centers; support, T=Float64)

Translate a signed, odd-sized 2D kernel to each column of the 2 × sites
matrix of one-based pixel centers. Both use the OPD array's axis order and
pixel spacing. Use bilinear interpolation, zero extension and a square
Boolean sample mask. Centers may lie outside the pupil. Return a sparse CPU
matrix B with one row per column-major pixel, suitable for calibration.
"""
function empirical_influence_basis(kernel, centers; support, T=Float64)
    B = _empirical_basis(kernel, centers, support, T)
    rows, cols, values = Int[], Int[], T[]
    index = LinearIndices(B.support)
    for k in axes(B.centers, 2)
        window = _footprint(B, k)
        for p in window.pixels
            value = _empirical_sample(B, window, p)
            iszero(value) && continue
            push!(rows, index[p])
            push!(cols, k)
            push!(values, value)
        end
    end
    return sparse(rows, cols, values, length(support), size(centers, 2))
end

struct EmpiricalMap{T} <: AbstractMatrix{T}
    basis::_EmpiricalBasis{T}
    starts::FixedSizeVectorDefault{Int}
    sites::FixedSizeVectorDefault{Int}
    coefficients::FixedSizeVectorDefault{T}
    piston::FixedSizeVectorDefault{T}
    mixed::FixedSizeVectorDefault{T}
end

Base.size(M::EmpiricalMap) = (length(M.basis.support), length(M.starts)-1)
Base.dataids(M::EmpiricalMap) = (Base.dataids(M.basis.padded)...,
    Base.dataids(M.basis.centers)..., Base.dataids(M.basis.support)...,
    Base.dataids(M.starts)..., Base.dataids(M.sites)...,
    Base.dataids(M.coefficients)..., Base.dataids(M.piston)..., Base.dataids(M.mixed)...)
execution_style(::EmpiricalMap) = ScalarCPUStyle()
backend(::EmpiricalMap) = CPUBackend()
compute_device(::EmpiricalMap) = HostComputeDevice()
_entries(M::EmpiricalMap, j) = M.starts[j]:(M.starts[j+1]-1)

function Base.getindex(M::EmpiricalMap{T}, row::Int, j::Int) where {T}
    @boundscheck checkbounds(M, row, j)
    p = CartesianIndices(M.basis.support)[row]
    value = M.basis.support[row] ? M.piston[j] : zero(T)
    for a in _entries(M, j)
        k = M.sites[a]
        window = _footprint(M.basis, k)
        p in window.pixels || continue
        value += M.coefficients[a] * _empirical_sample(M.basis, window, p)
    end
    return value
end

"""
    prepare_empirical_influences(kernel, centers, coupling; support, piston=nothing, T=Float64)

Prepare the single-writer CPU operator B C and its adjoint without retaining
the translated columns of [`empirical_influence_basis`](@ref). C is a real
sparse sites × physical commands matrix. Its columns follow the mirror's
command order. For a dimensionless kernel use coefficients in metres OPD per
input unit. An optional `piston` vector adds the calibrated per-command
constant over the support in those same units. Translation and support are
already registered. Supply the result to `MeasuredInfluenceFunctions` with
identity misregistration. Preparation and
mirror construction each snapshot the coefficients and allocate private scratch.
"""
function prepare_empirical_influences(kernel, centers, coupling::SparseMatrixCSC{<:Real};
        support, piston=nothing, T=Float64)
    B = _empirical_basis(kernel, centers, support, T)
    size(coupling, 1) == size(centers, 2) && size(coupling, 2) > 0 ||
        throw(DimensionMismatchError("expected sites × commands mixing matrix"))
    n = size(coupling, 2)
    if !isnothing(piston)
        piston isa AbstractVector{<:Real} && length(piston) == n ||
            throw(DimensionMismatchError("expected one piston per command"))
        Base.require_one_based_indexing(piston)
        execution_style(piston) isa ScalarCPUStyle ||
            throw(UnsupportedAlgorithm("expected CPU piston coefficients"))
    end
    offsets = isnothing(piston) ? zeros(T, n) : Vector{T}(piston)
    all(isfinite, offsets) || throw(InvalidConfiguration("nonfinite piston"))
    values = T.(nonzeros(coupling))
    all(isfinite, values) || throw(InvalidConfiguration("nonfinite mixing coefficient"))
    return EmpiricalMap(B, FixedSizeVectorDefault(Int.(coupling.colptr)),
        FixedSizeVectorDefault(Int.(rowvals(coupling))), FixedSizeVectorDefault(values),
        FixedSizeVectorDefault(offsets), FixedSizeVectorDefault(zeros(T, size(coupling, 1))))
end

@inline function _scale_empirical!(output, beta)
    iszero(beta) ? fill!(output, zero(eltype(output))) : rmul!(output, beta)
end

function LinearAlgebra.mul!(out::AbstractVector{T}, M::EmpiricalMap{T},
        commands::AbstractVector{T}, alpha::Number, beta::Number) where {T}
    _check_measured(out, M, commands, size(M))
    B = M.basis
    fill!(M.mixed, zero(T))
    for j in eachindex(commands), a in _entries(M, j)
        M.mixed[M.sites[a]] += M.coefficients[a] * commands[j]
    end
    level = T(alpha) * dot(M.piston, commands)
    _scale_empirical!(out, T(beta))
    if !iszero(level)
        @inbounds for i in eachindex(out)
            B.support[i] && (out[i] += level)
        end
    end
    index = LinearIndices(B.support)
    for k in eachindex(M.mixed)
        c = T(alpha) * M.mixed[k]
        iszero(c) && continue
        window = _footprint(B, k)
        @inbounds for p in window.pixels
            out[index[p]] += _empirical_sample(B, window, p) * c
        end
    end
    return out
end

function LinearAlgebra.mul!(out::AbstractVector{T}, At::Adjoint{T,<:EmpiricalMap{T}},
        samples::AbstractVector{T}, alpha::Number, beta::Number) where {T}
    M = parent(At)
    _check_measured(out, M, samples, size(At))
    B = M.basis
    index = LinearIndices(B.support)
    for k in eachindex(M.mixed)
        v = zero(T)
        window = _footprint(B, k)
        @inbounds for p in window.pixels
            v += _empirical_sample(B, window, p) * samples[index[p]]
        end
        M.mixed[k] = v
    end
    level = zero(T)
    @inbounds for i in eachindex(samples)
        B.support[i] && (level += samples[i])
    end
    _scale_empirical!(out, T(beta))
    for j in eachindex(out)
        v = M.piston[j] * level
        for a in _entries(M, j)
            v += M.coefficients[a] * M.mixed[M.sites[a]]
        end
        out[j] += T(alpha) * v
    end
    return out
end

MeasuredInfluenceFunctions(M::EmpiricalMap; metadata=(;)) = MeasuredInfluenceFunctions(M, metadata)

function _snapshot_dm_influence_modes(M::EmpiricalMap, ::Type{T}, backend,
        dimensions::Tuple{Int,Int}) where {T<:AbstractFloat}
    backend === Array || throw(UnsupportedAlgorithm("empirical influence maps require CPU"))
    B = M.basis
    coupling = SparseMatrixCSC(length(M.mixed), size(M, 2), Vector(M.starts),
        Vector(M.sites), Vector(M.coefficients))
    return prepare_empirical_influences(view(B.padded, 2:size(B.padded, 1)-1,
        2:size(B.padded, 2)-1), B.centers, coupling; support=B.support, piston=M.piston, T)
end

_sampled_influence_matrix(::EmpiricalMap, dm::DeformableMirror) = materialize_influence_matrix(dm)
_mul_dm_surface_async!(output, M::EmpiricalMap, coefficients, multiplication) =
    mul!(output, M, coefficients)
