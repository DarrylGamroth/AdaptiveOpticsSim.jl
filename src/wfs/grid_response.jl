# The factors and registration are fixed during use. Each operator owns
# separate, fully overwritten scratch for a single serial solve.
struct _GridResponse{T,F,I,W,S} <: AbstractMatrix{T}
    factors::F
    sites::I
    weights::W
    scratch::S
end

Base.size(a::_GridResponse) = (length(a.weights), length(a.sites))
_grid_ids(pair) = (Base.dataids(pair[1])..., Base.dataids(pair[2])...)
Base.dataids(a::_GridResponse) = (Base.dataids(a.weights)..., Base.dataids(a.sites)...,
    Base.dataids(a.scratch.grid)..., Base.dataids(a.scratch.tmp)...,
    Base.dataids(a.scratch.image)..., mapreduce(_grid_ids, _grid_tuple_join, a.factors)...)
_grid_tuple_join(x, y) = (x..., y...)

function _grid_copy(prototype, values, T)
    dest = similar(prototype, T, size(values))
    copyto!(dest, Array{T}(values))
    return dest
end

"""
    prepare_grid_response(channels::Tuple, sites, weights)

Bind a matrix-free response from ordered actuator sites to weighted sensor
channels. Each channel supplies two real three-dimensional host arrays
`(L, R)`. Plane k contributes `L[:,:,k] * grid * R[:,:,k]ᵀ`. The command
vector fills the given unique linear sites of the column-major actuator
grid. All other sites are zero. The response multiplies each resulting
sample by its corresponding weight, then stacks the channels in tuple order.

Supply a host vector of site indices and a rows × columns × channels array
of nonnegative weights on the target device. Supply observations in the
same order with the same weights applied once. Use `mul!` with this map and
its real adjoint, or prepare AOC IterativeFit with `(map, weights)`.
Preparation copies the inputs. The operator owns scratch and must be used
serially. Scalar entry access is unsupported.
"""
function prepare_grid_response(channels::Tuple, sites::AbstractVector{<:Integer},
        weights::AbstractArray{T,3}) where {T<:Union{Float32,Float64}}
    Base.require_one_based_indexing(sites, weights)
    rows, cols, count = size(weights)
    !isempty(weights) && count == length(channels) && all(x -> isfinite(x) && x >= 0, weights) &&
        maximum(weights) > 0 || throw(InvalidConfiguration("invalid response weights or channels"))
    all(p -> length(p) == 2 && all(data -> ndims(data) == 3 &&
        eltype(data) <: Real, p), channels) ||
        throw(InvalidConfiguration("expected pairs of real response factor stacks"))
    l, r = first(channels)
    shape = (size(l, 2), size(r, 2))
    !isempty(sites) && allunique(sites) && all(i -> 1 <= i <= prod(shape), sites) ||
        throw(InvalidConfiguration("invalid or repeated command site"))
    factors = map(channels) do pair
        left, right = pair
        rank = size(left, 3)
        rank > 0 && size(left) == (rows, shape[1], rank) &&
            size(right) == (cols, shape[2], rank) ||
            throw(DimensionMismatchError("response factor dimensions"))
        map((left, right)) do data
            values = _grid_copy(weights, data, T)
            all(isfinite, values) || throw(InvalidConfiguration("invalid response factor"))
            values
        end
    end
    indices = _grid_copy(weights, sites, Int)
    grid = similar(weights, shape)
    image = similar(weights, rows, cols)
    scratch = (; grid, tmp=similar(weights, rows, shape[2]), image,
        commands=vec(grid), samples=vec(image))
    w = vec(copy(weights))
    return _GridResponse{T,typeof(factors),typeof(indices),typeof(w),typeof(scratch)}(
        factors, indices, w, scratch)
end

function _check_grid_action(a, x, y)
    Base.require_one_based_indexing(x, y)
    (length(y), length(x)) == size(a) || throw(DimensionMismatchError("grid response vectors"))
    compute_device(x) == compute_device(y) == compute_device(a.weights) ||
        throw(InvalidConfiguration("grid response device mismatch"))
    (Base.mightalias(x, y) || Base.mightalias(x, a) || Base.mightalias(y, a)) &&
        throw(InvalidConfiguration("grid response buffers overlap"))
end

function _weight_plane!(y, image, weights, channel, ::Val{direction}) where {direction}
    range = (channel - 1) * length(image) .+ (1:length(image))
    samples = view(y, range)
    scales = view(weights, range)
    if direction === :forward
        samples .= image .* scales
    else
        image .= samples .* scales
    end
end

function LinearAlgebra.mul!(y::AbstractVector{T}, a::_GridResponse{T},
        x::AbstractVector{T}) where {T}
    _check_grid_action(a, x, y)
    (; grid, tmp, image) = a.scratch
    fill!(grid, zero(T))
    view(a.scratch.commands, a.sites) .= x

    for (channel, (left, right)) in pairs(a.factors)
        for k in axes(left, 3)
            mul!(tmp, selectdim(left, 3, k), grid)
            mul!(image, tmp, transpose(selectdim(right, 3, k)), one(T), T(k != 1))
        end
        _weight_plane!(y, a.scratch.samples, a.weights, channel, Val(:forward))
    end
    return y
end

function LinearAlgebra.mul!(x::AbstractVector{T}, at::Adjoint{T,<:_GridResponse{T}},
        y::AbstractVector{T}) where {T}
    a = parent(at)
    _check_grid_action(a, x, y)
    (; grid, tmp, image) = a.scratch

    for (channel, (left, right)) in pairs(a.factors)
        _weight_plane!(y, a.scratch.samples, a.weights, channel, Val(:adjoint))
        for k in axes(left, 3)
            mul!(tmp, image, selectdim(right, 3, k))
            mul!(grid, transpose(selectdim(left, 3, k)), tmp, one(T), T(channel != 1 || k != 1))
        end
    end
    x .= view(a.scratch.commands, a.sites)
    return x
end
