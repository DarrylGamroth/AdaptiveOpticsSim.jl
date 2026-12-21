# Reverse only coherent stages with an explicit adjoint. The input to a
# reverse stage is a private output or junction and may be overwritten.
_reversible(::Union{MatrixFourierPropagation,_PreparedTransmission,
    _PreparedPerfectCoronagraph,_PreparedLyot}) = true
_reversible(::AbstractPropagationModel) = false

_reverse_stage!(out, input, model::MatrixFourierPropagation) =
    propagate!(out, input, adjoint(model))
_reverse_stage!(out, input, model::_PreparedPerfectCoronagraph) =
    propagate!(out, input, model)

function _reverse_stage!(out, input, model::_PreparedTransmission)
    out.values .= conj.(model.plan.transmission) .* input.values
    return out
end

_reverse_mask!(field, ::Nothing) = field
function _reverse_mask!(field, mask)
    field .*= conj.(mask.transmission)
    return field
end

function _reverse_stage!(out, input, model::_PreparedLyot)
    p, w = model.plan, model.workspace
    # Aᴴ (conj(e) I + Σ Fᵢᴴ diag(conj(cᵢ)) Fᵢ) Lᴴ
    _reverse_mask!(input.values, p.lyot_stop)
    out.values .= conj(p.exterior) .* input.values
    for term in w.terms
        _enqueue_fourier!(term.focal.values, input.values, term.forward)
        term.focal.values .*= conj.(term.correction)
        _enqueue_fourier!(w.relayed.values, term.focal.values, term.backward)
        out.values .+= w.relayed.values
    end
    _reverse_mask!(out.values, p.apodizer)
    return out
end

struct DirectionalResponse{T,O,M,V} <: AbstractMatrix{T}
    channels::O
    modes::M
    samples::V
    intensity::Bool
    pixels::Int
end

Base.size(A::DirectionalResponse) = ((A.intensity ? 1 : 2) * A.pixels, size(A.modes, 2))
Base.similar(A::DirectionalResponse, ::Type{T}, dims::Dims) where {T} =
    similar(A.samples, T, dims)
Base.dataids(A::DirectionalResponse) = (Base.dataids(A.modes)..., Base.dataids(A.samples)...)

"""
    prepare_directional_response(channels, modes; intensity=false, block_size=1)

Build a single-writer real map for mul! and its adjoint. Supply a tuple of
independent prepare_field_response owners in wavelength order on a common
incident grid, and a real sampled or implicit mode matrix. Keep owners and
modes fixed. Stack all real focal samples then all imaginary samples, or
return one intensity derivative per sample. Each channel uses column-major
order. Supported stages are matrix Fourier, sampled transmission, perfect
and Lyot coronagraphs. A block_size above one batches the common mode
products for dense matrix inputs. Provide a mode map with matrix mul!
for this case. Optical propagation reuses a single set of junctions.
Use a fresh set of owners per concurrent workspace.
"""
function prepare_directional_response(channels::Tuple, modes::AbstractMatrix{T};
        intensity::Bool=false, block_size::Int=1) where {T<:Union{Float32,Float64}}
    isempty(channels) && throw(InvalidConfiguration("empty wavelength list"))
    block_size > 0 || throw(InvalidConfiguration("positive direction block size required"))
    pixels = 0
    for owner in channels
        require_same_plane_grid(first(channels).incident.metadata, owner.incident.metadata;
            require_spectral=false)
        first(channels).perturbation == owner.perturbation ||
            throw(InvalidConfiguration("inconsistent perturbation units"))
        _check_field_modes(owner, modes)
        stages, _ = _train_parts(owner.model)
        all(_reversible, stages) || throw(UnsupportedAlgorithm("missing coherent adjoint"))
        pixels += length(owner.reference.values)
    end
    samples = similar(first(channels).incident.values, T, size(modes, 1), block_size)
    return DirectionalResponse{T,typeof(channels),typeof(modes),typeof(samples)}(
        channels, modes, samples, intensity, pixels)
end

function _check_directional(y, A, x, dims)
    Base.require_one_based_indexing(y, x)
    dims == (size(y, 1), size(x, 1)) && size(y, 2) == size(x, 2) ||
        throw(DimensionMismatchError("direction size"))
    compute_device(y) == compute_device(x) == compute_device(A.samples) ||
        throw(InvalidConfiguration("direction device mismatch"))
    (Base.mightalias(y, x) || Base.mightalias(y, A) || Base.mightalias(x, A.samples)) &&
        throw(InvalidConfiguration("direction storage overlap"))
    for owner in A.channels
        _, junctions = _train_parts(owner.model)
        for field in (owner.reference, owner.incident, owner.tangent, owner.output, junctions...)
            (Base.mightalias(y, field.values) || Base.mightalias(x, field.values)) &&
                throw(InvalidConfiguration("direction overlaps optical storage"))
        end
    end
end

function LinearAlgebra.mul!(y::AbstractVector{T}, A::DirectionalResponse{T},
        x::AbstractVector{T}) where {T}
    _check_directional(y, A, x, size(A))
    samples = view(A.samples, :, 1)
    mul!(samples, A.modes, x)
    return _field_direction!(y, A, samples)
end

function _field_direction!(y, A::DirectionalResponse{T}, samples) where {T}
    offset = 0
    for owner in A.channels
        direction = reshape(samples, size(owner.incident.values))
        _propagate_direction!(owner.output, owner, direction)
        field = vec(owner.output.values)
        rows = offset+1:offset+length(field)
        if A.intensity
            view(y, rows) .= T(2) .* real.(conj.(vec(owner.reference.values)) .* field)
        else
            view(y, rows) .= real.(field)
            view(y, rows .+ A.pixels) .= imag.(field)
        end
        offset += length(field)
    end
    return y
end

function LinearAlgebra.mul!(x::AbstractVector{T}, At::Adjoint{T,<:DirectionalResponse{T}},
        y::AbstractVector{T}) where {T}
    A = parent(At)
    _check_directional(x, A, y, size(At))
    samples = view(A.samples, :, 1)
    _field_adjoint!(samples, A, y)
    return mul!(x, adjoint(A.modes), samples)
end

function _field_adjoint!(samples, A::DirectionalResponse{T}, y) where {T}
    fill!(samples, zero(T))
    offset = 0
    for owner in A.channels
        field = vec(owner.output.values)
        rows = offset+1:offset+length(field)
        if A.intensity
            field .= T(2) .* vec(owner.reference.values) .* view(y, rows)
        else
            field .= complex.(view(y, rows), view(y, rows .+ A.pixels))
        end
        stages, junctions = _train_parts(owner.model)
        input = _propagate_train_prefix!(_reverse_stage!, owner.output,
            reverse(stages), reverse(junctions))
        _reverse_stage!(owner.tangent, input, first(stages))
        back = vec(owner.tangent.values)
        if owner.perturbation == AdditiveField
            samples .+= real.(back)
        else
            samples .+= real.(conj.(vec(owner.incident.values) .* owner.factor) .* back)
        end
        offset += length(field)
    end
    return samples
end

const _DirectionColumns{T} = Union{DenseMatrix{T},SubArray{T,2}}

function LinearAlgebra.mul!(Y::_DirectionColumns{T}, A::DirectionalResponse{T},
        X::_DirectionColumns{T}) where {T}
    _check_directional(Y, A, X, size(A))
    width = size(A.samples, 2)
    for j in 1:width:size(X, 2)
        cols = j:min(j + width - 1, size(X, 2))
        tile = view(A.samples, :, 1:length(cols))
        if width == 1
            mul!(view(Y, :, j), A, view(X, :, j))
        else
            mul!(tile, A.modes, view(X, :, cols))
            for (k, col) in enumerate(cols)
                _field_direction!(view(Y, :, col), A, view(tile, :, k))
            end
        end
    end
    return Y
end

function LinearAlgebra.mul!(X::_DirectionColumns{T}, At::Adjoint{T,<:DirectionalResponse{T}},
        Y::_DirectionColumns{T}) where {T}
    A = parent(At)
    _check_directional(X, A, Y, size(At))
    width = size(A.samples, 2)
    for j in 1:width:size(Y, 2)
        cols = j:min(j + width - 1, size(Y, 2))
        if width == 1
            mul!(view(X, :, j), At, view(Y, :, j))
        else
            tile = view(A.samples, :, 1:length(cols))
            for (k, col) in enumerate(cols)
                _field_adjoint!(view(tile, :, k), A, view(Y, :, col))
            end
            mul!(view(X, :, cols), adjoint(A.modes), tile)
        end
    end
    return X
end
