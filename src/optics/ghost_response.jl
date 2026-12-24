"""
    GhostPerturbation(; face=0, opd_m=nothing, tilt_rad=(0,0), mask_shift_m=(0,0),
        reflection_gain=0, gap=0, thickness_m=0, input_shift_m=(0,0), detector_gain=0)

One real coefficient's direction at a fixed prescription. Surface OPD (metres),
height slopes (radians), pattern translation (metres) and fractional complex
reflection gain apply at each encounter with `face`. Bulk thickness (metres)
applies to `gap`. Translations follow physical (x,y). Detector gain is a real
scalar or per-pixel derivative of the intensity response at unity. Either
one-based index may be omitted when its perturbations are absent.
"""
struct GhostPerturbation{O,G}
    face::Int
    opd_m::O
    tilt_rad::NTuple{2,Float64}
    mask_shift_m::NTuple{2,Float64}
    reflection_gain::ComplexF64
    gap::Int
    thickness_m::Float64
    input_shift_m::NTuple{2,Float64}
    detector_gain::G
end

function GhostPerturbation(; face::Int=0, opd_m=nothing, tilt_rad=(0, 0),
        mask_shift_m=(0, 0), reflection_gain=0, gap::Int=0, thickness_m=0,
        input_shift_m=(0, 0), detector_gain=0)
    return GhostPerturbation{typeof(opd_m),typeof(detector_gain)}(face, opd_m, tilt_rad,
        mask_shift_m, reflection_gain, gap, thickness_m, input_shift_m, detector_gain)
end

struct _GhostDirection{T,M}
    incident::Union{Nothing,Matrix{Complex{T}}}
    face::Int
    multipliers::Union{Nothing,NTuple{4,Matrix{M}}}
    gap::Int
    transfer::Union{Nothing,Matrix{Complex{T}}}
    carrier_rate::T
    detector_gain::Union{T,Matrix{T}}
end

struct _GhostCheckpoint{T}
    source::Union{Nothing,Matrix{Complex{T}}}
    spectrum::Union{Nothing,Matrix{Complex{T}}}
    exit::Union{Nothing,Matrix{Complex{T}}}
end

struct _GhostLinearization{T,P,M}
    paths::P
    incident::Matrix{Complex{T}}
    phasors::FixedSizeVectorDefault{Union{Nothing,Matrix{Complex{T}}}}
    reference::Matrix{Complex{T}}
    directions::FixedSizeVectorDefault{_GhostDirection{T,M}}
    intensity::Bool
    checkpoints::Union{Nothing,FixedSizeVectorDefault{_GhostCheckpoint{T}}}
    first_step::Int
end

struct _GhostResponseWorkspace{T,F,M}
    fft::F
    fields::FixedSizeVectorDefault{Matrix{M}}
    tangents::FixedSizeVectorDefault{Matrix{Complex{T}}}
    sum::Matrix{Complex{T}}
    intermediate::Union{Nothing,Matrix{Complex{T}}}
    output::Matrix{Complex{T}}
end

"""
Single-writer real linear operator on ghost perturbation coefficients.
Use `mul!` with the operator or its adjoint. `plan.reference` is the complex
operating field relative to the direct carrier. Treat calibration as read-only.
"""
struct GhostResponse{T,P<:_GhostLinearization,W<:_GhostResponseWorkspace} <: AbstractMatrix{T}
    plan::P
    workspace::W
end

Base.size(A::GhostResponse) = ((A.plan.intensity ? 1 : 2) * length(A.plan.reference),
    length(A.plan.directions))
Base.similar(A::GhostResponse, ::Type{T}, dims::Dims) where {T} = Array{T}(undef, dims)
Base.getindex(::GhostResponse, ::Int, ::Int) = throw(ArgumentError("use mul! for a ghost response"))

# Translation of a periodic interpolant, including axis permutation and sign.
# The even Nyquist mode uses the negative frequency for complex fields.
function _ghost_translation(values, shift, meta, fft, ::Type{T}) where {T}
    iszero(shift[1]) && iszero(shift[2]) && return nothing
    result = copyto!(Matrix{Complex{T}}(undef, size(values)), values)
    n = size(result, 1)
    scale = ntuple(2) do axis
        component = meta.orientation.axes[axis] === :x ? shift[1] : shift[2]
        return -2π * meta.orientation.signs[axis] * component / (n * meta.sampling[axis])
    end
    enqueue_fft_plan!(result, fft.forward)
    for j in 1:n, i in 1:n
        a = i - 1 < cld(n, 2) ? i - 1 : i - n - 1
        b = j - 1 < cld(n, 2) ? j - 1 : j - n - 1
        result[i, j] *= im * (a * scale[1] + b * scale[2])
    end
    enqueue_fft_plan!(result, fft.inverse)
    return result
end

function _ghost_direction_map(::Type{T}, values::AbstractMatrix{<:Real}, grid) where {T}
    _cube_host(values)
    size(values) == grid || throw(DimensionMismatch("wrong perturbation grid"))
    result = copyto!(Matrix{T}(undef, grid), values)
    all(isfinite, result) || throw(ArgumentError("nonfinite optical direction"))
    return result
end

function _ghost_direction_map(::Type{T}, value::Real, grid) where {T}
    isfinite(T(value)) || throw(ArgumentError("nonfinite detector gain"))
    return T(value)
end

@inline _ghost_direction_at(value::Real, i, j) = value
@inline _ghost_direction_at(value::AbstractMatrix, i, j) = value[i, j]

# For OPD alone, dE = (im * E) * (2π * dOPD / λ). Each visit has its
# own E, but the real phase direction is common to all four ports.
_ghost_opd_only(mode) = mode.face == 0 || (!isnothing(mode.opd_m) &&
    all(iszero, mode.tilt_rad) && all(iszero, mode.mask_shift_m) &&
    iszero(mode.reflection_gain))

function _ghost_phase_sources!(model, checkpoints)
    for (step, saved) in zip(model.plan.steps, checkpoints)
        source = saved.source
        isnothing(source) && continue
        action = model.plan.actions[step.action]
        _ghost_visit!(source, source, action, model.workspace.phasors[action.face])
        @. source *= im
    end
end

function _ghost_surface_derivative(model, meta, faces, indices, mode,
        ::Type{T}, ::Type{M}) where {T,M}
    i = mode.face
    if i == 0
        isnothing(mode.opd_m) && all(iszero, mode.tilt_rad) &&
            all(iszero, mode.mask_shift_m) && iszero(mode.reflection_gain) ||
            throw(ArgumentError("surface perturbations require a face"))
        return nothing
    end
    face = faces[i]
    left, right = indices[i], indices[i + 1]
    λ = model.plan.wavelength_m
    opd = isnothing(mode.opd_m) ? nothing : _ghost_direction_map(T, mode.opd_m, meta.dimensions)
    if M === T
        phase = similar(model.input, T)
        @. phase = (2π / λ) * opd
        return (phase, phase, phase, phase)
    end
    mask = if all(iszero, mode.mask_shift_m)
        nothing
    else
        isnothing(face.pattern) && throw(ArgumentError("mask shift requires a sampled pattern"))
        _ghost_translation(face.pattern, mode.mask_shift_m, meta, model.workspace.fft, T)
    end
    phasor = model.workspace.phasors[i]
    maps = ntuple(4) do port
        action = model.plan.actions[4 * (i - 1) + port]
        backward = port > 2
        slope = _ghost_slope(left, right, backward, action.reflection)
        r, t = face.ideal ? (0.0im, 1.0 + 0.0im) :
            coating_coefficients(left, right, face.films, λ; reverse=backward)
        contrast = action.reflection ? r - face.blocked_reflection : t
        gradient = similar(model.input)
        for col in axes(gradient, 2), row in axes(gradient, 1)
            x, y = _optical_xy(meta, row, col)
            dh = mode.tilt_rad[1] * x + mode.tilt_rad[2] * y
            delay = slope * dh + (isnothing(opd) ? 0.0 : _ghost_direction_at(opd, row, col))
            gain = action.reflection ? mode.reflection_gain : 0.0im
            base = isnothing(action.map) ? action.weight : action.map[row, col]
            delta = base * (gain + (2π * im / λ) * delay)
            if !isnothing(mask)
                stop = isnothing(face.aperture) ? 1 : face.aperture[row, col]
                phase = _cube_phasor(slope * _ghost_height(face, x, y), λ)
                delta += stop * phase * contrast * real(mask[row, col])
            end
            gradient[row, col] = isnothing(phasor) ? delta : delta * phasor[row, col]
        end
        return gradient
    end
    # Freeze identical front/back maps once. Equality of transmission does
    # not imply equality of reflection, especially for tilted surfaces.
    return (maps[1], maps[2], isequal(maps[1], maps[3]) ? maps[1] : maps[3],
        isequal(maps[2], maps[4]) ? maps[2] : maps[4])
end

function _ghost_direction(model, meta, faces, indices, intensity, mode::GhostPerturbation,
        ::Type{T}, ::Type{M}) where {T,M}
    0 <= mode.face <= length(faces) && 0 <= mode.gap < length(faces) ||
        throw(ArgumentError("unknown surface or gap"))
    all(isfinite, (mode.tilt_rad..., mode.input_shift_m..., mode.mask_shift_m...,
        mode.reflection_gain, mode.thickness_m)) || throw(ArgumentError("invalid optical direction"))
    mode.gap == 0 && !iszero(mode.thickness_m) && throw(ArgumentError("missing gap index"))
    gain = _ghost_direction_map(T, mode.detector_gain, size(model.image))
    intensity || iszero(gain) || throw(ArgumentError("detector gain requires intensity output"))
    incident = _ghost_translation(model.input, mode.input_shift_m, meta, model.workspace.fft, T)
    multipliers = _ghost_surface_derivative(model, meta, faces, indices, mode, T, M)
    rate = zero(T)
    transfer = nothing
    if mode.gap > 0
        λ = model.plan.wavelength_m
        index = indices[mode.gap + 1]
        rate = T(2π * index * mode.thickness_m / λ)
        n = size(model.input, 1)
        factor = -im * π * λ * mode.thickness_m / (index * (n * meta.sampling[1])^2)
        transfer = similar(model.input)
        for j in 0:(n - 1), i in 0:(n - 1)
            transfer[i + 1, j + 1] = factor * (min(i, n - i)^2 + min(j, n - j)^2)
        end
    end
    return _GhostDirection{T,M}(incident, mode.face, multipliers, mode.gap, transfer, rate, gain)
end

"""
    prepare_ghost_response(input, faces, gaps, modes; intensity=true,
        max_checkpoint_bytes=64 * 1024^2, kwargs...)

Freeze the operating field, live screens and `GhostPerturbation` directions.
The path selection, detector grid and `fft_threads` options of
`prepare_ghost_paths` apply to both tangent and adjoint execution.
Return a real operator for one wavelength. In field mode stack the real
samples followed by the imaginary samples in column-major order.

Save only fields required by the specified directions. When their payload
exceeds `max_checkpoint_bytes`, or the limit is zero, replay one column at
a time instead. The limit excludes direction maps, scratch and metadata.
Rebuild after changing the operating point. The response excludes derivatives
of path selection, hard edges and sampling.
"""
function prepare_ghost_response(input::ElectricField, faces, gaps, modes;
        intensity::Bool=true, max_checkpoint_bytes::Int=64 * 1024^2, kwargs...)
    isempty(modes) && throw(ArgumentError("expected at least one optical direction"))
    model = prepare_ghost_paths(input, faces, gaps; kwargs...)
    checkpoints = _ghost_checkpoints(model, modes, max_checkpoint_bytes)
    _propagate_ghost_paths!(model, checkpoints)
    T = real(eltype(input.values))
    indices = Float64[1.0]
    for gap in gaps
        push!(indices, material_indices(gap.medium, model.plan.wavelength_m).phase)
    end
    push!(indices, 1.0)
    # Column replay needs the original per-port product rule. Checkpointed
    # phase directions can share each visit's local field without more planes.
    phase_only = !isnothing(checkpoints) && any(m -> m.face != 0, modes) &&
        all(_ghost_opd_only, modes)
    M = phase_only ? T : Complex{T}
    directions = _GhostDirection{T,M}[_ghost_direction(model, input.metadata, faces, indices,
        intensity, mode, T, M) for mode in modes]
    phase_only && _ghost_phase_sources!(model, checkpoints)
    work = model.workspace
    plan = _GhostLinearization(model.plan, copy(model.input), work.phasors, work.total,
        FixedSizeVectorDefault{_GhostDirection{T,M}}(directions), intensity, checkpoints,
        _ghost_first_step(model.plan.steps, checkpoints, directions))
    tangents = [similar(model.input) for _ in work.slots]
    # Checkpointed actions need just one scratch plane for the surface
    # combination or its real projection. Column replay needs all slots.
    fields = if isnothing(checkpoints)
        work.slots
    else
        scratch = phase_only ? similar(model.input, T) : first(work.slots)
        FixedSizeVectorDefault{Matrix{M}}([scratch])
    end
    workspace = _GhostResponseWorkspace(work.fft, fields,
        FixedSizeVectorDefault{eltype(tangents)}(tangents), similar(model.input),
        work.intermediate, similar(work.total))
    return GhostResponse{T,typeof(plan),typeof(workspace)}(plan, workspace)
end

function _ghost_tangent_gap!(field, tangent, transfer, derivative, fft)
    if isnothing(derivative)
        if !isempty(transfer)
            _enqueue_fresnel!(field, transfer, fft)
            _enqueue_fresnel!(tangent, transfer, fft)
        end
        return
    end
    # d(H X) = H (dX + d(log H) X). A zero-length gap has H = 1,
    # but its thickness derivative still contains the diffraction term.
    enqueue_fft_plan!(field, fft.forward)
    enqueue_fft_plan!(tangent, fft.forward)
    @. tangent += derivative * field
    if !isempty(transfer)
        @. tangent *= transfer
        @. field *= transfer
    end
    enqueue_fft_plan!(field, fft.inverse)
    enqueue_fft_plan!(tangent, fft.inverse)
    return nothing
end

function _ghost_column!(A, mode)
    plan, work = A.plan, A.workspace
    paths = plan.paths
    (; fields, tangents, fft, output) = work
    fill!(work.sum, 0)
    if mode.face == 0 && mode.gap == 0 && isnothing(mode.incident)
        return fill!(output, 0)
    end
    copyto!(first(fields), plan.incident)
    if isnothing(mode.incident)
        fill!(first(tangents), 0)
    else
        copyto!(first(tangents), mode.incident)
    end
    for step in paths.steps
        action = paths.actions[step.action]
        phasor = plan.phasors[action.face]
        source = fields[step.source]
        tangent = _ghost_visit!(tangents[step.target], tangents[step.source], action, phasor)
        if mode.face == action.face
            multiplier = mode.multipliers[mod1(step.action, 4)]
            @. tangent += multiplier * source
        end
        field = _ghost_visit!(fields[step.target], source, action, phasor)
        if step.gap != 0
            derivative = mode.gap == step.gap ? mode.transfer : nothing
            _ghost_tangent_gap!(field, tangent, paths.transfers[step.gap], derivative, fft)
        else
            # Only excess traversals change the relative carrier. Apply the
            # common linear interpolation once, after coherent accumulation.
            path = paths.ledger[step.output]
            excess = mode.gap == 0 ? 0 : path.passes[mode.gap] - 1
            piston = im * (mode.carrier_rate * excess)
            carrier = paths.carriers[step.output]
            @. work.sum += carrier * (tangent + piston * field)
        end
    end
    kernel = paths.interpolation
    if isnothing(kernel)
        copyto!(output, work.sum)
    else
        mul!(work.intermediate, kernel, work.sum)
        mul!(output, work.intermediate, transpose(kernel))
    end
    return output
end

@inline _ghost_inactive_gain(gain::Real) = iszero(gain)
@inline _ghost_inactive_gain(::AbstractMatrix) = false
@inline _ghost_gain(gain::Real, i) = gain
@inline _ghost_gain(gain::AbstractMatrix, i) = gain[i]

@inline function _ghost_sample(plan, mode, field, i)
    if plan.intensity
        base = plan.reference[i]
        return 2 * real(conj(base) * field[i]) + _ghost_gain(mode.detector_gain, i) * abs2(base)
    end
    return i <= length(field) ? real(field[i]) : imag(field[i - length(field)])
end

function _check_ghost_action(y, A, x, dims)
    Base.require_one_based_indexing(y, x)
    (length(y), length(x)) == dims || throw(DimensionMismatch("wrong ghost response dimensions"))
    _cube_host(y)
    _cube_host(x)
    Base.mightalias(y, x) && throw(ArgumentError("ghost response input and output overlap"))
    for data in (A.plan.reference, A.plan.incident, A.workspace.sum, A.workspace.output)
        (Base.mightalias(y, data) || Base.mightalias(x, data)) &&
            throw(ArgumentError("ghost response overlaps optical storage"))
    end
end

function LinearAlgebra.mul!(y::AbstractVector{T}, A::GhostResponse{T},
        x::AbstractVector{T}) where {T}
    _check_ghost_action(y, A, x, size(A))
    checkpoints = A.plan.checkpoints
    isnothing(checkpoints) || return _ghost_pushforward!(y, A, x, checkpoints)
    fill!(y, 0)
    for (j, mode) in enumerate(A.plan.directions)
        iszero(x[j]) && continue
        field = _ghost_column!(A, mode)
        @inbounds for i in eachindex(y)
            y[i] += x[j] * _ghost_sample(A.plan, mode, field, i)
        end
    end
    return y
end

function LinearAlgebra.mul!(x::AbstractVector{T}, At::Adjoint{T,<:GhostResponse{T}},
        y::AbstractVector{T}) where {T}
    A = parent(At)
    _check_ghost_action(x, A, y, size(At))
    checkpoints = A.plan.checkpoints
    isnothing(checkpoints) || return _ghost_pullback!(x, A, y, checkpoints)
    for (j, mode) in enumerate(A.plan.directions)
        field = _ghost_column!(A, mode)
        value = zero(T)
        @inbounds for i in eachindex(y)
            value += y[i] * _ghost_sample(A.plan, mode, field, i)
        end
        x[j] = value
    end
    return x
end
