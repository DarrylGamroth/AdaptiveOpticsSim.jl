"""
    ghost_field(model, input, screens)

Return the coherent complex output of a prepared ghost prescription with
explicit entrance field and surface OPDs. Supply a host complex matrix
matching the original grid and precision, and one tuple entry per face.
Use a matching real OPD matrix in metres at each live screen and `nothing`
elsewhere. The prescription, path selection and sampling are fixed.

The result owns its storage. The input, screens and bound model products
remain unchanged. Loading ChainRulesCore enables derivatives with respect
to the complex input and all live screens under the real inner product.
"""
function ghost_field(model::PreparedGhostPaths{T}, input::Matrix{Complex{T}},
        screens::Tuple) where {T}
    workspace, _ = _ghost_field_workspace(model, input, screens, false)
    return workspace.total
end

function _ghost_field_workspace(model::PreparedGhostPaths{T}, input::Matrix{Complex{T}},
        screens::Tuple, record::Bool) where {T}
    size(input) == size(model.input) || throw(DimensionMismatch("wrong entrance field grid"))
    length(screens) == length(model.screens) ||
        throw(DimensionMismatch("expected one screen entry per face"))
    for (i, screen) in enumerate(screens)
        isnothing(screen) == isnothing(model.screens[i]) ||
            throw(ArgumentError("live screen locations must match the prescription"))
        isnothing(screen) && continue
        typeof(screen) === Matrix{T} && size(screen) == size(input) ||
            throw(ArgumentError("expected a real OPD matrix matching the field grid and precision"))
    end
    checkpoints = if record
        _ghost_checkpoints(model, map(!isnothing, screens),
            falses(length(model.plan.transfers)), typemax(Int))
    end
    # The original plan is read-only. Only one path envelope is needed to
    # form the coherent sum. No borrowed input is stored for the pullback.
    template = model.workspace
    slots = [similar(input) for _ in template.slots]
    phasors = Union{Nothing,Matrix{Complex{T}}}[
        isnothing(s) ? nothing : similar(input) for s in screens]
    buffer = isnothing(template.intermediate) ? nothing : similar(template.intermediate)
    workspace = _GhostWorkspace{T,typeof(template.fft)}(template.fft,
        FixedSizeVectorDefault{eltype(slots)}(slots),
        FixedSizeVectorDefault{eltype(phasors)}(phasors), buffer, similar(template.total))
    _ghost_coherent!(model.plan, input, screens, workspace, similar(template.total), checkpoints)
    return workspace, checkpoints
end

struct _GhostScreenProjection{T}
    phasors::FixedSizeVectorDefault{Union{Nothing,Matrix{Complex{T}}}}
    gradients::FixedSizeVectorDefault{Union{Nothing,Matrix{T}}}
    wavenumber::T
end

function _ghost_surface_pullback!(projection::_GhostScreenProjection, step, action, seed, source)
    gradient = projection.gradients[action.face]
    phase = projection.phasors[action.face]
    weights = action.map
    # dE/dOPD = (2πi/λ) E immediately after the screen. Contributions
    # from repeated encounters and both ports share the same OPD map.
    @inbounds for i in eachindex(seed)
        weight = isnothing(weights) ? action.weight : weights[i]
        field = source[i] * weight * phase[i]
        gradient[i] -= projection.wavenumber * imag(conj(seed[i]) * field)
    end
end

function _ghost_field_record(model, input, screens)
    workspace, checkpoints = _ghost_field_workspace(model, input, screens, true)
    (; slots, phasors, intermediate, total, fft) = workspace
    work = (; tangents=slots, intermediate, fft, sum=similar(input),
        output=isnothing(intermediate) ? nothing : similar(total))
    return total, (; paths=model.plan, phasors, checkpoints, work)
end

function _ghost_field_pullback(record, seed, ::Type{T}, ::Val{N}) where {T,N}
    (; paths, phasors, checkpoints, work) = record
    target = isnothing(paths.interpolation) ? work.sum : work.output
    axes(seed) == axes(target) || throw(DimensionMismatch("wrong field cotangent grid"))
    copyto!(target, _cube_host(seed))
    gradients = Union{Nothing,Matrix{T}}[
        isnothing(p) ? nothing : zeros(T, size(p)) for p in phasors]
    projection = _GhostScreenProjection{T}(phasors,
        FixedSizeVectorDefault{eltype(gradients)}(gradients), T(2π / paths.wavelength_m))
    result = _ghost_reverse!(projection, paths, phasors, checkpoints, work)
    return copy(result), ntuple(i -> projection.gradients[i], Val(N))
end
