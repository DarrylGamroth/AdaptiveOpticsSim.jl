# Fixed scalar train lowering. The ordinary train routines remain the geometry
# authority and numerical oracle.
struct TrainPropagationSegment{P,M,T,S}
    propagation::P
    multipliers::M
    tail::T
    screen::S
end
struct TrainRuntimeOPD{I}
end
struct TrainSurface{I} end

function _phase_bytes(p)
    storage = Proper._propagation_phase_storage(p)
    return isnothing(storage) ? 0 : sizeof(storage)
end

struct PreparedTrainExecution{S,G,A,P}
    segments::S
    geometry::G
    field::A
    empty::A
    phase::P
end

_train_propagation_kind(::typeof(Proper.prop_ptp)) = :ptp
_train_propagation_kind(::typeof(Proper.prop_wts)) = :wts
_train_propagation_kind(::typeof(Proper.prop_stw)) = :stw

_prepare_train_propagation(wf, dz, ctx, kind, ::Val{:planes}) =
    Proper.prepare_propagation(wf, dz, ctx; kind)

function _prepare_train_propagation(wf, dz, ctx, kind, ::Val{:axes})
    isdefined(Proper, :PhaseAxes) || return nothing
    p = Proper.prepare_propagation(wf, dz, ctx; kind, phase_storage=:axes)
    # An inseparable backend may return its ordinary phase representation.
    # Keep the train's cache budget and existing fallback policy in control.
    return p.transfer isa Proper.PhaseAxes ? p : nothing
end

function _prepare_train_propagations!(wf, geometry, distance, context, cache)
    propagation = ()
    observe = function (operation, surface, dz, _)
        kind = operation === Proper.prop_stw && surface.reference_surface !== Proper.SPHERICAL ?
            :ptp : _train_propagation_kind(operation)
        # The next primitive can start at an intermediate waist. Advance only
        # the scalar surface, using Proper's normal transition selection.
        _restore_wavefront_geometry!(wf, _wavefront_geometry(surface))
        p = _prepare_train_propagation(wf, dz, context, kind, cache)
        propagation = (propagation..., p)
        operation(surface, dz)
    end
    Proper._prop_propagate!(geometry, distance, Proper.PropagateOptions(false), nothing, observe)
    return propagation
end

# Reflect an FFT-ordered axis about its origin. A view uses this index
# calculation directly in each join, without loading an index table.
struct FFTReflection <: AbstractVector{Int}
    n::Int
end
Base.size(axis::FFTReflection) = (axis.n,)
Base.@propagate_inbounds function Base.getindex(axis::FFTReflection, i::Int)
    @boundscheck checkbounds(axis, i)
    return min(i, axis.n - i + 2)
end

function _reflected_multiplier(values, target)
    ny, nx = size(values)
    rows, columns = FFTReflection(ny), FFTReflection(nx)
    quadrant = view(values, 1:fld(ny, 2) + 1, 1:fld(nx, 2) + 1)
    # Include signed zeros and the even-grid Nyquist samples in the check.
    isequal(view(quadrant, rows, columns), values) || return nothing
    compact = Backends.allocate_device_array(target, eltype(values), size(quadrant)...)
    copyto!(compact, Array(quadrant))
    return view(compact, rows, columns)
end

function _prepare_train_multiplier(field, target, values)
    # A real transmission needs only one component per sample. Keep a
    # complex mask if even one imaginary component differs from +0.
    real_only = all(z -> isequal(imag(z), zero(real(z))), values)
    samples = real_only ? real.(values) : values
    reflected = _reflected_multiplier(samples, target)
    isnothing(reflected) || return reflected
    real_only || return copy(field)
    mask = Backends.allocate_device_array(target, eltype(samples), size(samples)...)
    return copyto!(mask, samples)
end

# Decide whether to cache before compiling a lowering for every optical step.
# Unsupported grids take the ordinary path without specializing on the train.
Base.@nospecializeinfer function _prepare_train_execution(@nospecialize(owner), target)
    cache = AdaptiveOpticsSim.Optics._optical_train_cache(target, owner.workspace.wavefront.field)
    isnothing(cache) && return nothing
    any(step -> step.op in (:propagate, :propagate_to_focus), owner.plan.steps) || return nothing
    execution = _prepare_train_execution(owner, target, cache.phases; cache_masks=cache.masks)
    # If the backend used a nonseparable phase, retain the original plane
    # policy on grids that can afford cached masks.
    if isnothing(execution) && cache.masks && cache.phases === Val(:axes)
        return _prepare_train_execution(owner, target, Val(:planes))
    end
    return execution
end

# The lowering loop is cold. Specialize the optical operations on each step,
# then seal the resulting segments in a concrete tuple for execution.
Base.@nospecializeinfer function _prepare_train_execution(@nospecialize(owner), target,
        cache::Union{Val{:planes},Val{:axes}};
        cache_masks=cache === Val(:planes), cache_limit=128 * 1024 * 1024)
    cache_limit >= 0 || throw(AOG.AlgorithmGraphError("prepared train cache budget must be nonnegative"))
    plan, w = owner.plan, owner.workspace
    wf, context = w.wavefront, w.context
    fft = Proper.fft_workspace(context)
    wf.field === fft.scratch || return nothing
    n = plan.resolution
    Proper.ensure_fft_plans!(fft, n, n, Proper.fft_planning_style(context))
    geometry = _entrance_geometry(plan)
    propagation = ()
    multipliers = ()
    pending = ()
    segments = ()
    host_field = nothing
    cache_bytes = 0
    # Bound retained acceleration storage for other configurable trains. The
    # numerical fallback remains available when this cold resource budget is exceeded.
    for index in 1:length(plan.steps)
        step = getfield(plan.steps, index)
        if step.op === :add_opd
            screen = TrainRuntimeOPD{index}()
            fuse = !isempty(propagation) && _fuse_grid_interpolation(Backends.execution_style(wf.field))
            segment = TrainPropagationSegment(propagation, multipliers, pending,
                fuse ? screen : nothing)
            segments = (segments..., segment)
            fuse || (segments = (segments..., screen))
            propagation = ()
            multipliers = ()
            pending = ()
        elseif step.op in (:propagate, :propagate_to_focus)
            _restore_wavefront_geometry!(geometry, owner.surfaces[index])
            distance = step.op === :propagate ? step.distance_m :
                Proper.prop_get_distancetofocus(geometry) + step.offset_m
            current = _prepare_train_propagations!(wf, geometry, distance, context, cache)
            for p in current
                if isnothing(p)
                    AOG.reset_graph_node!(owner)
                    return nothing
                end
                for phase in (p.before, p.transfer, p.after)
                    cache_bytes += _phase_bytes(phase)
                end
                p.field === wf.field || throw(AOG.AlgorithmGraphError("prepared train FFT storage differs from live field"))
                propagation = (propagation..., p)
                multipliers = (multipliers..., pending)
                pending = ()
            end
        elseif !cache_masks
            # For a large plane even one dense multiplier may exhaust the
            # budget. Retain the original optics and their input geometry.
            if !isempty(propagation)
                segments = (segments..., TrainPropagationSegment(propagation, multipliers, (), nothing))
                propagation = ()
                multipliers = ()
            end
            segments = (segments..., TrainSurface{index}())
        else
            # Evaluate each fixed multiplier with the original backend and
            # geometry. Only its immutable values are cached; no optical gain
            # or adjacent multiplier is combined/reassociated during preparation.
            _restore_wavefront_geometry!(wf, owner.surfaces[index])
            fill!(wf.field, one(eltype(wf.field)))
            _train_optic!(wf, step, w.masks[index], context)
            # Inspect each fixed surface in the same host buffer. Every
            # retained multiplier owns its storage before the next overwrite.
            if isnothing(host_field)
                host_field = Backends.host_array(wf.field)
            elseif host_field !== wf.field
                copyto!(host_field, wf.field)
            end
            mask = _prepare_train_multiplier(wf.field, target, host_field)
            pending = (pending..., mask)
            cache_bytes += sizeof(parent(mask))
        end
        if cache_bytes > cache_limit
            AOG.reset_graph_node!(owner)
            return nothing
        end
    end
    segments = (segments..., TrainPropagationSegment(propagation, multipliers, pending, nothing))
    execution = PreparedTrainExecution(segments, last(owner.surfaces), wf.field, similar(wf.field, 0, 0),
        Proper._prepare_phase(wf))
    AOG.reset_graph_node!(owner)
    return execution
end

function _step_train_segment!(owner, ::TrainSurface{I}, empty, phase) where {I}
    train = _scalar_train(owner)
    w = train.workspace
    _restore_wavefront_geometry!(w.wavefront, train.surfaces[I])
    _train_optic!(w.wavefront, train.plan.steps[I], w.masks[I], w.context)
    return nothing
end

function _propagate_train_field!(owner, execution::PreparedTrainExecution)
    train = _scalar_train(owner)
    workspace = train.workspace
    workspace.wavefront.field === execution.field && Proper.fft_workspace(workspace.context).scratch === execution.field ||
        throw(AOG.AlgorithmGraphError("prepared train live field binding changed"))
    _begin_optical_train!(owner, execution.phase)
    foreach(segment -> _step_train_segment!(owner, segment, execution.empty, execution.phase), execution.segments)
    _restore_wavefront_geometry!(train.workspace.wavefront, execution.geometry)
    return nothing
end
function _step_train_segment!(owner, segment::TrainPropagationSegment, empty, phase)
    train = _scalar_train(owner)
    tail = _train_tail(owner, segment.tail, segment.screen, phase)
    _step_train_propagation!(train.workspace.wavefront.field, segment.propagation,
        segment.multipliers, tail, empty)
    return nothing
end

function _step_train_propagation!(field, propagation::Tuple{}, multipliers, tail, empty)
    for mask in tail
        field .*= mask
    end
    return nothing
end

function _step_train_propagation!(field, propagation::Tuple{P,Vararg{P}}, multipliers, tail, empty) where {P}
    first(propagation).field === field || throw(AOG.AlgorithmGraphError("prepared train live field binding changed"))
    Proper._propagate_inplace!(propagation, multipliers, tail, empty)
    return nothing
end

# The last FFT join already visits each raw-order sample. Apply the live
# screen there, after the outgoing scale, phase and any fixed surfaces.
struct SampledOPD{I,A,G,P}
    input::I
    sampled::A
    grid::G
    phase::P
end
Adapt.@adapt_structure SampledOPD

_train_tail(owner, tail, ::Nothing, phase) = tail
function _train_tail(owner::RuntimeOPDTrainOwner, tail, ::TrainRuntimeOPD{I}, phase) where {I}
    w = owner.train.workspace
    factor = isnothing(phase) ? 2π / w.wavefront.wavelength_m : phase
    screen = SampledOPD(owner.inputs[I], w.padded_opd, owner.interpolation[I], factor)
    return (tail..., screen)
end

# The source uses its own sampling. Only the interpolated grid must match
# the field, just as for a stored PROPER multiplier.
Proper._check_propagation_multiplier(screen::SampledOPD, input, scratch) =
    Proper._check_propagation_multiplier(screen.sampled, input, scratch)

@inline function Proper._propagation_input(value, screen::SampledOPD, i, j)
    ny, nx = size(screen.sampled)
    row, col = i + fld(ny, 2), j + fld(nx, 2)
    row > ny && (row -= ny)
    col > nx && (col -= nx)
    opd = _interpolated_sample(screen.input, row, col, screen.grid)
    # This permutation writes each retained OPD sample exactly once.
    @inbounds screen.sampled[row, col] = opd
    return Proper._entrance_phase(value, opd, screen.phase)
end

# Host grids and screens without a preceding FFT use the ordinary two steps.
function _step_train_segment!(owner::RuntimeOPDTrainOwner, ::TrainRuntimeOPD{I}, empty, phase) where {I}
    _step_opd_optic!(owner.train.workspace, owner.inputs[I], owner.train.plan.steps[I],
        owner.train.workspace.masks[I], owner.interpolation[I], phase)
    return nothing
end
