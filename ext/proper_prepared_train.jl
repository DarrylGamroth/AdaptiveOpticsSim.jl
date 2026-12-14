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

# Keep the two axes that PROPER used to form the quadratic
# phase. PROPER supplies the folded FFT indices, including the Nyquist sample.
struct TrainAxisPhase{T,V<:AbstractVector{T}} <: AbstractMatrix{T}
    x::V
    y::V
end
Adapt.@adapt_structure TrainAxisPhase
Base.size(p::TrainAxisPhase) = (length(p.y), length(p.x))
Base.@propagate_inbounds Base.getindex(p::TrainAxisPhase, i::Int, j::Int) =
    p.x[j] * p.y[i]

function _axis_phase(phase, workspace, scale)
    ny, nx = size(phase)
    nx <= length(workspace.xphase) && ny <= length(workspace.yphase) || return nothing
    # Preserve the order (scale * x[j]) * y[i] at field precision. Check
    # every entry before discarding the table. A different PROPER backend
    # may have used direct phases and left stale factors in its workspace.
    x = scale .* view(workspace.xphase, 1:nx)
    y = copy(view(workspace.yphase, 1:ny))
    isempty(phase) || all(phase .== transpose(x) .* y) || return nothing
    return TrainAxisPhase(x, y)
end

_cache_propagation(p, ctx, ::Val{:planes}) = p
function _cache_propagation(p, ctx, ::Val{:axes})
    workspace = Proper.qphase_workspace(ctx)
    before = _axis_phase(p.before, workspace, one(p.scale))
    transfer = _axis_phase(p.transfer, workspace, p.scale)
    after = _axis_phase(p.after, workspace, one(p.scale))
    any(isnothing, (before, transfer, after)) && return nothing
    return Proper.PreparedPropagation(before, transfer, after, p.field, p.forward,
        p.backward, p.direction, p.scale)
end

_phase_bytes(p::TrainAxisPhase) = sizeof(p.x) + sizeof(p.y)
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

function _prepare_train_propagations!(wf, distance, context, cache)
    propagation = ()
    observe = function (operation, wavefront, dz, ctx)
        kind = operation === Proper.prop_stw && wavefront.reference_surface !== Proper.SPHERICAL ?
            :ptp : _train_propagation_kind(operation)
        p = Proper.prepare_propagation(wavefront, dz, ctx; kind)
        propagation = (propagation..., _cache_propagation(p, ctx, cache))
        operation(wavefront, dz, ctx)
    end
    Proper._prop_propagate!(wf, distance, Proper.PropagateOptions(false), context, observe)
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

function _prepare_train_multiplier(field, target)
    values = Backends.host_array(field)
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

function _prepare_train_execution(owner, target)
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

function _prepare_train_execution(owner, target, cache::Union{Val{:planes},Val{:axes}};
        cache_masks=cache === Val(:planes), cache_limit=128 * 1024 * 1024)
    cache_limit >= 0 || throw(AOG.AlgorithmGraphError("prepared train cache budget must be nonnegative"))
    plan, w = owner.plan, owner.workspace
    wf, context = w.wavefront, w.context
    # Host qualification tests may not have exercised the accelerator warmup.
    # The ordinary trajectory establishes the same final FFT alias in that case.
    if wf.field !== Proper.fft_workspace(context).scratch
        _propagate_train_field!(owner, nothing)
    end
    if wf.field !== Proper.fft_workspace(context).scratch
        AOG.reset_graph_node!(owner)
        return nothing
    end
    _begin_optical_train!(owner)
    propagation = ()
    multipliers = ()
    pending = ()
    segments = ()
    cache_bytes = 0
    # Bound retained acceleration storage for other configurable trains. The
    # numerical fallback remains available when this cold resource budget is exceeded.
    for (index, step) in enumerate(plan.steps)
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
            distance = step.op === :propagate ? step.distance_m : Proper.prop_get_distancetofocus(wf) + step.offset_m
            current = _prepare_train_propagations!(wf, distance, context, cache)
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
            _train_optic!(wf, step, w.masks[index], context)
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
            fill!(wf.field, one(eltype(wf.field)))
            _train_optic!(wf, step, w.masks[index], context)
            mask = _prepare_train_multiplier(wf.field, target)
            pending = (pending..., mask)
            cache_bytes += sizeof(parent(mask))
        end
        if cache_bytes > cache_limit
            AOG.reset_graph_node!(owner)
            return nothing
        end
    end
    segments = (segments..., TrainPropagationSegment(propagation, multipliers, pending, nothing))
    execution = PreparedTrainExecution(segments, _wavefront_geometry(wf), wf.field, similar(wf.field, 0, 0),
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
