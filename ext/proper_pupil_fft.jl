# A centered p × p pupil straddles the FFT origin. Transform only its
# two occupied runs on the first axis. The omitted runs remain zero
# until the second transform mixes them, which must use the full grid.
struct PupilFFT{A,F,S}
    field::A
    first_axis::F
    second_axis::S
end

_axis_plan(values, dim) =
    Backends._prepare_inplace_fft(Backends.plan_fft_backend!(values, (dim,)))

function _prepare_pupil_fft(field, p, layout)
    n = size(field, 1)
    ranges = (1:cld(p, 2), (n - fld(p, 2) + 1):n)
    first_axis, dim = _pupil_strips(field, ranges, layout)
    return PupilFFT(field, first_axis, _axis_plan(field, dim))
end

# Contiguous columns transform directly in place. The remaining full
# transform then reads strided rows.
function _pupil_strips(field, ranges, ::Val{:strided})
    strips = map(ranges) do range
        columns = view(field, :, range)
        (; columns, plan=_axis_plan(columns, 1))
    end
    return strips, 2
end

_transform_strip!(strip) = Backends.enqueue_fft_plan!(strip.columns, strip.plan)

# If striding the full grid is expensive, transform the rows first.
# Transpose only the occupied rows, leaving dimension one contiguous
# for the final FFT. Equal halves can reuse one scratch and plan.
struct PupilRows{R,A,P}
    rows::R
    scratch::A
    plan::P
end

function _pupil_rows(field, range)
    rows = view(field, range, :)
    scratch = similar(field, size(field, 2), length(range))
    return PupilRows(rows, scratch, _axis_plan(scratch, 1))
end

function _pupil_strips(field, ranges, ::Val{:transposed})
    left, right = ranges
    first = _pupil_rows(field, left)
    last = length(left) == length(right) ?
        PupilRows(view(field, right, :), first.scratch, first.plan) :
        _pupil_rows(field, right)
    return (first, last), 1
end

function _transform_strip!(strip::PupilRows)
    _transpose_pupil!(strip.scratch, strip.rows)
    Backends.enqueue_fft_plan!(strip.scratch, strip.plan)
    _transpose_pupil!(strip.rows, strip.scratch)
end

function _transpose_pupil!(dest, src)
    Backends._transpose_fft_planes!(Backends.execution_style(dest), dest, src,
        Backends.launch_kernel_async!)
end

_transpose_pupil!(dest::StridedMatrix, src::StridedMatrix) =
    LinearAlgebra.transpose!(dest, src)

# Proper's in-place FFT plans overwrite and return their bound field.
function Base.:*(plan::PupilFFT, field::AbstractMatrix)
    field === plan.field || throw(AOG.AlgorithmGraphError("pupil FFT field changed"))
    foreach(_transform_strip!, plan.first_axis)
    Backends.enqueue_fft_plan!(field, plan.second_axis)
    return field
end

# A live screen can contain nonfinite samples. Never infer support from
# the current frame, and do not carry a pupil bound past a propagation.
function _pupil_fft_step(owner)
    owner.workspace.pupil_only || return nothing
    plan = owner.plan
    plan.resolution >= 1024 || return nothing
    2 <= plan.pupil_resolution <= fld(plan.resolution, 4) || return nothing
    for (index, step) in pairs(plan.steps)
        step.op in (:propagate, :propagate_to_focus) && return index
        step.op in (:lens, :multiply, :circular_aperture, :circular_obscuration) ||
            return nothing
    end
    return nothing
end

_pupil_fft_layout(target) = nothing
_pupil_fft_layout(::Backends.AcceleratorComputeDevice{Backends.CUDABackend}) = Val(:strided)
_pupil_fft_layout(::Backends.AcceleratorComputeDevice{Backends.AMDGPUBackend}) = Val(:transposed)
_pupil_fft_layout(::Backends.HostComputeDevice) = Val(:transposed)

# Proper batches adjacent propagations of one concrete type. Widen only
# the forward plan to a closed union. All subsequent transforms keep the
# original full-grid plans and the same phase, gain and join ordering.
function _with_forward_plan(p::Proper.PreparedPropagation{T,A,Q,R,F,B}, forward,
        ::Type{S}) where {T,A,Q,R,F,B,S}
    return Proper.PreparedPropagation{T,A,Q,R,Union{F,S},B}(p.before, p.transfer,
        p.after, p.field, forward, p.backward, p.direction, p.scale)
end

function _prune_first_fft(propagation, width, layout)
    p = first(propagation)
    fft = _prepare_pupil_fft(p.field, width, layout)
    return ntuple(length(propagation)) do i
        step = propagation[i]
        _with_forward_plan(step, i == 1 ? fft : step.forward, typeof(fft))
    end
end

function _prune_first_segment(segments, owner, target)
    layout = _pupil_fft_layout(target)
    isnothing(layout) && return segments
    isnothing(_pupil_fft_step(owner)) && return segments
    index = findfirst(_has_transforms, segments)
    isnothing(index) && return segments
    segment = segments[index]
    first(segment.propagation).direction > 0 || return segments
    transforms = _prune_first_fft(segment.propagation, owner.plan.pupil_resolution, layout)
    replacement = TrainPropagationSegment(transforms, segment.multipliers, segment.tail,
        segment.screen)
    return Base.setindex(segments, replacement, index)
end

_has_transforms(segment) = false
_has_transforms(segment::TrainPropagationSegment) = !isempty(segment.propagation)

# Ordinary CPU trains keep their per-surface checkpoints and geometry.
# Only the first drift needs a prepared transform. Keep that binding out
# of the immutable mask table shared by independent train owners.
struct PupilDrift{P,G}
    propagation::P
    geometry::G
end

_train_optics(workspace, ::Nothing) = workspace.masks
_train_optics(workspace, execution::PupilExecution) = execution.optics

# Expand the reflected axes once so Proper's CPU phase loop can read
# contiguous vectors. This takes O(n) storage per nonempty phase.
function _full_phase_axes(phase, indices)
    isempty(phase) && return phase
    return Proper.PhaseAxes(phase.x[indices], phase.y[indices])
end

function _cpu_drift_step(p)
    indices = FFTReflection(size(p.field, 1))
    return Proper.PreparedPropagation(_full_phase_axes(p.before, indices),
        _full_phase_axes(p.transfer, indices), _full_phase_axes(p.after, indices),
        p.field, p.forward, p.backward, p.direction, p.scale)
end

function _apply_cpu_phase!(field, phase)
    isempty(phase) || Proper._apply_separable_phase!(field, phase.x, phase.y)
    return nothing
end

function _train_optic!(wf, step, drift::PupilDrift, context)
    field = wf.field
    foreach(drift.propagation) do p
        p.field === field || throw(AOG.AlgorithmGraphError("pupil drift field changed"))
        _apply_cpu_phase!(field, p.before)
        if isempty(p.transfer)
            Proper._propagation_fft!(p)
        else
            # Plane-to-plane transfer includes the forward 1/n factor.
            p.forward * field
            _apply_cpu_phase!(field, p.transfer)
            p.backward * field
        end
        LinearAlgebra.rmul!(field, p.scale)
        _apply_cpu_phase!(field, p.after)
    end
    _restore_wavefront_geometry!(wf, drift.geometry)
    return nothing
end

Base.@nospecializeinfer function _prepare_train_execution(
        @nospecialize(owner), target::Backends.HostComputeDevice)
    index = _pupil_fft_step(owner)
    isnothing(index) && return nothing
    w, plan = owner.workspace, owner.plan
    eltype(w.wavefront.field) === ComplexF32 || return nothing
    geometry = _entrance_geometry(plan)
    _restore_wavefront_geometry!(geometry, owner.surfaces[index])
    step = plan.steps[index]
    distance = _train_distance(geometry, step)
    propagation = _prepare_train_propagations!(w.wavefront, geometry, distance,
        w.context, Val(:axes))
    _restore_wavefront_geometry!(w.wavefront, first(owner.surfaces))
    any(isnothing, propagation) && return nothing
    first(propagation).direction > 0 || return nothing
    transforms = _prune_first_fft(propagation, plan.pupil_resolution, _pupil_fft_layout(target))
    drift = PupilDrift(map(_cpu_drift_step, transforms), owner.surfaces[index + 1])
    return PupilExecution(Base.setindex(w.masks, drift, index))
end
