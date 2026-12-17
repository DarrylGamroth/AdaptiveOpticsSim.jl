# Larger batches amortize FFT submission and intermediate kernels, while this
# field-stack budget prevents the prepared stack from scaling without bound
# on larger propagation grids. The largest divisor within both limits is fixed
# during preparation; the repeated path performs no device query or tuning.
# A transposed FFT workspace owns another stack outside this main-stack bound.
const _PYRAMID_ACCELERATOR_MODULATION_BATCH_LIMIT = 32
const _PYRAMID_ACCELERATOR_MODULATION_BATCH_BUDGET_BYTES = 256 * 1024 * 1024

function _pyramid_modulation_batch_size(
    point_count::Int,
    plane_bytes::Int,
    batch_limit::Int=_PYRAMID_ACCELERATOR_MODULATION_BATCH_LIMIT,
    budget_bytes::Int=_PYRAMID_ACCELERATOR_MODULATION_BATCH_BUDGET_BYTES,
)
    point_count >= 1 || throw(InvalidConfiguration(
        "Pyramid modulation requires at least one point",
    ))
    plane_bytes >= 1 || throw(InvalidConfiguration(
        "Pyramid modulation field planes must occupy at least one byte",
    ))
    batch_limit >= 1 || throw(InvalidConfiguration(
        "Pyramid modulation batch limit must be positive",
    ))
    budget_bytes >= 1 || throw(InvalidConfiguration(
        "Pyramid modulation batch scratch budget must be positive",
    ))
    memory_limit = max(1, div(budget_bytes, plane_bytes))
    candidate_limit = min(
        point_count,
        batch_limit,
        memory_limit,
    )
    for candidate in candidate_limit:-1:1
        point_count % candidate == 0 && return candidate
    end
    return 1
end

@inline _pyramid_modulation_batch_limit(::AbstractExecutionStyle, field,
    point_count::Int, plane_bytes::Int, resolution::Int) =
    _PYRAMID_ACCELERATOR_MODULATION_BATCH_LIMIT

@inline _pyramid_modulation_batch_budget_bytes(::AbstractExecutionStyle, field,
    point_count::Int, plane_bytes::Int) =
    _PYRAMID_ACCELERATOR_MODULATION_BATCH_BUDGET_BYTES

# A backend may couple its batch cap to a particular FFT layout. By default
# the provider chooses its plans on the allocated stack.
function _pyramid_batch_policy(style, field, points, plane_bytes, resolution)
    limit = _pyramid_modulation_batch_limit(style, field, points, plane_bytes, resolution)
    budget = _pyramid_modulation_batch_budget_bytes(style, field, points, plane_bytes)
    return (; limit, budget, fft=style)
end

_pyramid_fft_layout(fft, field, count, stack_bytes) = fft

# A capacity query may probe neighboring rectangular shapes. Only preparing
# a propagation workspace requires a square FFT grid and provider plans.
function _pyramid_batch_capacity(style, field, points, resolution)
    plane_bytes = Base.checked_mul(sizeof(eltype(field)), length(field))
    policy = _pyramid_batch_policy(style, field, points, plane_bytes, resolution)
    count = _pyramid_modulation_batch_size(points, plane_bytes, policy.limit, policy.budget)
    return (; count, plane_bytes, policy.fft)
end

function _pyramid_batch_selection(style, field, points, resolution, previous=nothing)
    n, m = size(field)
    0 < resolution <= n == m || throw(InvalidConfiguration(
        "Pyramid modulation requires a square grid at least as wide as the pupil"))
    capacity = _pyramid_batch_capacity(style, field, points, resolution)
    count = capacity.count
    if !isnothing(previous)
        # Keep the accumulation order and concrete workspace family on resize.
        # A smaller retained divisor is valid even if the cap grew.
        0 < previous.batch_size <= count && iszero(rem(points, previous.batch_size)) ||
            throw(InvalidConfiguration(
                "Pyramid batch exceeds the new grid limits; prepare a new sensor"))
        count = previous.batch_size
    end
    stack_bytes = Base.checked_mul(count, capacity.plane_bytes)
    fft = isnothing(previous) ?
        _pyramid_fft_layout(capacity.fft, field, count, stack_bytes) : previous
    return (; count, stack_bytes, fft)
end

function _pyramid_modulation_batch_size(field::AbstractMatrix, points::Int,
        resolution::Int=size(field, 1))
    return _pyramid_batch_capacity(execution_style(field), field, points, resolution).count
end

@inline function _prepare_pyramid_modulation_batch(
    ::ScalarCPUStyle, field, phase_mask, modulation,
    ::PyramidPupilTiltStrategy)
    return NoPyramidModulationBatchWorkspace()
end

@inline function _prepare_pyramid_native_fft(field_stack)
    return (plan_repeated_fft_backend!(field_stack, (1, 2)),
        plan_repeated_bfft_backend!(field_stack, (1, 2)),
        NoPyramidModulationFFTWorkspace())
end

function _prepare_pyramid_transpose_fft(field_stack, columns=nothing)
    n, pad, batch = size(field_stack)
    isnothing(columns) || 0 < columns <= pad ||
        throw(DimensionMismatch("invalid Pyramid pupil width"))
    # Pack the active columns into the start of the inverse transform's buffer.
    # The forward transpose consumes them before the inverse writes that buffer.
    # Keep the packed layout even when resizing temporarily removes all padding.
    padding = isnothing(columns) ? nothing : div(pad - columns, 2)
    forward_input = isnothing(columns) ? field_stack :
        reshape(view(field_stack, 1:(n * columns * batch)), n, columns, batch)
    pair = _plan_transposed_fft(field_stack; forward_input)
    workspace = PyramidTransposeFFTWorkspace(pair.spectrum, last(pair.forward),
        first(pair.backward), forward_input, padding)
    return first(pair.forward), last(pair.backward), workspace
end

@inline _prepare_pyramid_modulation_fft(::AbstractExecutionStyle, field_stack,
    point_count::Int, resolution::Int) = _prepare_pyramid_native_fft(field_stack)

# A resized propagation owner preserves its concrete FFT workspace family,
# just as it preserves its prepared modulation batch size. Fresh preparation
# selects the qualified backend policy again.
@inline _resize_pyramid_modulation_fft(::NoPyramidModulationFFTWorkspace,
    field_stack) = _prepare_pyramid_native_fft(field_stack)
@inline function _resize_pyramid_modulation_fft(workspace::PyramidTransposeFFTWorkspace,
        field_stack)
    columns = isnothing(workspace.padding) ? nothing : size(workspace.forward_input, 2)
    return _prepare_pyramid_transpose_fft(field_stack, columns)
end

function _prepare_pyramid_modulation_batch(style::AcceleratorStyle, field,
        phase_mask, modulation, ::PyramidPupilTiltStrategy)
    phase_mask.psf_centering || return NoPyramidModulationBatchWorkspace()
    resolution = _pyramid_modulation_resolution(modulation)
    points = modulation_point_count(modulation)
    choice = _pyramid_batch_selection(style, field, points, resolution)
    phase = similar(field, resolution, resolution)
    weights = similar(field, real(eltype(field)), points)
    copyto!(weights, collect(modulation.amplitude_weights))
    return _pyramid_batch_workspace(field, choice, phase, weights)
end

_resize_pyramid_modulation_batch(batch::NoPyramidModulationBatchWorkspace, field) = batch

function _resize_pyramid_modulation_batch(batch::PyramidModulationBatchWorkspace, field)
    choice = _pyramid_batch_selection(execution_style(field), field,
        length(batch.operating_weights), size(batch.pupil_phase, 1), batch)
    return _pyramid_batch_workspace(field, choice, batch.pupil_phase, batch.operating_weights)
end

_prepare_pyramid_modulation_fft(previous::PyramidModulationBatchWorkspace, stack,
    points, resolution) = _resize_pyramid_modulation_fft(previous.fft_workspace, stack)

function _pyramid_batch_workspace(field, choice, phase, weights)
    stack = similar(field, size(field)..., choice.count)
    forward, backward, workspace = _prepare_pyramid_modulation_fft(
        choice.fft, stack, length(weights), size(phase, 1))
    return PyramidModulationBatchWorkspace(stack, phase, weights, forward, backward,
        choice.count, workspace)
end

# Count payloads owned by the batch, excluding other propagation buffers,
# provider metadata and allocator rounding. The packed input is a view.
_pyramid_fft_work_bytes(plan) = nothing
_pyramid_fft_storage(::NoPyramidModulationFFTWorkspace) =
    (; layout=:native, spectrum_bytes=0, packed_bytes=0, intensity_bytes=0,
        callbacks=:none, plans=())
_pyramid_fft_storage(ws::PyramidTransposeFFTWorkspace) =
    (; layout=:transposed, spectrum_bytes=sizeof(ws.field_stack),
        packed_bytes=isnothing(ws.padding) ? 0 : sizeof(ws.forward_input),
        intensity_bytes=0, callbacks=:none, plans=(ws.fft_plan, ws.bfft_plan))

function _pyramid_batch_storage(batch::PyramidModulationBatchWorkspace)
    fft = _pyramid_fft_storage(batch.fft_workspace)
    stack_bytes = sizeof(batch.field_stack)
    phase_bytes = sizeof(batch.pupil_phase)
    weight_bytes = sizeof(batch.operating_weights)
    owned_bytes = Base.checked_add(stack_bytes, fft.spectrum_bytes, phase_bytes, weight_bytes)
    plans = (batch.fft_plan, batch.bfft_plan, fft.plans...)
    work = map(_pyramid_fft_work_bytes, plans)
    # Opaque providers cannot promise that their plans are scratch-free.
    work_bytes = any(isnothing, work) ? nothing : foldl(Base.checked_add, work)
    total_bytes = isnothing(work_bytes) ? nothing : Base.checked_add(owned_bytes, work_bytes)
    views = (; fft.packed_bytes, fft.intensity_bytes)
    return (; batch.batch_size, fft.layout, fft.callbacks, stack_bytes, fft.spectrum_bytes,
        phase_bytes, weight_bytes, views, owned_bytes, work_bytes, total_bytes)
end
