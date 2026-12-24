struct _PyramidWorkerPolicy
    count::Int
    bytes::Int
    fft_threads::Int
    tune::Bool
    cache_dir::Union{Nothing,String}
end

const _pyramid_workers = Base.ScopedValues.ScopedValue(_PyramidWorkerPolicy(1, 0, 1, false, nothing))

"""
    WavefrontSensors.with_pyramid_workers(f, count; scratch_bytes=256 * 1024^2)

Request up to `count` CPU workers (including the caller) for Pyramid photon-rate
stages prepared inside `f`. The prepared stages retain their workers. Use one FFTW
thread during both sensor construction and preparation. Other FFT providers,
multithreaded plans and accelerators keep the ordinary execution path.

The default Julia thread pool, modulation count and `scratch_bytes` limit the
worker count. This per-stage budget covers additional optical arrays, excluding
FFT handles and Julia tasks. Contributions are added in the original
modulation order. As with serial execution, one caller owns
the stage and its buffers until the exposure completes.
"""
function with_pyramid_workers(f::F, count::Int; scratch_bytes::Int=256 * 1024^2) where {F}
    return _with_pyramid_workers(f, count, scratch_bytes, false)
end

function _with_pyramid_workers(f::F, count, scratch_bytes, tune, cache_dir=nothing,
        fft_threads=1) where {F}
    count > 0 || throw(ArgumentError("Pyramid worker count must be positive"))
    scratch_bytes >= 0 || throw(ArgumentError("Pyramid scratch budget must be nonnegative"))
    fft_threads > 0 || throw(ArgumentError("Pyramid FFT thread limit must be positive"))
    policy = _PyramidWorkerPolicy(count, scratch_bytes, fft_threads, tune, cache_dir)
    return Base.ScopedValues.with(f, _pyramid_workers => policy)
end

_pyramid_single_thread_fft(field) = false
_pyramid_single_thread_fft(::Matrix{<:Union{ComplexF32,ComplexF64}}) =
    _native_fftw() && FFTW.get_num_threads() == 1

# Only the two events and an empty job slot need to survive on an idle task.
# In particular the scheduler must not retain the previous graph or its arrays.
mutable struct _PyramidSignal{J}
    start::Base.Event
    done::Base.Event
    job::Union{Nothing,J}
    failure::Union{Nothing,Base.CapturedException}
end

# Partition only the output pixels. All partitions read the same ordered
# prefix of completed helper planes, including in a partial final batch.
struct _PyramidPartition
    index::Int
    count::Int
    initialize::Bool
end

# The caller and helpers publish complex fields in modulation order.
# No helper intensity planes are needed for the tiled inverse.
struct _PyramidTileBatch{F,D}
    fields::F
    detection::D
end

_PyramidTileBatch(fields) = _PyramidTileBatch(fields, nothing)

# Keep the job on a separate stack frame so a parked task retains no scratch.
@noinline function _run_pyramid_job!(signal)
    job = something(signal.job)
    _execute_pyramid_work!(job, job.work)
    return nothing
end

function _serve_pyramid!(signal)
    while true
        wait(signal.start)
        try
            _run_pyramid_job!(signal)
        catch err
            signal.failure = Base.CapturedException(err, catch_backtrace())
        finally
            signal.job = nothing
            notify(signal.done)
        end
    end
end

# One stable reference crosses the event boundary without boxing the bindings.
mutable struct _PyramidJob{W,F,I,P}
    const workspace::W
    const front_end::F
    const input::I
    const planes::P
    work::Union{Int,_PyramidPartition}
end

function _execute_pyramid_work!(job, point::Int)
    return _pyramid_one_point!(job.workspace, job.front_end, job.input, point, true, job.planes)
end

function _execute_pyramid_work!(job, part::_PyramidPartition)
    parent = pyramid_propagation_workspace(job.front_end)
    return _finish_pyramid_partition!(job.workspace, parent, job.planes, part)
end

function _pyramid_worker(job)
    signal = _PyramidSignal{typeof(job)}(Base.Event(true), Base.Event(), nothing, nothing)
    notify(signal.done)
    task = Threads.@spawn _serve_pyramid!(signal)
    return (; job, signal, task)
end

# The parent computes the phase once. Helpers only read it, the sampled mask,
# the input and the modulation factors. Their FFT plans and writes are private.
function _pyramid_one_point!(ws, front_end, input::PupilFunction, index, initialize, planes)
    phase = _pyramid_point_storage(pyramid_propagation_workspace(front_end)).field
    n = size(input.opd, 1)
    active = div(size(phase, 1) - n, 2) .+ (1:n)
    pupil = view(phase, active, active)
    scale, _ = _pupil_scales(input, front_end.source, real(eltype(phase)))
    return _pyramid_propagate_point!(planes, ws, n, front_end, index, initialize) do point
        _modulated_pupil_field(input.amplitude, pupil, front_end.modulation, point, scale)
    end
end

function _pyramid_one_point!(ws, front_end, input::ElectricField, index, initialize, planes)
    n = size(input.values, 1)
    return _pyramid_propagate_point!(planes, ws, n, front_end, index, initialize) do point
        _modulated_electric_field(input.values, front_end.modulation, point)
    end
end

function _pyramid_propagate_point!(incident::F, planes, ws, n, front_end, index, initialize) where {F}
    return _pyramid_range!(incident, ws.intensity, ws, n, front_end.phase_mask.psf_centering,
        index:index, initialize)
end

function _pyramid_propagate_point!(incident::F, ::_PyramidTileBatch, ws, n, front_end,
        index, initialize) where {F}
    return _pyramid_to_final_axis!(_pyramid_point_storage(ws), incident(index), ws)
end

function _pyramid_team_uses_tiles(ws, input)
    points = _pyramid_point_storage(ws)
    n = input.metadata.dimensions[1]
    active = div(size(points.focal_field, 1) - n, 2) .+ (1:n)
    return _pyramid_tiles_fit(points, ws.intensity, active)
end

function _prepare_pyramid_workers(front_end, input, ws)
    policy = _pyramid_workers[]
    points = modulation_point_count(front_end.modulation)
    limit = min(policy.count, Threads.nthreads(:default), points)
    fft_limit = min(policy.fft_threads, Threads.nthreads(:default))
    ws.single_thread_fft || return nothing
    tiled = _pyramid_team_uses_tiles(ws, input)
    tune_width = policy.tune && tiled
    max(limit, fft_limit) > 1 || tune_width || return nothing
    storage = _pyramid_point_storage(ws)
    field = storage.focal_field
    _pyramid_single_thread_fft(field) || return nothing
    centered = front_end.phase_mask.psf_centering
    columns = storage.column_fft
    tile_bytes = isnothing(columns) || isnothing(columns.tiles) ? 0 : sizeof(columns.tiles.tile)
    # Joint tuning lends the same buffers to whole-axis threaded FFTs,
    # which still need independent intensity images.
    need_intensity = !tiled || fft_limit > 1
    bytes = (need_intensity ? sizeof(ws.intensity) : 0) +
        (centered ? 1 : 2) * sizeof(field) + tile_bytes
    extra = min(limit - 1, div(policy.bytes, bytes))
    iszero(extra) && fft_limit == 1 && !tune_width && return nothing

    n = input.metadata.dimensions[1]
    function make_buffer(_)
        scratch = _pyramid_point_storage(field, front_end.propagation.plan, n, (n, 0),
            ws.pyramid_mask; reuse_spectrum=centered)
        PyramidRateWorkspace(scratch, ws.pyramid_mask, ws.phasor,
            need_intensity ? similar(ws.intensity) : nothing, NoPyramidModulationBatchWorkspace(), true)
    end
    if policy.tune
        width = tiled ? size(columns.tiles.tile, 2) : 0
        path = _pyramid_cache_path(policy, front_end, input, field, points, bytes, width)
        return _tune_pyramid_workers(make_buffer, front_end, input, points, bytes,
            path, extra + 1, fft_limit, width)
    end
    return _pyramid_team(front_end, input, map(make_buffer, 1:extra), points)
end

function _pyramid_team(front_end, input, buffers, points, detection=nothing)
    parent = pyramid_propagation_workspace(front_end)
    planes = if _pyramid_team_uses_tiles(parent, input)
        fields = [_pyramid_point_storage(parent).pupil_field]
        append!(fields, (ws.points.pupil_field for ws in buffers))
        _PyramidTileBatch(FixedSizeVectorDefault{eltype(fields)}(fields), detection)
    else
        storage = map(ws -> ws.intensity, buffers)
        FixedSizeVectorDefault{eltype(storage)}(storage)
    end
    # A narrower inverse can also win for the caller alone.
    isempty(buffers) && return (; points, planes, helpers=1:0)
    helpers = map(buffers) do local_ws
        _pyramid_worker(_PyramidJob(local_ws, front_end, input, planes, 0))
    end
    return (; points, planes, helpers=FixedSizeVectorDefault{eltype(helpers)}(helpers))
end

function _prepare_pyramid_phase!(ws, front_end, input::PupilFunction)
    _, cycles = _pupil_scales(input, front_end.source, eltype(ws.intensity))
    _pupil_phase!(_pyramid_point_storage(ws), input.opd, cycles)
    return nothing
end

_prepare_pyramid_phase!(ws, front_end, input::ElectricField) = nothing

@inline function _prepared_pyramid_rate!(::Nothing, front_end, input, launch, execute_fft!)
    return _pyramid_native_rate!(front_end, input, launch, execute_fft!)
end

# Completion stays signalled until the next submission, so a join interrupted
# after any number of waits can safely drain the entire team again.
function _join_pyramid_workers!(helpers)
    failure = nothing
    for helper in helpers
        signal = helper.signal
        wait(signal.done)
        isnothing(failure) && (failure = signal.failure)
        signal.failure = nothing
    end
    return failure
end

# Fetch the destination once for several consecutive modulation points.
# Keep a bounded number of streams even when the worker count is large.
# Each addition rounds in the same order as the serial exposure.
function _add_pyramid_planes!(out, planes::Tuple, indices)
    @inbounds @simd for i in indices
        value = out[i]
        for plane in planes
            value += plane[i]
        end
        out[i] = value
    end
    return out
end

function _merge_pyramid_points!(out, planes, indices=eachindex(out))
    i = 1
    while i + 3 <= length(planes)
        group = let first = i
            ntuple(k -> planes[first + k - 1], Val(4))
        end
        _add_pyramid_planes!(out, group, indices)
        i += 4
    end
    if i + 1 <= length(planes)
        _add_pyramid_planes!(out, (planes[i], planes[i + 1]), indices)
        i += 2
    end
    i <= length(planes) && _add_pyramid_planes!(out, (planes[i],), indices)
    return out
end

function _merge_pyramid_partition!(out, planes, part)
    n = length(out)
    first = fld((part.index - 1) * n, part.count) + 1
    last = fld(part.index * n, part.count)
    return _merge_pyramid_points!(out, view(planes, 1:(part.count - 1)), first:last)
end

function _finish_pyramid_partition!(ws, parent, planes, part)
    return _merge_pyramid_partition!(parent.intensity, planes, part)
end

# All masked fields are complete. Assign whole output blocks to one
# worker each and use its private tile and plan for every point. Preserve
# the caller's normalized field when a diagnostic workspace is bound.
function _finish_pyramid_partition!(ws, parent, batch::_PyramidTileBatch, part)
    tiles = isnothing(batch.detection) ? _pyramid_point_storage(ws).column_fft.tiles :
        batch.detection[part.index]
    points = _pyramid_point_storage(parent)
    reuse = points.pupil_field === points.focal_field
    n, width = size(tiles.tile)
    blocks = n ÷ width
    first = fld((part.index - 1) * blocks, part.count)
    stop = fld(part.index * blocks, part.count)
    for block in first:(stop - 1)
        column = block * width + 1
        for point in 1:part.count
            _pyramid_detect_block!(parent.intensity, batch.fields[point], tiles, column,
                point != 1 || reuse, point == 1 && part.initialize)
        end
    end
    return parent.intensity
end

_pyramid_work(point::Int, i) = point + i
_pyramid_work(part::_PyramidPartition, i) = _PyramidPartition(i + 1, part.count, part.initialize)

function _pyramid_caller!(ws, front_end, input, planes, point::Int)
    return _pyramid_one_point!(ws, front_end, input, point, point == 1, planes)
end

function _pyramid_caller!(ws, front_end, input, planes, part::_PyramidPartition)
    return _finish_pyramid_partition!(ws, ws, planes, part)
end

# A batch is either a group of independent propagations or a group of
# disjoint output partitions. Both must drain before any plane is reused.
function _pyramid_batch!(ws, front_end, input, helpers, planes, point)
    failure = try
        Base.disable_sigint() do
            for (i, helper) in enumerate(helpers)
                helper.job.work = _pyramid_work(point, i)
                signal = helper.signal
                signal.job = helper.job
                reset(signal.done)
                notify(signal.start)
            end
        end
        _pyramid_caller!(ws, front_end, input, planes, point)
        _join_pyramid_workers!(helpers)
    catch
        # A second interrupt must not strand a reader during cleanup.
        Base.disable_sigint() do
            _join_pyramid_workers!(helpers)
        end
        rethrow()
    end
    isnothing(failure) || throw(failure)
    return nothing
end

function _finish_pyramid_batch!(ws, front_end, input, helpers, planes, part)
    isempty(helpers) && return nothing
    # Keep small sums on the caller to avoid another round of wakeups.
    if sizeof(ws.intensity) * length(helpers) >= 1024^2
        _pyramid_batch!(ws, front_end, input, helpers, planes, part)
    else
        _merge_pyramid_points!(ws.intensity, view(planes, 1:length(helpers)))
    end
    return nothing
end

function _finish_pyramid_batch!(ws, front_end, input, helpers, planes::_PyramidTileBatch, part)
    # Even a caller-only tail still needs its final inverse.
    return _pyramid_batch!(ws, front_end, input, helpers, planes, part)
end

function _prepared_pyramid_rate!(workers, front_end, input, launch, execute_fft!)
    ws = pyramid_propagation_workspace(front_end)
    _prepare_pyramid_phase!(ws, front_end, input)
    # A partial sum per worker changes Float32 rounding. Even tiny differences
    # can change digitized counts and subsequent commands. Add each point
    # in serial order before reusing the batch's fields or intensities.
    stride = length(workers.helpers) + 1
    for point in 1:stride:workers.points
        count = min(stride - 1, workers.points - point)
        helpers = view(workers.helpers, 1:count)
        _pyramid_batch!(ws, front_end, input, helpers, workers.planes, point)
        part = _PyramidPartition(1, count + 1, point == 1)
        _finish_pyramid_batch!(ws, front_end, input, helpers, workers.planes, part)
    end
    return ws.intensity
end
