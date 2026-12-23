struct _PyramidWorkerPolicy
    count::Int
    bytes::Int
    tune::Bool
    cache_dir::Union{Nothing,String}
end

const _pyramid_workers = Base.ScopedValues.ScopedValue(_PyramidWorkerPolicy(1, 0, false, nothing))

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

function _with_pyramid_workers(f::F, count, scratch_bytes, tune, cache_dir=nothing) where {F}
    count > 0 || throw(ArgumentError("Pyramid worker count must be positive"))
    scratch_bytes >= 0 || throw(ArgumentError("Pyramid scratch budget must be nonnegative"))
    policy = _PyramidWorkerPolicy(count, scratch_bytes, tune, cache_dir)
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

# Keep the job on a separate stack frame so a parked task retains no scratch.
@noinline function _run_pyramid_job!(signal)
    job = something(signal.job)
    _pyramid_one_point!(job.workspace, job.front_end, job.input, job.point, true)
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
mutable struct _PyramidJob{W,F,I}
    const workspace::W
    const front_end::F
    const input::I
    point::Int
end

function _pyramid_worker(job)
    signal = _PyramidSignal{typeof(job)}(Base.Event(true), Base.Event(), nothing, nothing)
    notify(signal.done)
    task = Threads.@spawn _serve_pyramid!(signal)
    return (; job, signal, task)
end

# The parent computes the phase once. Helpers only read it, the sampled mask,
# the input and the modulation factors. Their FFT plans and writes are private.
function _pyramid_one_point!(ws, front_end, input::PupilFunction, index, initialize)
    phase = _pyramid_point_storage(pyramid_propagation_workspace(front_end)).field
    n = size(input.opd, 1)
    active = div(size(phase, 1) - n, 2) .+ (1:n)
    pupil = view(phase, active, active)
    scale, _ = _pupil_scales(input, front_end.source, eltype(ws.intensity))
    return _pyramid_range!(ws.intensity, ws, n, front_end.phase_mask.psf_centering,
            index:index, initialize) do point
        _modulated_pupil_field(input.amplitude, pupil, front_end.modulation, point, scale)
    end
end

function _pyramid_one_point!(ws, front_end, input::ElectricField, index, initialize)
    return _pyramid_range!(ws.intensity, ws, size(input.values, 1),
            front_end.phase_mask.psf_centering, index:index, initialize) do point
        _modulated_electric_field(input.values, front_end.modulation, point)
    end
end

function _prepare_pyramid_workers(front_end, input, ws)
    policy = _pyramid_workers[]
    points = modulation_point_count(front_end.modulation)
    limit = min(policy.count, Threads.nthreads(:default), points)
    limit > 1 && ws.single_thread_fft || return nothing
    storage = _pyramid_point_storage(ws)
    field = storage.focal_field
    _pyramid_single_thread_fft(field) || return nothing
    centered = front_end.phase_mask.psf_centering
    columns = storage.column_fft
    tile_bytes = isnothing(columns) || isnothing(columns.tiles) ? 0 : sizeof(columns.tiles.tile)
    bytes = sizeof(ws.intensity) + (centered ? 1 : 2) * sizeof(field) + tile_bytes
    extra = min(limit - 1, div(policy.bytes, bytes))
    iszero(extra) && return nothing

    n = input.metadata.dimensions[1]
    path = _pyramid_cache_path(policy, front_end, input, field, points, bytes)
    cached = _read_pyramid_count(path, extra + 1)
    if cached == 1
        @info "CPU Pyramid modulation" pupil=n points selected=1 extra_bytes=0 cache_hit=true
        return nothing
    end

    function make_buffer(_)
        scratch = _pyramid_point_storage(field, front_end.propagation.plan, n, (n, 0),
            ws.pyramid_mask; reuse_spectrum=centered)
        PyramidRateWorkspace(scratch, ws.pyramid_mask, ws.phasor,
            similar(ws.intensity), NoPyramidModulationBatchWorkspace(), true)
    end
    buffers = map(make_buffer, 1:(isnothing(cached) ? extra : cached - 1))
    if !isnothing(cached)
        if _valid_pyramid_team(front_end, input, buffers, points)
            @info "CPU Pyramid modulation" pupil=n points selected=cached extra_bytes=(cached - 1) * bytes cache_hit=true
            return _pyramid_team(front_end, input, buffers, points)
        end
        # The FFT plans may differ across processes. Reuse the allocated
        # buffers and repeat the search if the cached team loses equivalence.
        append!(buffers, map(make_buffer, cached:extra))
    end
    if policy.tune
        count = _tune_pyramid_workers(front_end, input, buffers, points, bytes, path)
        count == 1 && return nothing
        resize!(buffers, count - 1)
    end
    return _pyramid_team(front_end, input, buffers, points)
end

function _pyramid_team(front_end, input, buffers, points)
    helpers = map(buffers) do local_ws
        _pyramid_worker(_PyramidJob(local_ws, front_end, input, 0))
    end
    return (; points, helpers=FixedSizeVectorDefault{eltype(helpers)}(helpers))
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
function _add_pyramid_planes!(out, planes::Tuple)
    @inbounds @simd for i in eachindex(out, planes...)
        value = out[i]
        for plane in planes
            value += plane[i]
        end
        out[i] = value
    end
    return out
end

function _merge_pyramid_points!(out, helpers)
    count = length(helpers)
    i = 1
    while i + 3 <= count
        planes = let first = i
            ntuple(k -> helpers[first + k - 1].job.workspace.intensity, Val(4))
        end
        _add_pyramid_planes!(out, planes)
        i += 4
    end
    if i + 1 <= count
        _add_pyramid_planes!(out, (helpers[i].job.workspace.intensity,
            helpers[i + 1].job.workspace.intensity))
        i += 2
    end
    i <= count && _add_pyramid_planes!(out, (helpers[i].job.workspace.intensity,))
    return out
end

function _prepared_pyramid_rate!(workers, front_end, input, launch, execute_fft!)
    ws = pyramid_propagation_workspace(front_end)
    _prepare_pyramid_phase!(ws, front_end, input)
    # A partial sum per worker changes Float32 rounding. Even tiny differences
    # can change digitized counts and subsequent commands. Return one plane per
    # helper and add it in serial point order before reusing that plane.
    stride = length(workers.helpers) + 1
    for point in 1:stride:workers.points
        count = min(stride - 1, workers.points - point)
        helpers = view(workers.helpers, 1:count)
        failure = try
            # Defer Ctrl-C only across publication of the jobs and their wakeups.
            Base.disable_sigint() do
                for (i, helper) in enumerate(helpers)
                    helper.job.point = point + i
                    signal = helper.signal
                    signal.job = helper.job
                    reset(signal.done)
                    notify(signal.start)
                end
            end
            _pyramid_one_point!(ws, front_end, input, point, point == 1)
            _join_pyramid_workers!(helpers)
        catch
            # A second interrupt must not strand a reader during cleanup.
            Base.disable_sigint() do
                _join_pyramid_workers!(helpers)
            end
            rethrow()
        end
        isnothing(failure) || throw(failure)
        _merge_pyramid_points!(ws.intensity, helpers)
    end
    return ws.intensity
end
