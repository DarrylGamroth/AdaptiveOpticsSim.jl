"""
    WavefrontSensors.with_pyramid_tuning(f; max_workers=Threads.nthreads(:default),
        max_fft_threads=1, scratch_bytes=256 * 1024^2, cache_dir=nothing)

Time feasible CPU modulation and FFTW thread counts for each Pyramid rate
stage prepared by `f`. For a tiled winner, also tune the final inverse block
width using median and p95 exposure times. Narrower blocks reuse the same
scratch and must reproduce the original native intensity exactly.
The limits and fallbacks are those of [`with_pyramid_workers`](@ref).
Trials use a synthetic pupil and private outputs. No graph, detector or source
state advances. Only the selected workers remain bound to the live stage.
Set `max_fft_threads` above one to also try powers of two and the capped
limit. Each worker gets a private plan. Their total FFT threads cannot exceed
the default Julia pool. Threaded FFTs may change floating-point rounding.
Pass a trusted local `cache_dir` to reuse the selected configuration across preparations.
A hit skips timing and checks any alternative against serial native intensity
with the new FFT plans. Delete the directory entries to retune after load changes.
Without a directory each invocation repeats the search.
"""
function with_pyramid_tuning(f::F; max_workers::Int=Threads.nthreads(:default),
        max_fft_threads::Int=1, scratch_bytes::Int=256 * 1024^2,
        cache_dir::Union{Nothing,AbstractString}=nothing) where {F}
    !isnothing(cache_dir) && isempty(strip(cache_dir)) &&
        throw(ArgumentError("Pyramid cache directory must be nonempty"))
    directory = isnothing(cache_dir) ? nothing : abspath(cache_dir)
    return _with_pyramid_workers(f, max_workers, scratch_bytes, true, directory, max_fft_threads)
end

# Input bindings can be uninitialized at graph preparation. Use the declared
# shape and precision only, with asymmetric structure to exercise the mask.
function _pyramid_probe(input::PupilFunction{M,S,A,O,B}) where {M,S,A,O,B}
    T = eltype(input.opd)
    n = size(input.opd, 1)
    amplitude = ones(T, n, n)
    opd = T[1e-7 * sinpi((3i + 5j) / n) for i in 1:n, j in 1:n]
    return PupilFunction{M,S,Matrix{T},Matrix{T},B}(input.metadata, input.support,
        amplitude, opd, input.aperture_revision)
end

function _pyramid_probe(input::ElectricField)
    T = eltype(input.values)
    n = size(input.values, 1)
    values = T[cispi((3i + 5j) / n) for i in 1:n, j in 1:n]
    return ElectricField(input.metadata, values)
end

# Trial teams borrow prefixes of a single set of helper arrays and FFT plans.
# Their tasks bind only the probe and may be collected after selection.
function _pyramid_trial!(output, front_end, probe, team, count, factor)
    workers = count == 1 ? nothing :
        (; team.points, team.planes, helpers=view(team.helpers, 1:(count - 1)))
    return _pyramid_trial!(output, front_end, probe, workers, factor)
end

function _pyramid_trial!(output, front_end, probe, workers, factor)
    start = time_ns()
    native = _prepared_pyramid_rate!(workers, front_end, probe, launch_kernel!, execute_fft_plan!)
    bin2d!(output, native, factor)
    return time_ns() - start
end

# FFTW embeds the team size in each plan. Borrow the existing phase, spectrum
# and intensity planes, leaving the original sensor and its LGS plans intact.
# Use whole-axis transforms for threaded FFTs instead of column tiles.
function _threaded_pyramid_workspace(ws)
    storage = _pyramid_point_storage(ws)
    (; field, focal_field, pupil_field) = storage
    columns = storage.column_fft
    column_fft = isnothing(columns) ? nothing :
        _pyramid_column_fft(focal_field, length(columns.active), nothing)
    fft_plan = isnothing(columns) ? plan_repeated_fft_backend!(focal_field) :
        storage.fft_plan
    ifft_plan = plan_repeated_ifft_backend!(pupil_field)
    points = (; field, focal_field, pupil_field, fft_plan, ifft_plan, column_fft)
    return PyramidRateWorkspace(points, ws.pyramid_mask, ws.phasor, ws.intensity,
        NoPyramidModulationBatchWorkspace(), false)
end

function _pyramid_fft_group(front_end, buffers, threads)
    threads == 1 && return front_end, buffers
    return FFTW.set_num_threads(threads) do
        workspace = _threaded_pyramid_workspace(pyramid_propagation_workspace(front_end))
        propagation = PreparedPyramidPropagation(front_end.propagation.plan, workspace)
        optics = PyramidOpticalFrontEnd(front_end.phase_mask, front_end.modulation,
            propagation, front_end.pupil_samples, front_end.binning, front_end.source)
        return optics, map(_threaded_pyramid_workspace, buffers)
    end
end

struct _ThreadedPyramid{F,W}
    front_end::F
    team::W
    fft_threads::Int
end

@inline function _prepared_pyramid_rate!(execution::_ThreadedPyramid, front_end, input,
        launch, execute_fft!)
    return _prepared_pyramid_rate!(execution.team, execution.front_end, input,
        launch, execute_fft!)
end

function _pyramid_execution(optics, input, buffers, points, threads, detection=nothing)
    team = isempty(buffers) && isnothing(detection) ? nothing :
        _pyramid_team(optics, input, buffers, points, detection)
    return threads == 1 ? team : _ThreadedPyramid(optics, team, threads)
end

function _pyramid_candidates(limit, fft_limit, pool)
    pairs = Tuple{Int,Int}[]
    threads = 1
    while true
        for workers in 1:min(limit, pool ÷ threads)
            push!(pairs, (threads, workers))
        end
        threads == fft_limit && return pairs
        threads = min(2threads, fft_limit)
    end
end

# Relative L2 bounds allow FFT roundoff across decompositions. Within a
# decomposition the point order and the native intensity must remain exact.
function _pyramid_fft_agrees(native, reference)
    T = eltype(native)
    return isapprox(native, reference; atol=0, rtol=64eps(T))
end

function _pyramid_group_times(optics, probe, buffers, points, reference, output, factor)
    team = isempty(buffers) ? nothing : _pyramid_team(optics, probe, buffers, points)
    trial!(count) = _pyramid_trial!(output, optics, probe, team, count, factor)
    native = pyramid_propagation_workspace(optics).intensity
    fill!(native, NaN)
    trial!(1)
    limit = length(buffers) + 1
    _pyramid_fft_agrees(native, reference) || return fill(Inf, limit)
    serial = copy(native)
    valid = trues(limit)
    for count in 2:limit
        fill!(native, NaN)
        trial!(count)
        valid[count] = native == serial
    end
    times = fill(Inf, 3, limit)
    for round in axes(times, 1), i in 1:limit
        count = mod1(i + round - 1, limit)
        valid[count] || continue
        times[round, count] = trial!(count) * 1e-6
        valid[count] = native == serial
    end
    return [valid[i] ? median(view(times, :, i)) : Inf for i in 1:limit]
end

function _valid_pyramid_choice(optics, probe, buffers, points, reference, detection)
    fill!(pyramid_propagation_workspace(optics).intensity, NaN)
    native = _pyramid_native_rate!(optics, probe, launch_kernel!, execute_fft_plan!)
    _pyramid_fft_agrees(native, reference) || return false
    isempty(buffers) && isnothing(detection) && return true
    serial = copy(native)
    fill!(native, NaN)
    team = _pyramid_team(optics, probe, buffers, points, detection)
    _prepared_pyramid_rate!(team, optics, probe, launch_kernel!, execute_fft_plan!)
    return native == serial
end

# The masked axis still uses the whole tile. Each worker owns a plan and
# a view of its own disposable tile for the last inverse. No plan is made
# on a live field, even when preparing an existing diagnostic sensor.
function _pyramid_detection(optics, buffers, width, tile_width)
    width == tile_width && return nothing
    parent = pyramid_propagation_workspace(optics)
    blocks = map(1:(length(buffers) + 1)) do i
        ws = i == 1 ? parent : buffers[i - 1]
        tiles = _pyramid_point_storage(ws).column_fft.tiles
        tile = view(tiles.tile, :, 1:width)
        final = FFTW.plan_bfft(tile, (1,); flags=FFTW.MEASURE)
        (; tile, final, tiles.scale)
    end
    return FixedSizeVectorDefault{eltype(blocks)}(blocks)
end

# Zero denotes a whole-axis plan. All tiled grids consist of complete
# 32- or 64-column blocks, including those with a partial modulation batch.
function _pyramid_widths(tile_width)
    smaller = filter(w -> w < tile_width && iszero(tile_width % w), (32, 16))
    return (tile_width, smaller...)
end

# A single lucky median cannot justify a worse measured tail. Start with
# the original block and keep the wider width on equal medians.
function _pyramid_width_index(medians, tails)
    isfinite(medians[1]) || return 1
    best = 1
    for i in 2:length(medians)
        if tails[i] <= tails[1] && medians[i] < medians[best]
            best = i
        end
    end
    return best
end

function _tune_pyramid_width(optics, probe, buffers, points, reference, output, factor,
        tile_width)
    widths = _pyramid_widths(tile_width)
    blocks = map(w -> _pyramid_detection(optics, buffers, w, tile_width), widths)
    teams = map(b -> _pyramid_execution(optics, probe, buffers, points, 1, b), blocks)
    native = pyramid_propagation_workspace(optics).intensity
    function trial!(i)
        fill!(native, NaN)
        elapsed = _pyramid_trial!(output, optics, probe, teams[i], factor)
        return native == reference ? elapsed * 1e-6 : Inf
    end
    valid = [isfinite(trial!(i)) for i in eachindex(widths)]
    # With 21 samples the interpolated p95 is the second slowest sample.
    times = fill(Inf, 21, length(widths))
    for round in axes(times, 1), j in eachindex(widths)
        i = mod1(j + round - 1, length(widths))
        valid[i] || continue
        times[round, i] = trial!(i)
        valid[i] = isfinite(times[round, i])
    end
    medians = [valid[i] ? median(view(times, :, i)) : Inf for i in eachindex(widths)]
    tails = [valid[i] ? quantile(view(times, :, i), 0.95) : Inf for i in eachindex(widths)]
    index = _pyramid_width_index(medians, tails)
    @info "CPU Pyramid final inverse" widths median_ms=medians p95_ms=tails final_width=widths[index]
    return widths[index], blocks[index]
end

function _tune_pyramid_workers(make_buffer, front_end, input, points, bytes, path,
        limit, fft_limit, tile_width)
    pool = Threads.nthreads(:default)
    candidates = _pyramid_candidates(limit, fft_limit, pool)
    cached = _read_pyramid_choice(path, length(candidates))
    n = input.metadata.dimensions[1]
    if !isnothing(cached)
        index, width = cached
        threads, selected = candidates[index]
        available = threads == 1 ? tile_width : 0
        if !(width in _pyramid_widths(available))
            cached = nothing
        elseif index == 1 && width == tile_width
            @info "CPU Pyramid modulation" pupil=n points selected fft_threads=threads final_width=width extra_bytes=0 cache_hit=true
            return nothing
        end
    end
    probe = _pyramid_probe(input)
    native = _pyramid_native_rate!(front_end, probe, launch_kernel!, execute_fft_plan!)
    all(isfinite, native) && maximum(native) > 0 || return nothing
    reference = copy(native)
    initial = isnothing(cached) ? limit : selected
    buffers = map(make_buffer, 1:(initial - 1))
    if !isnothing(cached)
        optics, helpers = _pyramid_fft_group(front_end, buffers, threads)
        detection = _pyramid_detection(optics, helpers, width, available)
        if _valid_pyramid_choice(optics, probe, helpers, points, reference, detection)
            @info "CPU Pyramid modulation" pupil=n points selected fft_threads=threads final_width=width extra_bytes=(selected - 1) * bytes cache_hit=true
            return _pyramid_execution(optics, input, helpers, points, threads, detection)
        end
        append!(buffers, map(make_buffer, initial:(limit - 1)))
    end

    factor = pyramid_output_sampling_factor(front_end, n)
    output = similar(native, pyramid_output_dimensions(front_end, n))
    medians = Float64[]
    best = Inf
    winner = nothing
    for threads in unique(first.(candidates))
        count = min(limit, pool ÷ threads)
        optics, helpers = _pyramid_fft_group(front_end, buffers[1:(count - 1)], threads)
        times = _pyramid_group_times(optics, probe, helpers, points, reference, output, factor)
        append!(medians, times)
        selected = argmin(times)
        if times[selected] < best
            best = times[selected]
            winner = (optics, helpers[1:(selected - 1)])
        end
    end
    isfinite(best) || return nothing
    choice = argmin(medians)
    threads, selected = candidates[choice]
    optics, helpers = winner
    width, detection = if threads == 1 && tile_width > 0
        _tune_pyramid_width(optics, probe, helpers, points, reference, output, factor, tile_width)
    else
        (0, nothing)
    end
    _save_pyramid_choice(path, choice, width)
    @info "CPU Pyramid modulation" pupil=n points selected fft_threads=threads final_width=width extra_bytes=(selected - 1) * bytes candidates median_ms=medians cache_hit=false
    return _pyramid_execution(optics, input, helpers, points, threads, detection)
end
