# Disposable, unpaced two-rate placement study on CUDA or AMDGPU.
include("placement.jl")
include("placement_costs.jl")
const POOL_LIMIT = 8 * 1024^3
const HOST_LIMIT = 8 * 1024^3

function gate_owner(mode, timing, grid, path, seed, calibration)
    placement = M.RatePlacement(; host_science=mode in (:host_science, :host_overlap),
        overlap=mode in (:device_overlap, :host_overlap, :event), field_event=mode === :event,
        max_cut_bytes=grid^2 * sizeof(Float32))
    M.validate(timing, STOP, M.Limits())
    owner = M.prepare_loop(timing, seed, path, 0, TARGET, grid; placement, calibration)
    return M.Simulations.prepare_simulation(owner, M.operations(timing);
        horizon=STOP, limits=M.schedule_limits(M.Limits()))
end

# Check all published command transitions and readouts separately from
# uninstrumented latency. Never infer equality of histories from a final frame.
function compare_events!(a, b)
    reset_simulation!(a)
    reset_simulation!(b)
    peak_error = 0.0
    while !isnothing(next_event_time(a))
        frames = statistics(a).science_frames
        @assert step_event!(a) == step_event!(b)
        if statistics(a).science_frames != frames
            truth, actual = Array(science_frame(a)), Array(science_frame(b))
            relative = norm(actual - truth) / norm(truth)
            @assert relative <= 8e-4
            peak_error = max(peak_error, relative)
        end
        @assert statistics(a) == statistics(b)
        left, right = a.owner.state, b.owner.state
        @assert isequal((left.applied, left.applied_ns, left.demand, left.effective_ns),
            (right.applied, right.applied_ns, right.demand, right.effective_ns))
        @assert isequal(a.owner.readout_frame, b.owner.readout_frame)
    end
    @assert isnothing(next_event_time(b))
    fence!()
    return peak_error
end

function gate_samples(folder, grid, path, modes, period, calibration, held, n)
    science_period = grid == 64 ? 5_000_000 : 10_000_000
    timing = Timing(; source=PeriodicSchedule(; period_ns=period),
        science=PeriodicSchedule(; period_ns=science_period))
    seed = held ? 29 : 17
    count = refresh_count(period)
    tag = (; grid, path, period, science_period, seed)
    # All owners are alive together during paired resets. The entire pool
    # has to fit. Also record the incremental peak during each preparation.
    begin_pool!()
    owners = map(Tuple(modes)) do mode
        fence!()
        before = pool_used()
        reset_peak!()
        setup = @timed gate_owner(mode, timing, grid, path, seed, calibration)
        trajectory!(setup.value)
        @assert peak_used() <= POOL_LIMIT
        profile = M.resource_profile(setup.value)
        @assert profile.profiles.pyramid.activations == count
        @assert profile.profiles.camera.activations == div(10_000_000, science_period)
        @assert Sys.maxrss() <= HOST_LIMIT
        @assert profile.pupil_bytes == (mode in (:host_science, :host_overlap) ?
            count * grid^2 * sizeof(Float32) : 0)
        record!(joinpath(folder, "storage.csv"), (; tag..., mode, count, profile.pupil_bytes,
            profile.host_bytes, host_peak=Sys.maxrss(), setup_s=setup.time, setup_bytes=setup.bytes, before,
            peak=peak_used()))
        return setup.value
    end
    expected = map(snapshot, owners)
    control = first(expected)
    for (j, product) in enumerate(expected)
        @assert isequal(product.state, control.state)
        if modes[j] in (:host_science, :host_overlap)
            @assert norm(product.image - control.image) <= 8e-4 * norm(control.image)
        else
            @assert isequal(product.image, control.image)
        end
    end
    samples = zeros(Int, n, length(modes))
    peaks = zeros(Int, length(modes))
    for trial in 0:n
        indices = eachindex(modes)
        for j in (isodd(trial) ? indices : reverse(indices))
            sim = owners[j]
            reset_peak!()
            reset = @elapsed begin
                reset_simulation!(sim)
                fence!()
            end
            run = @timed trajectory!(sim)
            peak = peak_used()
            @assert peak <= POOL_LIMIT
            actual = snapshot(sim)
            @assert isequal(actual, expected[j])
            relative = norm(actual.image - control.image) / norm(control.image)
            @assert isfinite(relative) && relative <= 8e-4
            ns = round(Int, run.time * 1e9)
            peaks[j] = max(peaks[j], peak)
            trial > 0 && (samples[trial, j] = ns)
            record!(joinpath(folder, "samples.csv"), (; tag..., mode=modes[j], trial,
                reset_ns=round(Int, reset * 1e9), ns, run.bytes, run.gctime, peak, relative))
        end
    end
    if held
        for j in 2:length(modes)
            relative = compare_events!(first(owners), owners[j])
            @assert Sys.maxrss() <= HOST_LIMIT && peak_used() <= POOL_LIMIT
            record!(joinpath(folder, "events.csv"), (; tag..., mode=modes[j],
                statistics(owners[j]).science_frames, relative, host_peak=Sys.maxrss()))
        end
    end
    return Dict(mode => (; count, quantiles(view(samples, :, j))..., peak=peaks[j])
        for (j, mode) in enumerate(modes))
end

function qualify_grid(folder, grid, path, n)
    modes = placement_modes(path, grid, grid^2 * sizeof(Float32))
    calibration = M.calibrate(Timing(), grid)
    train(period) = gate_samples(folder, grid, path, modes, period, calibration, false, n)
    lo = train(250_000)
    hi = train(125_000)
    # The physical source cadence and seed are held out. No measurements
    # from this configuration enter the forecasts or candidate set.
    period = 166_667
    predicted = Dict(m => predict_placement(lo[m], hi[m], refresh_count(period)) for m in modes)
    # An undersized cut and an exact-fit cut share the same measurements
    # for their common modes. Freeze both rankings before observing either.
    budgets = (grid^2 * sizeof(Float32) - 1, grid^2 * sizeof(Float32))
    forecasts = map(budgets) do budget
        allowed = placement_modes(path, grid, budget)
        selected = placement_winner(allowed, predicted, POOL_LIMIT)
        for mode in allowed
            record!(joinpath(folder, "predictions.csv"), (; grid, path, period,
                budget, mode, selected, predicted[mode]...))
        end
        return (; allowed, budget, selected)
    end
    observed = gate_samples(folder, grid, path, modes, period, calibration, true, n)
    for (; allowed, budget, selected) in forecasts
        gate = held_out_gate(allowed, predicted, observed, selected)
        for mode in allowed
            est, actual = predicted[mode], observed[mode]
            median_error = abs(est.median_ns / actual.median_ns - 1)
            tail_error = abs(est.p95_ns / actual.p95_ns - 1)
            passed = gate.accepted && median_error <= 0.10 && tail_error <= 0.15
            record!(joinpath(folder, "checks.csv"), (; grid, path, budget, mode, selected,
                gate..., median_error, tail_error, passed, actual...))
        end
        println((; grid, path, budget, selected, gate...))
    end
    flush(stdout)
end

function placement_gate(args)
    _, folder, trials = args
    n = parse(Int, trials)
    n >= 20 || throw(ArgumentError("need 20 samples for nearest-rank p95"))
    ispath(folder) && error("use an empty destination")
    mkpath(folder)
    for grid in (64, 128), path in (:native, :proper)
        qualify_grid(folder, grid, path, n)
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && placement_gate(ARGS)
