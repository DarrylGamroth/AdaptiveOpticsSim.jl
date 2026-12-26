include("shape_costs.jl")
include("profiles.jl")

const PREFIX_END = ModelTimestamp(1_999_999)
const PREFIX_TRIALS = 9
const CONTROL_TRIALS = 20

function gate_timing(grid, period)
    return Timing(; source=PeriodicSchedule(; period_ns=period),
        science=PeriodicSchedule(; period_ns=grid == 64 ? 5_000_000 : 10_000_000))
end

function calibration_run!(sim, stop)
    run_until!(sim, stop)
    fence!()
    return nothing
end

function measure_calibration!(folder, tag, sim, mode, trial, stop, count;
        phase=:prefix, reset=!iszero(trial))
    reset_peak!()
    setup = @timed begin
        reset && reset_simulation!(sim)
        fence!()
    end
    start = time()
    run = @timed calibration_run!(sim, stop)
    plant = sim.owner.plant
    @assert graph_step_sequence(plant.pyramid) == graph_step_sequence(plant.science.graph) == count
    @assert !graph_step_pending(plant.pyramid) && !graph_step_pending(plant.science.graph)
    peak = Int(max(peak_used(), pool_used()))
    host_peak = Sys.maxrss()
    @assert peak <= POOL_LIMIT && host_peak <= HOST_LIMIT
    ns = round(Int, run.time * 1e9)
    record!(joinpath(folder, "calibration.csv"), (; tag..., seed=17, mode, trial,
        stop_ns=M.model_nanoseconds(stop), count, ns, run.bytes, run.gctime,
        reset_ns=round(Int, setup.time * 1e9), peak, host_peak, phase, start,
        compile_s=run.compile_time, reset_compile_s=setup.compile_time))
    return (; ns, peak)
end

# Control timing includes every shutter and command of the forecast schedule.
# None of its scientific state is passed into held-out qualification.
function control_samples(folder, tag, sim; reset=false)
    count = refresh_count(tag.period)
    warm = measure_calibration!(folder, tag, sim, :device, 0, STOP, count;
        phase=:initial, reset)
    expected = snapshot(sim)
    peak = warm.peak
    blocks = Int[]
    for trial in 1:WARM_LIMIT
        result = measure_calibration!(folder, tag, sim, :device, trial, STOP, count;
            phase=:warm)
        @assert isequal(snapshot(sim), expected)
        peak = max(peak, result.peak)
        push!(blocks, result.ns)
        steady_control(blocks) && break
    end
    # On failure, retain the same measurement window for diagnosis.
    # The caller must keep the explicit control and reject publication.
    stable = steady_control(blocks)
    samples = Vector{Int}(undef, CONTROL_TRIALS)
    for trial in eachindex(samples)
        result = measure_calibration!(folder, tag, sim, :device, trial, STOP, count;
            phase=:control)
        @assert isequal(snapshot(sim), expected)
        peak = max(peak, result.peak)
        samples[trial] = result.ns
    end
    return (; sim, stats=quantiles(samples), peak, stable, warm=length(blocks))
end

function prefix_snapshot(sim)
    s = sim.owner.state
    return (; state=(simulation_time(sim), statistics(sim), s.applied, s.applied_ns,
        s.demand, s.effective_ns, copy(sim.owner.readout_frame)),
        rate=Array(sim.owner.plant.science.rate))
end

function prefix_samples(folder, tag, modes, timing, calibration)
    owners = map(mode -> gate_owner(mode, timing, tag.grid, tag.path, 17, calibration), modes)
    count = refresh_count(tag.period, M.model_nanoseconds(PREFIX_END) + 1)
    warm = map(owners, modes) do sim, mode
        measure_calibration!(folder, tag, sim, mode, 0, PREFIX_END, count)
    end
    expected = map(prefix_snapshot, owners)
    reference = first(expected)
    for product in expected
        @assert isequal(product.state, reference.state)
        @assert norm(product.rate - reference.rate) <= 8e-4 * norm(reference.rate)
    end
    samples = zeros(Int, PREFIX_TRIALS, length(modes))
    peaks = [r.peak for r in warm]
    for trial in 1:PREFIX_TRIALS
        order = eachindex(modes)
        for i in (isodd(trial) ? order : reverse(order))
            result = measure_calibration!(folder, tag, owners[i], modes[i], trial,
                PREFIX_END, count)
            @assert isequal(prefix_snapshot(owners[i]), expected[i])
            samples[trial, i] = result.ns
            peaks[i] = max(peaks[i], result.peak)
        end
    end
    costs = map(eachindex(modes)) do i
        delta = (view(samples, :, i) .- view(samples, :, 1)) ./ count
        probe_cost(delta, peaks[i])
    end
    return first(owners), costs
end

function optical_regions(folder, tag, timing, calibration, modes, cached)
    count = refresh_count(tag.period)
    bytes = tag.grid^2 * sizeof(Float32)
    first(modes) === :device || throw(ArgumentError("missing device control"))
    begin_pool!()
    sim, costs = if isnothing(cached)
        prefix_samples(folder, tag, modes, timing, calibration)
    else
        gate_owner(:device, timing, tag.grid, tag.path, 17, calibration), cached
    end
    # Reset the prefix control in place. The physical reset contract
    # retires the old graphs and rebuilds the plant from the original seed.
    control = control_samples(folder, tag, sim; reset=isnothing(cached))
    usable = usable_deltas(control.stats, costs, count)
    options = map(modes, Tuple(costs)) do mode, cost
        # An incompatible calibration may yield negative estimates. Keep
        # only control timings for diagnostics and fail qualification.
        estimate = shape_estimate(control.stats, usable ? cost.median_ns : 0.0, count)
        host = mode in (:host_science, :host_overlap)
        P.Option(; name=mode, target=:device, estimate.median_ns, estimate.p95_ns,
            device_bytes=max(control.peak, cost.peak), host_bytes=FEEDBACK_RESERVE,
            internal_bytes=host ? bytes : 0, transfers=host ? count : 0)
    end
    regions = (P.Region(; id=:feedback, pinned=:device,
        writes=(:atmosphere, :mirror, :controller, :wfs, :science), options),)
    return (; regions, costs, control.stable, control.warm, usable)
end
