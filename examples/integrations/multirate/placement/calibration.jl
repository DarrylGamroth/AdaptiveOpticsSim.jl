include("shape_costs.jl")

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

function measure_calibration!(folder, tag, sim, mode, trial, stop, count)
    reset_peak!()
    setup = @timed begin
        iszero(trial) || reset_simulation!(sim)
        fence!()
    end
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
        reset_ns=round(Int, setup.time * 1e9), peak, host_peak))
    return (; ns, peak)
end

# Control timing includes every shutter and command of the forecast schedule.
# None of its scientific state is passed into held-out qualification.
function control_samples(folder, tag, timing, calibration)
    sim = gate_owner(:device, timing, tag.grid, tag.path, 17, calibration)
    count = refresh_count(tag.period)
    warm = measure_calibration!(folder, tag, sim, :device, 0, STOP, count)
    expected = snapshot(sim)
    peak = warm.peak
    samples = Vector{Int}(undef, CONTROL_TRIALS)
    for trial in eachindex(samples)
        result = measure_calibration!(folder, tag, sim, :device, trial, STOP, count)
        @assert isequal(snapshot(sim), expected)
        peak = max(peak, result.peak)
        samples[trial] = result.ns
    end
    return (; sim, samples, peak)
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
    return (; samples, peaks, count)
end

function optical_regions(folder, tag, timing, calibration, modes)
    count = refresh_count(tag.period)
    bytes = tag.grid^2 * sizeof(Float32)
    first(modes) === :device || throw(ArgumentError("missing device control"))
    # Measure the full control after the prefix blocks, without an
    # intervening pool purge that could interrupt steady execution.
    begin_pool!()
    probes = prefix_samples(folder, tag, modes, timing, calibration)
    control = control_samples(folder, tag, timing, calibration)
    options = map(modes, Tuple(eachindex(modes))) do mode, i
        estimate = shape_estimate(control.samples, view(probes.samples, :, 1),
            view(probes.samples, :, i), probes.count, count)
        host = mode in (:host_science, :host_overlap)
        P.Option(; name=mode, target=:device, estimate.median_ns, estimate.p95_ns,
            device_bytes=max(control.peak, probes.peaks[i]), host_bytes=FEEDBACK_RESERVE,
            internal_bytes=host ? bytes : 0, transfers=host ? count : 0)
    end
    return (P.Region(; id=:feedback, pinned=:device,
        writes=(:atmosphere, :mirror, :controller, :wfs, :science), options),)
end
