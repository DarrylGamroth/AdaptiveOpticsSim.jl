# Two additional readers of the same immutable, post-command pupil. Each
# owns its own optics, detector and shutter. Only the primary WFS drives
# feedback. The host copy is shared until both readers retire.
function camera(opd, path)
    telescope = M.Telescope(; resolution=size(opd, 1), diameter=M.DIAMETER, T=Float32,
        backend=M.backend(opd))
    return M.prepare_science(M.PupilFunction(telescope, opd), Val(path))
end

function reader(opd, kind, duration)
    if kind === :wfs
        graph = M.prepare_pyramid(opd)
        rate = graph_output(graph, Val(:rate))
        scale = 0.1
    else
        graph = camera(opd, kind)
        rate = graph.rate
        scale = rad2deg(M.WAVELENGTH / M.DIAMETER) * 3600
    end
    shutter = M.prepare_exposure(rate, ModelDuration(duration), scale)
    return (; graph, rate, shutter)
end

propagate!(science::NamedTuple) = M.propagate_science!(science)
propagate!(graph) = step_graph!(graph)

function update_reader!(r, now, changed)
    exposure = r.shutter
    closes = now > 0 && iszero(now % exposure.duration_ns)
    if closes
        M.finish!(exposure, r.rate, now)
    elseif changed && now > 0
        M.accumulate!(exposure, r.rate, now)
    end
    if (iszero(now) || closes) && now < 10_000_000
        M.start!(exposure, now)
    end
    changed && propagate!(r.graph)
    return nothing
end

function reader_specs(topology)
    topology === :cameras && return ((:native, 2_500_000), (:proper, 5_000_000))
    topology === :sensors && return ((:wfs, 1_000_000), (:wfs, 2_000_000))
    throw(ArgumentError("unknown reader topology"))
end

function bind_readers(sim, topology, targets)
    opd = graph_output(sim.owner.plant.composition, Val(:opd))
    staging = :host in targets ? zeros(Float32, size(opd)) : nothing
    readers = map(reader_specs(topology), targets) do (kind, duration), target
        reader(target === :host ? staging : opd, kind, duration)
    end
    return (; sim, opd, staging, readers)
end

function next_boundary!(owner)
    graph = owner.sim.owner.plant.composition
    previous = graph_step_sequence(graph)
    stamp = step_event!(owner.sim)
    changed = graph_step_sequence(graph) != previous
    changed && M.host_frame!(owner.staging, owner.opd)
    now = M.model_nanoseconds(stamp)
    update_reader!(owner.readers[1], now, changed)
    update_reader!(owner.readers[2], now, changed)
    return now, changed
end

function run_readers!(owner)
    count = 0
    while !isnothing(next_event_time(owner.sim))
        _, changed = next_boundary!(owner)
        count += changed
    end
    fence!()
    return count
end

# Isolated costs include the actual exposure graph and integration over
# the forecast boundaries on one frozen pupil. No feedback replay here.
function reader_probe!(r, times)
    for (now, changed) in times
        update_reader!(r, now, changed)
    end
    fence!()
end

function sample_probe!(action!::F, folder, tag, name, target, n) where {F}
    action!()
    samples = map(1:n) do trial
        elapsed = @elapsed action!()
        ns = round(Int, elapsed * 1e9)
        record!(joinpath(folder, "probes.csv"), (; tag..., name, target, trial, ns))
        ns
    end
    return quantiles(samples)
end

function probe_region(folder, tag, opd, staging, spec, name, n)
    kind, duration = spec
    changes = union(0:PERIOD:9_999_999, 700_000:500_000:9_700_000)
    times = [(t, t in changes) for t in sort!(union(changes, 0:duration:10_000_000))]
    @assert count(last, times) == REFRESHES
    options = map((:device, :host)) do target
        input = target === :host ? staging : opd
        reader_probe!(reader(input, kind, duration), times)
        start = begin_pool!()
        prepared = reader(input, kind, duration)
        stats = sample_probe!(folder, tag, name, target, n) do
            reader_probe!(prepared, times)
        end
        # A reset pool high-water mark can stay zero on a host-only probe.
        high = peak_used()
        current = pool_used()
        peak = max(start, high, current)
        host_peak = Sys.maxrss()
        record!(joinpath(folder, "probe_storage.csv"),
            (; tag..., name, target, start, high, current, peak, host_peak))
        @assert peak <= POOL_LIMIT && host_peak <= HOST_LIMIT
        P.Option(; name=target, target, stats.median_ns, stats.p95_ns,
            device_bytes=Int(peak - start), host_bytes=READER_RESERVE)
    end
    return P.Region(; id=name, options, reads=(:feedback,), writes=(name,))
end

function reader_regions(folder, tag, calibration, timing, n)
    begin_pool!()
    control = control_samples(folder, tag, timing, calibration)
    opd = graph_output(control.sim.owner.plant.composition, Val(:opd))
    staging = zeros(Float32, size(opd))
    costs = sample_probe!(folder, tag, :opd, :host, n) do
        for _ in 1:REFRESHES
            M.host_frame!(staging, opd)
        end
    end
    product = P.Product(; bytes=sizeof(staging), count=REFRESHES,
        median_ns=costs.median_ns / REFRESHES, p95_ns=costs.p95_ns / REFRESHES)
    stats = quantiles(control.samples)
    base = P.Option(; name=:device, target=:device, stats.median_ns, stats.p95_ns,
        device_bytes=control.peak, host_bytes=FEEDBACK_RESERVE)
    driver = P.Region(; id=:feedback, pinned=:device, product, options=(base,),
        writes=(:atmosphere, :mirror, :controller, :wfs, :science))
    a, b = reader_specs(tag.topology)
    return (driver, probe_region(folder, tag, opd, staging, a, :fast, n),
        probe_region(folder, tag, opd, staging, b, :slow, n))
end

function reader_snapshot(owner)
    images = map(owner.readers) do r
        @assert graph_step_sequence(r.shutter.detector) == div(10_000_000, r.shutter.duration_ns)
        Array(graph_output(r.shutter.detector, Val(:frame)))
    end
    return (; base=snapshot(owner.sim), images)
end

function compare_readers!(a, b)
    errors = 0.0
    closes = 0
    while !isnothing(next_event_time(a.sim))
        now, changed = next_boundary!(a)
        @assert (now, changed) == next_boundary!(b)
        @assert statistics(a.sim) == statistics(b.sim)
        left, right = a.sim.owner, b.sim.owner
        @assert isequal(left.readout_frame, right.readout_frame)
        @assert all(k -> isequal(getfield(left.state, k), getfield(right.state, k)),
            (:applied, :applied_ns, :demand, :effective_ns, :pending))
        for (r, s) in zip(a.readers, b.readers)
            if now > 0 && iszero(now % r.shutter.duration_ns)
                truth = Array(graph_output(r.shutter.detector, Val(:frame)))
                image = Array(graph_output(s.shutter.detector, Val(:frame)))
                relative = norm(image - truth) / norm(truth)
                @assert relative <= 8e-4
                errors = max(errors, relative)
                closes += 1
            end
        end
    end
    @assert isnothing(next_event_time(b.sim))
    fence!()
    return (; closes, relative=errors)
end

function prepare_readers(sim, topology, targets)
    reset_simulation!(sim)
    owner = bind_readers(sim, topology, targets)
    fence!()
    return owner
end

function reader_audit(folder, tag, timing, calibration, modes, targets, n)
    begin_pool!()
    sims = map(_ -> gate_owner(:device, timing, tag.grid, :native, 29, calibration), modes)
    expected = map(sims, targets) do sim, placement
        owner = bind_readers(sim, tag.topology, placement)
        @assert run_readers!(owner) == REFRESHES
        reader_snapshot(owner)
    end
    @assert all(r -> isequal(r.base, first(expected).base), expected)
    for i in 2:length(modes)
        a = prepare_readers(first(sims), tag.topology, first(targets))
        b = prepare_readers(sims[i], tag.topology, targets[i])
        checks = compare_readers!(a, b)
        record!(joinpath(folder, "reader_events.csv"), (; tag..., mode=modes[i], checks...))
    end
    @assert peak_used() <= POOL_LIMIT && Sys.maxrss() <= HOST_LIMIT
    samples = zeros(Int, n, length(modes))
    for trial in 0:n
        # Reset rebuilds complete devices and host graphs. Retire discarded
        # owners between batches on the integrated GPU, outside all timers.
        first(ARGS) == "amdgpu" && iszero(trial % 4) && begin_pool!()
        for i in (isodd(trial) ? eachindex(modes) : reverse(eachindex(modes)))
            reset_peak!()
            setup = @timed prepare_readers(sims[i], tag.topology, targets[i])
            run = @timed run_readers!(setup.value)
            @assert run.value == REFRESHES
            @assert isequal(reader_snapshot(setup.value), expected[i])
            peak = peak_used()
            host_peak = Sys.maxrss()
            @assert peak <= POOL_LIMIT && host_peak <= HOST_LIMIT
            ns = round(Int, run.time * 1e9)
            trial > 0 && (samples[trial, i] = ns)
            record!(joinpath(folder, "readers.csv"), (; tag..., mode=modes[i], trial,
                reset_ns=round(Int, setup.time * 1e9), ns, run.bytes, run.gctime, peak,
                host_peak, refreshes=run.value, copies=:host in targets[i] ? run.value : 0))
        end
    end
    return Dict(mode => quantiles(view(samples, :, j)) for (j, mode) in enumerate(modes))
end

function qualify_readers(folder, topology, grid, n)
    tag = (; topology, grid, path=:native, period=PERIOD)
    timing = gate_timing(grid, tag.period)
    calibration = M.calibrate(timing, grid)
    modes = (:device, :host_fast, :host_slow, :host_both)
    targets = ((:device, :device), (:host, :device), (:device, :host), (:host, :host))
    setup = @timed begin
        regions = reader_regions(folder, tag, calibration, timing, n)
        forecast_cases(folder, tag, regions, modes)
    end
    forecasts = setup.value
    for (mode, placement) in zip(modes, targets)
        @assert Base.tail(first(forecasts).predicted[mode].choices) == placement
    end
    audit_cases(folder, tag, forecasts, modes, setup.time) do destination, choices
        bindings = map(m -> targets[findfirst(==(m), modes)], choices)
        reader_audit(destination, tag, timing, calibration, choices, bindings, n)
    end
end
