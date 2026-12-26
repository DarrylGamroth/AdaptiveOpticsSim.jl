# Disposable cost probes, then paired held-out simulations and a separate
# instrumented replay. No decisions are made on an executing trajectory.
using AdaptiveOpticsSim.AlgorithmGraphs
include("device_metrics.jl")
if get(ENV, "AOS_PLACEMENT_WORKLOAD", "0") == "1"
    using PlacementWorkload: Multirate
else
    include("Multirate.jl")
end
using .Multirate
const M = Multirate
const STOP = ModelTimestamp(10_000_000)
const MODES = (:device, :device_overlap, :event, :host_science, :host_overlap)
const GRID = 128

function prepare_case(mode, seed; trace_frames=0)
    placement = M.RatePlacement(; host_science=mode in (:host_science, :host_overlap),
        overlap=mode in (:device_overlap, :host_overlap, :event), field_event=mode === :event,
        max_cut_bytes=GRID^2 * sizeof(Float32))
    return prepare_simulation(; seed, placement, resolution=GRID, target=TARGET, trace_frames)
end

function trajectory!(sim)
    run_until!(sim, STOP)
    fence!()
    return nothing
end

function probe!(p)
    t = time_ns()
    ticket = step_graph_async!(p.pyramid)
    submitted = time_ns()
    wait_graph_step!(ticket)
    joined = time_ns()
    if p.placement.host_science
        M.host_frame!(M.opd_map(p.science.pupil), graph_output(p.composition, Val(:opd)))
    end
    copied = time_ns()
    M.propagate_science!(p.science)
    done = time_ns()
    return (; submit=submitted - t, wait=joined - submitted,
        copy=p.placement.host_science ? copied - joined : UInt64(0),
        science=done - copied, total=done - t)
end

# Repeat on the same frozen pupil while the Pyramid ticket is outstanding.
# Measure the actual staging path, including any backend ownership wait.
# Finish the graph before reusing the field, even if a check fails.
function probe_pending!(p)
    start = time_ns()
    ticket = step_graph_async!(p.pyramid)
    submitted = time_ns()
    local staged, formed, fenced, completed
    try
        science = p.science
        if p.placement.host_science
            M.host_frame!(M.opd_map(science.pupil), graph_output(p.composition, Val(:opd)))
        end
        staged = time_ns()
        M.fill_electric_field!(science.field, science.pupil, science.formation)
        formed = time_ns()
        M.synchronize_product!(M.field_values(science.field))
        fenced = time_ns()
        step_graph!(science.graph)
        completed = time_ns()
    finally
        wait_graph_step!(ticket)
    end
    done = time_ns()
    return (; submit_ns=submitted - start, stage_ns=staged - submitted,
        formation_ns=formed - staged, fence_ns=fenced - formed,
        science_ns=completed - fenced, wait_ns=done - completed, total_ns=done - start)
end

function event_pair!(p)
    start = time_ns()
    prefix = M.field_prefix!(p.field_submit, STOP)
    M.with_pending_step!(p.pyramid, prefix) do
        M.advance_science!(p)
    end
    return time_ns() - start
end

# Swap the whole measured pair rather than assuming that an isolated
# transfer or field launch costs the same with another reader in flight.
function predict_pair!(folder, mode, serial_ns, n, isolated_ns, pair_ns)
    predicted_ns = serial_ns + n * (pair_ns - isolated_ns)
    @assert isfinite(predicted_ns) && predicted_ns > 0
    record!(joinpath(folder, "pairs.csv"), (; mode, n, serial_ns, isolated_ns,
        pair_ns, predicted_ns))
end

function predict!(folder, mode)
    start_bytes = begin_pool!()
    setup = @timed prepare_case(mode, 17)
    sim = setup.value
    first_use = @timed trajectory!(sim)
    profile = M.resource_profile(sim)
    n = profile.profiles.pyramid.activations
    @assert n == profile.profiles.science.activations > 0
    serial = map(1:7) do _
        reset_simulation!(sim)
        fence!()
        @elapsed trajectory!(sim)
    end
    p = sim.owner.plant
    probe!(p)
    samples = [probe!(p) for _ in 1:31]
    median(f) = quantiles(map(f, samples)).median_ns
    submit_ns = median(s -> s.submit)
    wait_ns = median(s -> s.wait)
    copy_ns = median(s -> s.copy)
    science_ns = median(s -> s.science)
    serial_ns = quantiles(serial .* 1e9).median_ns
    # The submission is always paid. Only the wait can be hidden and this
    # optimistic estimate assumes no contention and negligible extra join cost.
    overlap_ns = serial_ns - n * min(wait_ns, copy_ns + science_ns)
    probe_pending!(p)
    pending = [probe_pending!(p) for _ in 1:31]
    for (trial, sample) in enumerate(pending)
        record!(joinpath(folder, "pending.csv"), (; mode, trial, sample...))
    end
    paired_mode = mode === :device ? :device_overlap : :host_overlap
    isolated_ns = median(s -> s.total)
    pair_ns = quantiles([s.total_ns for s in pending]).median_ns
    predict_pair!(folder, paired_mode, serial_ns, n, isolated_ns, pair_ns)
    peak = peak_used()
    @assert 0 < overlap_ns <= serial_ns && peak <= 8 * 1024^3
    row = (; mode, n, profile.pupil_bytes, profile.host_bytes, start_bytes, peak,
        setup_s=setup.time, first_s=first_use.time, submit_ns, wait_ns, copy_ns,
        science_ns, serial_ns, overlap_ns)
    record!(joinpath(folder, "predictions.csv"), row)
    println(row)
    return (; n, serial_ns, isolated_ns)
end

function predict_event!(folder, control)
    begin_pool!()
    sim = prepare_case(:event, 17)
    trajectory!(sim)
    p = sim.owner.plant
    @assert graph_step_sequence(p.pyramid) == control.n
    event_pair!(p)
    samples = [event_pair!(p) for _ in 1:31]
    @assert peak_used() <= 8 * 1024^3
    predict_pair!(folder, :event, control.serial_ns, control.n, control.isolated_ns,
        quantiles(samples).median_ns)
end

function snapshot(sim)
    s = sim.owner.state
    return (; state=(simulation_time(sim), statistics(sim), s.applied, s.applied_ns,
        s.demand, s.effective_ns, copy(sim.owner.readout_frame)), image=Array(science_frame(sim)))
end

function replay!(folder, mode, trial, reference)
    start_bytes = begin_pool!()
    setup = @timed prepare_case(mode, 29)
    sim = setup.value
    fence!()
    prepared = pool_used()
    timed = @timed trajectory!(sim)
    peak = peak_used()
    @assert peak <= 8 * 1024^3
    product = snapshot(sim)
    expected = something(reference, product)
    @assert product.state == expected.state
    err = norm(product.image - expected.image) / norm(expected.image)
    @assert err <= 8e-4
    mode === :event && @assert product.image == expected.image
    row = (; mode, trial, start_bytes, prepared, peak, setup_s=setup.time,
        setup_bytes=setup.bytes, run_s=timed.time, run_bytes=timed.bytes,
        gc_ms=timed.gctime * 1e3, relative_error=err)
    record!(joinpath(folder, "replays.csv"), row)
    return product
end

# Inspect both pairs on the same device clock before either graph reuses
# its markers. These intervals can include queue stalls and idle gaps,
# including the producer's field formation and the consumer's event wait.
function intersection_ns(origin, a, b)
    start_a, stop_a = a.trace.events.markers
    start_b, stop_b = b.trace.events.markers
    lo = max(seconds(origin, start_a), seconds(origin, start_b))
    hi = min(seconds(origin, stop_a), seconds(origin, stop_b))
    return max(0, round(Int, (hi - lo) * 1e9))
end

function audit!(folder, mode)
    sim = prepare_case(mode, 29; trace_frames=64)
    control = prepare_case(:device, 29)
    p = sim.owner.plant
    stream = p.pyramid.context.stream
    origin = marker(stream)
    mark!(origin, stream)
    await_marker!(origin)
    intersections = Int[]
    while !isnothing(next_event_time(control))
        previous = graph_step_sequence(p.pyramid)
        frames = statistics(control).science_frames
        @assert step_event!(sim) == step_event!(control)
        @assert !graph_step_pending(p.pyramid) && !graph_step_pending(p.science.graph)
        if statistics(control).science_frames != frames
            @assert isapprox(Array(science_frame(sim)), Array(science_frame(control)); rtol=8e-4)
        end
        @assert statistics(sim) == statistics(control)
        @assert sim.owner.readout_frame == control.owner.readout_frame
        @assert sim.owner.state.applied == control.owner.state.applied
        @assert sim.owner.state.applied_ns == control.owner.state.applied_ns
        if graph_step_sequence(p.pyramid) != previous
            @assert graph_step_sequence(p.pyramid) == previous + 1
            if !p.placement.host_science
                push!(intersections, intersection_ns(origin, p.pyramid, p.science.graph))
            end
            actual = Array(p.science.rate)
            expected = Array(control.owner.plant.science.rate)
            @assert isapprox(actual, expected; rtol=8e-4)
            mode === :event && @assert actual == expected
        end
    end
    @assert isnothing(next_event_time(sim))
    profiles = M.resource_profile(sim).profiles
    a, b = profiles.pyramid.trace, profiles.science.trace
    @assert a.dropped == b.dropped == 0 && length(a.frames) == length(b.frames) > 0
    for (i, (x, y)) in enumerate(zip(a.frames, b.frames))
        @assert !x.failed && !y.failed
        if p.placement.overlap
            @assert x.submitted <= y.start <= y.terminal <= x.wait
        else
            @assert x.terminal <= y.start
        end
        intersection = isempty(intersections) ? missing : intersections[i]
        record!(joinpath(folder, "intervals.csv"), (; mode, i,
            pending_ns=x.wait - x.submitted, wait_ns=x.synchronized - x.wait,
            pyramid_ns=x.device_ns, science_host_ns=y.terminal - y.start,
            science_ns=something(y.device_ns, missing), intersection_ns=intersection))
    end
end

function main(args)
    folder = joinpath(args[2], first(args), "placement")
    ispath(folder) && error("supply an unused results directory")
    mkpath(folder)
    costs = predict!(folder, :device)
    predict!(folder, :host_science)
    predict_event!(folder, costs)
    control = replay!(folder, :device, 0, nothing)
    for mode in Base.tail(MODES)
        replay!(folder, mode, 0, control)
    end
    for trial in 1:20
        for mode in (isodd(trial) ? MODES : reverse(MODES))
            replay!(folder, mode, trial, control)
        end
    end
    for mode in MODES
        audit!(folder, mode)
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && main(ARGS)
