# Shared numerical and lifecycle checks. The device entry point supplies
# TARGET, disables scalar indexing and sets deterministic thread counts.
graphs(p) = M.plant_graphs(p)
opd(p) = graph_output(p.composition, Val(:opd))
frame(detector) = graph_output(detector, Val(:frame))

include("screen_tests.jl")

function check_storage(p, path)
    @test all(g -> compute_device(g) == TARGET, graphs(p))
    if path === :native
        @test graph_execution_policy(p.science.graph) isa CapturedGraphExecution
        @test captured_graph_node_count(p.science.graph) == 1
    end
    @test p.staging isa Matrix{Float32}
    for array in (opd(p), p.wfs_rate, p.science.rate, p.wfs.weighted, p.camera.weighted,
            frame(p.wfs.detector), frame(p.camera.detector), graph_input(p.mirror, Val(:command)))
        @test compute_device(array) == TARGET
    end
end

# Retain copied products so the next exposure cannot change earlier evidence.
function publication(sim)
    s = sim.owner.state
    counts = statistics(sim)
    if !isnothing(s.readout)
        @test s.readout.acquisition_identity == M.identity_for(Int(counts.wfs_frames))
        @test s.readout.sequence == counts.wfs_frames
        @test s.readout.timestamp_nanoseconds == 500_000 * Int(counts.wfs_frames)
    end
    image = science_frame(sim)
    return (; time=model_nanoseconds(something(simulation_time(sim), ModelTimestamp(0))),
        counts, s.opened, s.received, s.retired, s.demand, s.applied, s.available_ns,
        s.effective_ns, s.applied_ns, readout=copy(sim.owner.readout_frame),
        science=isnothing(image) ? zeros(Float32, 0, 0) : Array(image))
end

function check_replay!(sim, trace)
    for expected in trace
        step_event!(sim)
        @test publication(sim) == expected
    end
    @test isnothing(next_event_time(sim))
end

# Compare at publication, before another action can overwrite a missed write.
function compare_trajectory(t, path; missing_sequence=0)
    host = prepare_simulation(t; path, missing_sequence)
    device = prepare_simulation(t; path, missing_sequence, target=TARGET)
    p = device.owner.plant
    check_storage(p, path)
    trace = typeof(publication(device))[]
    worst_tilt = worst_opd = worst_frame = 0.0
    while !isnothing(next_event_time(host))
        @test next_event_time(host) == next_event_time(device)
        old = statistics(host)
        stamp = step_event!(host)
        counts = statistics(host)
        if counts.wfs_frames != old.wfs_frames
            fill!(frame(p.wfs.detector), NaN32)
            fill!(p.staging, NaN32)
            fill!(device.owner.readout_frame, NaN32)
            M.synchronize_product!(p.wfs_rate)
        end
        if counts.science_frames != old.science_frames
            fill!(frame(p.camera.detector), NaN32)
            M.synchronize_product!(p.science.rate)
        end
        @test step_event!(device) == stamp
        push!(trace, publication(device))
        @test statistics(device) == counts
        a, b = host.owner.state, device.owner.state
        @test a.applied_ns == b.applied_ns
        @test a.applied ≈ b.applied atol=2e-11
        worst_tilt = max(worst_tilt, abs(a.applied - b.applied))
        if old.samples != counts.samples || old.updates != counts.updates
            residual = Array(opd(p))
            expected = opd(host.owner.plant)
            @test residual ≈ expected rtol=8e-4 atol=2e-11
            worst_opd = max(worst_opd, maximum(abs, residual - expected))
            @test only(Array(graph_input(p.mirror, Val(:command)))) == b.applied
        end
        if counts.wfs_frames != old.wfs_frames
            @test device.owner.readout_frame == permutedims(Array(frame(p.wfs.detector)))
            @test device.owner.readout_frame ≈ host.owner.readout_frame rtol=8e-4
            worst_frame = max(worst_frame,
                norm(device.owner.readout_frame - host.owner.readout_frame) / norm(host.owner.readout_frame))
        end
        if counts.science_frames != old.science_frames
            @test Array(science_frame(device)) ≈ science_frame(host) rtol=8e-4
        end
    end
    @test isnothing(next_event_time(device))
    @test all(g -> !graph_step_pending(g), graphs(p))
    image = Array(science_frame(device))
    relative_science = norm(image - science_frame(host)) / norm(science_frame(host))
    @show path t.adoption missing_sequence worst_tilt worst_opd worst_frame relative_science
    reset_simulation!(device)
    @test isnothing(science_frame(device))
    check_replay!(device, trace)
    @test simulation_time(device) == STOP
    @test Array(science_frame(device)) == image
end

@testset "Synchronous device trajectory" begin
    for path in (:native, :proper), adoption in (:exact, :next_source)
        compare_trajectory(Timing(; adoption), path)
    end
    compare_trajectory(Timing(readout=ModelDuration(0), deadline=ModelDuration(500_000),
        processing=ModelDuration(0), application=ModelDuration(0),
        science=PeriodicSchedule(period_ns=1_000_000, phase_ns=100_000),
        science_exposure=ModelDuration(800_000)), :native; missing_sequence=1)
    compare_trajectory(Timing(readout=ModelDuration(100_000)), :native)
end

@testset "Independent illuminated intervals" begin
    rate = Backends.allocate_device_array(TARGET, Float32, 2, 2)
    shutter = M.prepare_exposure(rate, ModelDuration(500_000), 0.1)
    function expose!(change)
        M.start!(shutter, 500_000)
        M.accumulate!(shutter, fill!(rate, 10_000), change)
        fill!(frame(shutter.detector), NaN32)
        return Array(M.finish!(shutter, fill!(rate, 30_000), 1_000_000))
    end
    @test expose!(700_000) ≈ fill(11, 2, 2)
    @test expose!(750_000) ≈ fill(10, 2, 2)
    @test !isapprox(expose!(710_000), fill(11, 2, 2))
    offset = M.prepare_exposure(rate, ModelDuration(800_000), 0.1)
    M.start!(offset, 100_000)
    M.accumulate!(offset, fill!(rate, 10_000), 400_000)
    M.accumulate!(offset, fill!(rate, 20_000), 800_000)
    @test Array(M.finish!(offset, fill!(rate, 40_000), 900_000)) ≈ fill(15, 2, 2)
    for bad in (-1f0, Inf32, NaN32)
        M.start!(shutter, 0)
        copyto!(rate, Float32[1 2; 3 bad])
        @test_throws ErrorException M.accumulate!(shutter, rate, 100_000)
        @test iszero(shutter.cursor_ns)
        shutter = M.prepare_exposure(rate, ModelDuration(500_000), 0.1)
    end
end

function warmed_interval_bytes(shutter, rate)
    M.start!(shutter, 0)
    M.accumulate!(shutter, rate, 1)
    return @allocated M.accumulate!(shutter, rate, 2)
end

@testset "Reused rate status and grid dimensions" begin
    for n in (4, 8, 128)
        rate = Backends.allocate_device_array(TARGET, Float32, n, n)
        fill!(rate, 1f4)
        shutter = M.prepare_exposure(rate, ModelDuration(500_000), 0.1)
        @test warmed_interval_bytes(shutter, rate) == 0
        @test Array(shutter.weighted) == fill(20_000.0, n, n)
        @test_throws DimensionMismatch M.accumulate!(shutter, similar(rate, n, n + 1), 3)
        @test shutter.cursor_ns == 2
    end
end

@testset "Physical identities across a missing command and the cycle boundary" begin
    t = Timing()
    owner = M.prepare_loop(t, 17, :native, 1, TARGET)
    record(ns, port, sequence) = CapturedModelTimestamp(ModelTimestamp(ns),
        ModelDuration(2), (; port, sequence))
    clocks = (; close_wfs=[record(500_000k, 1, k) for k in 1:21],
        effective=[record(500_000k + 200_000, 2, k) for k in 2:21])
    operations = map(M.operations(t)) do op
        clock = get(clocks, op.name, op.clock)
        M.SimulationOperation(op.name, op.phase, clock; op.after, op.writes)
    end
    stop = ModelTimestamp(10_700_000)
    device = M.Simulations.prepare_simulation(owner, operations; horizon=stop)
    host = prepare_simulation(t; horizon=stop, missing_sequence=1)
    trace = typeof(publication(device))[]
    while !isnothing(next_event_time(device))
        stamp = step_event!(device)
        run_until!(host, stamp)
        push!(trace, publication(device))
        @test statistics(device) == statistics(host)
        @test owner.state.applied_ns == host.owner.state.applied_ns
        @test owner.state.applied ≈ host.owner.state.applied atol=2e-11
        @test owner.readout_frame ≈ host.owner.readout_frame rtol=8e-4
        if stamp == ModelTimestamp(10_050_000)
            @test owner.state.received == owner.state.pending == 20
        end
    end
    @test statistics(device).updates == 20
    @test owner.state.applied_ns == 10_700_000
    @test Array(science_frame(device)) ≈ science_frame(host) rtol=8e-4
    reset_simulation!(device)
    check_replay!(device, trace)
end

@testset "Pending ownership blocks replacement" begin
    device = prepare_simulation(; target=TARGET)
    air = device.owner.plant.air
    ticket = step_graph_async!(air)
    try
        @test_throws SimulationError reset_simulation!(device)
        @test device.owner.plant.air === air
        @test_throws ArgumentError step_event!(device)
    finally
        wait_graph_step!(ticket)
    end
    reset_simulation!(device)
    @test step_event!(device) == ModelTimestamp(0)
end

@testset "Failure fences and reset" begin
    device = prepare_simulation(; target=TARGET)
    run_until!(device, STOP)
    expected = Array(science_frame(device))
    for operation in (:integrate_wfs, :integrate_science)
        reset_simulation!(device)
        run_until!(device, ModelTimestamp(650_000))
        p = device.owner.plant
        fill!(operation === :integrate_wfs ? p.wfs_rate : p.science.rate, NaN32)
        M.synchronize_product!(p.wfs_rate)
        @test_throws SimulationError step_event!(device)
        @test simulation_failure(device).operation === operation
        @test simulation_time(device) == ModelTimestamp(650_000)
        @test_throws ErrorException science_frame(device)
        @test all(g -> !graph_step_pending(g), graphs(p))
        reset_simulation!(device)
        run_until!(device, STOP)
        @test Array(science_frame(device)) == expected
    end
end

# Exercise the same storage with explicit graph tickets in isolation. A failed
# caller must retire the producer even if it skips the dependent graph.
function sample_and_compose!(p; interrupt=false)
    producer = step_graph_async!(p.air)
    try
        @test graph_step_pending(p.air)
        interrupt && error("caller stopped between submission and consumption")
    finally
        wait_graph_step!(producer)
    end
    consumer = step_graph_async!(p.composition)
    wait_graph_step!(consumer)
end

@testset "Explicit asynchronous dependency and interrupted submission" begin
    p = M.prepare_plant(Timing(), 17, :native, TARGET)
    M.apply_command!(p, 1f-8)
    @test_throws ErrorException sample_and_compose!(p; interrupt=true)
    @test !graph_step_pending(p.air)
    @test graph_step_sequence(p.air) == 1
    @test graph_step_sequence(p.composition) == 0
    reset_graph!(p.air)
    sample_and_compose!(p)
    @test all(g -> !graph_step_pending(g), graphs(p))
    host = M.prepare_plant(Timing(), 17, :native)
    M.apply_command!(host, 1f-8)
    step_graph!(host.air)
    step_graph!(host.composition)
    @test Array(opd(p)) ≈ opd(host) rtol=8e-4 atol=2e-11
end
