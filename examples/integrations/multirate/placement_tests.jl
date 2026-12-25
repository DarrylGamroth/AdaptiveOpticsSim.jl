# Exercise the same non-actuating model on both backends. Copies below are
# test oracles and are outside the measured trajectory.
@testset "Placement admission and interrupted join" begin
    @test_throws ArgumentError M.RatePlacement(max_cut_bytes=-1)
    @test_throws ArgumentError M.RatePlacement(field_event=true)
    @test_throws ArgumentError M.RatePlacement(field_event=true, overlap=true, host_science=true)
    event = M.RatePlacement(field_event=true, overlap=true)
    @test_throws ArgumentError prepare_simulation(; target=TARGET, placement=event, path=:proper)
    @test_throws ArgumentError prepare_simulation(; placement=M.RatePlacement(overlap=true))
    @test_throws ArgumentError prepare_simulation(; target=TARGET,
        placement=M.RatePlacement(host_science=true, max_cut_bytes=255))
    # Submission can be refused before setting either pending or failed.
    sim = prepare_simulation(; target=TARGET, placement=M.RatePlacement(overlap=true))
    stopped = sim.owner.plant
    stopped.pyramid.state.submission_id = typemax(UInt64)
    @test_throws SimulationError step_event!(sim)
    @test simulation_failure(sim).operation === :pyramid_rate
    @test simulation_failure(sim).occurrence == 1
    @test iszero(graph_step_sequence(stopped.science.graph))

    p = M.prepare_plant(Timing(), 17, :native, TARGET)
    @test_throws ErrorException M.with_pending_step!(p.pyramid) do
        @test graph_step_pending(p.pyramid)
        error("interruption during the independent branch")
    end
    @test !graph_step_pending(p.pyramid)
    @test graph_step_sequence(p.pyramid) == 1
    @test graph_step_sequence(p.science.graph) == 0
end

@testset "One frozen pupil, two independently placed readers" begin
    cases = ((:native, false, false), (:native, true, false), (:proper, false, false),
        (:proper, true, false), (:native, false, true))
    for (path, host_science, field_event) in cases
        placement = M.RatePlacement(; host_science, overlap=true, field_event, max_cut_bytes=256)
        a = prepare_simulation(; target=TARGET, path, missing_sequence=2)
        b = prepare_simulation(; target=TARGET, path, placement, missing_sequence=2,
            trace_frames=64)
        p = b.owner.plant
        @test compute_device(p.pyramid) == TARGET
        science_target = host_science ? Backends.HostComputeDevice() : TARGET
        @test compute_device(p.science.graph) == compute_device(p.camera.detector) ==
            science_target
        @test p.pyramid.context.stream != caller_stream()
        if host_science
            @test M.opd_map(p.science.pupil) !== opd(p)
        else
            @test p.pyramid.context.stream != p.science.graph.context.stream
        end
        if field_event
            @test p.handoff.producer === p.pyramid.context
            @test p.handoff.consumer === p.science.graph.context
            # A stale field must not pass as a successful first formation.
            fill!(M.field_values(p.science.field), ComplexF32(NaN32))
            M.synchronize_product!(M.field_values(p.science.field))
        end
        while !isnothing(next_event_time(a))
            frames = statistics(a).science_frames
            @test step_event!(a) == step_event!(b)
            if statistics(a).science_frames != frames
                @test Array(science_frame(b)) ≈ Array(science_frame(a)) rtol=8e-4
            end
            @test statistics(a) == statistics(b)
            @test a.owner.state.applied == b.owner.state.applied
            @test a.owner.state.applied_ns == b.owner.state.applied_ns
            @test a.owner.readout_frame == b.owner.readout_frame
            @test all(g -> !graph_step_pending(g), graphs(p))
            @test Array(opd(p)) == Array(opd(a.owner.plant))
            if field_event
                @test Array(p.science.rate) == Array(a.owner.plant.science.rate)
                @test Array(M.field_values(p.science.field)) ==
                    Array(M.field_values(a.owner.plant.science.field))
            else
                @test Array(p.science.rate) ≈ Array(a.owner.plant.science.rate) rtol=8e-4
            end
            if host_science
                @test M.opd_map(p.science.pupil) == Array(opd(p))
            end
        end
        profile = M.resource_profile(b)
        count = profile.profiles.pyramid.activations
        @test count == profile.profiles.science.activations
        @test profile.pupil_copies == (host_science ? count : 0)
        @test profile.pupil_bytes == 256 * profile.pupil_copies
        @test profile.host_bytes == 20 * 16sizeof(Float32)
        @test count > 0
        for (x, y) in zip(profile.profiles.pyramid.trace.frames, profile.profiles.science.trace.frames)
            @test !x.failed && !y.failed
            @test x.submitted <= y.start <= y.terminal <= x.wait
        end
        expected = Array(science_frame(b))
        @test expected ≈ Array(science_frame(a)) rtol=8e-4
        reset_simulation!(b)
        @test b.owner.plant.placement == placement
        run_until!(b, STOP)
        @test Array(science_frame(b)) == expected
    end
end

@testset "Field event ownership and failed prefix" begin
    placement = M.RatePlacement(overlap=true, field_event=true)
    sim = prepare_simulation(; target=TARGET, placement)
    p = sim.owner.plant
    graph = p.science.graph
    field = M.field_values(p.science.field)
    fill!(field, ComplexF32(0.25))
    M.synchronize_product!(field)
    ticket = step_graph_async!(graph)
    try
        @test_throws SimulationError step_event!(sim)
        @test simulation_failure(sim).operation === :science_rate
        @test graph_step_pending(graph)
        @test iszero(graph_step_sequence(p.pyramid))
    finally
        wait_graph_step!(ticket)
    end
    @test all(==(ComplexF32(0.25)), Array(field))
    reset_simulation!(sim)
    q = sim.owner.plant
    @test q.handoff.ready !== p.handoff.ready
    @test_throws ErrorException M.submit_branch!(q.pyramid) do execution, nodes
        M.signal_ready!(q.handoff)
        error("interrupted field submission")
    end
    @test graph_failed(q.pyramid) && !graph_step_pending(q.pyramid)
    @test iszero(graph_step_sequence(q.pyramid))
    reset_simulation!(sim)
    run_until!(sim, STOP)
    @test all(isfinite, Array(science_frame(sim)))
end
