# Exercise the same non-actuating model on both backends. Copies below are
# test oracles and are outside the measured trajectory.
@testset "Placement admission and interrupted join" begin
    @test_throws ArgumentError M.RatePlacement(max_cut_bytes=-1)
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
    for path in (:native, :proper), host_science in (false, true)
        placement = M.RatePlacement(; host_science, overlap=true, max_cut_bytes=256)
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
            @test Array(p.science.rate) ≈ Array(a.owner.plant.science.rate) rtol=8e-4
            if host_science
                @test M.opd_map(p.science.pupil) == Array(opd(p))
            end
        end
        profile = M.resource_profile(b)
        count = profile.profiles.pyramid.activations
        @test count == profile.profiles.science.activations
        @test profile.pupil_copies == (host_science ? count : 0)
        @test profile.pupil_bytes == 256profile.pupil_copies
        @test profile.host_bytes == 20 * 16sizeof(Float32)
        @test count > 0
        for (a, b) in zip(profile.profiles.pyramid.trace.frames, profile.profiles.science.trace.frames)
            @test !a.failed && !b.failed
            @test a.submitted <= b.start <= b.terminal <= a.wait
        end
        expected = Array(science_frame(b))
        @test expected ≈ Array(science_frame(a)) rtol=8e-4
        reset_simulation!(b)
        @test b.owner.plant.placement == placement
        run_until!(b, STOP)
        @test Array(science_frame(b)) == expected
    end
end
