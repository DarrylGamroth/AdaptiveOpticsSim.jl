@testset "Science failure and failed reset with $mode" for mode in (:serial, :overlap, :event)
    sim = prepare_simulation(; target=TARGET, trace_frames=64, trace_events=512,
        placement=Multirate.RatePlacement(; overlap=mode !== :serial,
            field_event=mode === :event))
    reference = prepare_simulation(; target=TARGET)
    run_until!(sim, ModelTimestamp(650_000))
    p = sim.owner.plant
    g = p.science.graph
    @test g.context.stream != caller_stream()
    completion_errors[] = 0
    failed_stream[] = g.context.stream
    try
        @test_throws SimulationError step_event!(sim)
        @test simulation_failure(sim).operation === :science_rate
        @test simulation_failure(sim).occurrence == graph_step_sequence(g) + 1
        @test simulation_time(sim) == ModelTimestamp(650_000)
        @test completion_errors[] == 2
        @test graph_failed(g) && !graph_step_pending(g)
        @test !graph_step_pending(p.pyramid)
        failed = last(AlgorithmGraphs.graph_trace(g).frames)
        @test failed.failed && iszero(failed.synchronized) && isnothing(failed.device_ns)
        event = last(Multirate.Simulations.simulation_profile(sim).events)
        @test event.failed && event.location == simulation_failure(sim)
        @test_throws SimulationError reset_simulation!(sim)
        @test completion_errors[] > 2
        @test sim.owner.plant.science.graph === g
        @test !isnothing(simulation_failure(sim)) && simulation_failure(sim).phase === :reset
        @test_throws ArgumentError step_event!(sim)
        @test_throws ErrorException science_frame(sim)
        @test_throws ErrorException statistics(sim)
    finally
        failed_stream[] = nothing
    end
    reset_simulation!(sim)
    @test !graph_failed(g)
    @test isnothing(simulation_failure(sim))
    while !isnothing(next_event_time(reference))
        @test step_event!(sim) == step_event!(reference)
        @test statistics(sim) == statistics(reference)
        @test sim.owner.readout_frame == reference.owner.readout_frame
        @test sim.owner.state.applied == reference.owner.state.applied
        @test sim.owner.state.applied_ns == reference.owner.state.applied_ns
    end
    @test simulation_time(sim) == STOP
    @test Array(science_frame(sim)) == Array(science_frame(reference))
end
