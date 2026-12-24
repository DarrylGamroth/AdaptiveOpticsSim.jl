# Run in a fresh process only. Specialize the graph completion seam for this
# process to inject a failed status *after* the real device work completes.
using AMDGPU, AdaptiveOpticsSim, AdaptiveOpticsSim.AlgorithmGraphs, AdaptiveOpticsSim.Backends
using FFTW, LinearAlgebra, Test
include("../Multirate.jl")
using .Multirate

AMDGPU.functional() || error("a local AMDGPU device is required")
AMDGPU.allowscalar(false)
BLAS.set_num_threads(1)
FFTW.set_num_threads(1)
const TARGET = compute_device(ROCArray(zeros(Float32, 1)))
const STOP = ModelTimestamp(10_000_000)
const failed_stream = Ref{Union{Nothing,AMDGPU.HIPStream}}(nothing)
const completion_errors = Ref(0)
const DeviceContext = Base.get_extension(AdaptiveOpticsSim,
    :AdaptiveOpticsSimAMDGPUExt).AMDGPUPreparedDeviceExecutionContext

function AlgorithmGraphs._synchronize_graph!(
        ::AlgorithmGraphs._PreparedCapturedGraphExecution, context::DeviceContext)
    AMDGPU.synchronize(context.stream; blocking=true)
    if context.stream == failed_stream[]
        completion_errors[] += 1
        error("injected completion error")
    end
    return nothing
end

@testset "Failed science completion survives a failed reset" begin
    sim = prepare_simulation(; target=TARGET, trace_frames=64, trace_events=512)
    reference = prepare_simulation(; target=TARGET)
    run_until!(sim, ModelTimestamp(650_000))
    p = sim.owner.plant
    g = p.science.graph
    @test g.context.stream != AMDGPU.stream()
    failed_stream[] = g.context.stream
    try
        @test_throws SimulationError step_event!(sim)
        @test simulation_failure(sim).operation === :science_rate
        @test simulation_time(sim) == ModelTimestamp(650_000)
        @test completion_errors[] == 2
        @test graph_failed(g) && !graph_step_pending(g)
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
