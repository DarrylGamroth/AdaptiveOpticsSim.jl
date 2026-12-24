using AMDGPU
using AdaptiveOpticsSim.AlgorithmGraphs
using AdaptiveOpticsSim.Backends
using FFTW, LinearAlgebra, Test
include("../Multirate.jl")
using .Multirate

AMDGPU.functional() || error("this selector requires a local AMDGPU device")
AMDGPU.allowscalar(false)
BLAS.set_num_threads(1)
FFTW.set_num_threads(1)
const M = Multirate
const TARGET = compute_device(ROCArray(zeros(Float32, 1)))
const STOP = ModelTimestamp(10_000_000)
@show VERSION AMDGPU.device() TARGET

include("../accelerator_tests.jl")

@testset "Measured HIP frames and detector staging" begin
    sim = prepare_simulation(; target=TARGET, trace_events=512, trace_frames=64)
    run_until!(sim, STOP)
    result = M.resource_profile(sim)
    @test iszero(result.schedule.dropped)
    @test result.host_copies == 20 && result.host_bytes == 20 * 16sizeof(Float32)
    @test result.profiles.science.report.captured_nodes == 1
    @test result.profiles.science.report.capture_required.focus
    @test result.profiles.wfs.activations == 20 && result.profiles.air.activations == 40
    @test sum(Array(science_frame(sim))) ≈ 1_625_000 rtol=1e-5
    for (name, g) in pairs(result.profiles)
        @test g.trace.completed == g.activations && iszero(g.trace.dropped)
        @test all(f -> isempty(f.nodes) && !isnothing(f.device_ns) && !f.failed,
            g.trace.frames)
        device_ns = sum(f -> f.device_ns, g.trace.frames)
        @test device_ns > 0
        @info "HIP graph profile" name g.activations device_ns g.trace.wait_ns
    end
    science = sim.owner.plant.science
    graph = science.graph
    AlgorithmGraphs.reset_graph_trace!(graph)
    field = fill(ComplexF32(0.5), size(graph_input(graph, Val(:field))))
    AlgorithmGraphs.copyto_graph_input!(graph, :field, field)
    ticket = step_graph_async!(graph)
    @test_throws ArgumentError AlgorithmGraphs.graph_trace(graph)
    wait_graph_step!(ticket)
    t = AlgorithmGraphs.graph_trace(graph)
    @test t.input_copies == 1 && t.input_bytes == sizeof(field)
    @test only(t.frames).device_ns > 0
    @test sum(Array(science.rate)) ≈ length(field) * 0.25f0 rtol=2e-5
end

# Deliver writes from the caller stream to a captured consumer. Keep both
# the external field and the event alive until the one ticket is retired.
function transfer_field!(graph, field, ready, amplitude; interrupt=false)
    fill!(field, ComplexF32(amplitude))
    AMDGPU.HIP.record(ready)
    AMDGPU.HIP.hipStreamWaitEvent(graph.context.stream, ready, AMDGPU.HIP.hipEventWaitDefault)
    ticket = step_graph_async!(graph)
    try
        interrupt && error("injected interruption after consumer submission")
    finally
        wait_graph_step!(ticket)
    end
end

@testset "Captured science input reuse after interrupted submission" begin
    p = M.prepare_plant(Timing(), 17, :native, TARGET)
    graph = p.science.graph
    field = graph_input(graph, Val(:field))
    @test graph.context.stream != AMDGPU.stream()
    ready = AMDGPU.HIP.HIPEvent(AMDGPU.stream(); do_record=false)
    for amplitude in (1f0, 0f0, 0.5f0)
        fill!(p.science.rate, NaN32)
        if iszero(amplitude)
            @test_throws ErrorException transfer_field!(graph, field, ready, amplitude;
                interrupt=true)
        else
            transfer_field!(graph, field, ready, amplitude)
        end
        @test !graph_step_pending(graph)
        @test sum(Array(p.science.rate)) ≈ length(field) * amplitude^2 rtol=2e-5
    end
end
