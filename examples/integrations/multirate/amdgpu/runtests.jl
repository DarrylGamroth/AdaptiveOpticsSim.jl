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
