using AdaptiveOpticsSim
using CUDA
using KernelAbstractions

include(joinpath(@__DIR__, "../../../../test/output_snapshot_fixture.jl"))

function snapshot_cycles!(snapshot, cycles)
    for _ in 1:cycles
        snapshot_cycle!(snapshot)
    end
    return nothing
end

function warmed_snapshot_bytes(snapshot, cycles)
    snapshot_cycles!(snapshot, 20)
    return @allocated snapshot_cycles!(snapshot, cycles)
end

function measure_snapshot(cycles)
    graphs = AdaptiveOpticsSim.AlgorithmGraphs
    backends = AdaptiveOpticsSim.Backends
    target = backends.AcceleratorComputeDevice(backends.CUDABackend(), 0)
    graph = snapshot_test_graph(target; execution=graphs.CapturedGraphExecution())
    graphs.step_graph!(graph)
    snapshot = graphs.prepare_graph_output_snapshot(graph, Val(:opd))
    try
        producer_bytes = warmed_snapshot_bytes(snapshot, cycles)
        task_bytes = fetch(@async warmed_snapshot_bytes(snapshot, cycles))
        println("Julia ", VERSION, ", CUDA.jl ", pkgversion(CUDA),
            ", KernelAbstractions ", pkgversion(KernelAbstractions), ", ", CUDA.name(CUDA.device()))
        println("CUDA runtime ", CUDA.runtime_version(), ", driver API ", CUDA.driver_version())
        println("cycles_per_task=", cycles, " producer_bytes=", producer_bytes,
            " separate_task_bytes=", task_bytes)
        @assert iszero(producer_bytes) && iszero(task_bytes)
    finally
        close(snapshot)
    end
end

measure_snapshot(2048)
