# Profile the configured plants, including detector noise, within the same
# NVTX ranges used by the integration tests. CAL2 needs external illumination.
include("replay.jl")

function trace_plant(root, name)
    graph = configured_system(root, name).graph
    @test captured_graph_node_count(graph) == length(graph.nodes)
    for _ in 1:12
        step_graph!(graph)
    end
    check_warmed_replay(graph, name)
end

function trace_plants(root)
    CUDA.allowscalar(false)
    BLAS.set_num_threads(1)
    B.set_fft_provider_threads!(1)
    ENV["AOS_TRACE_REPLAY"] = "1"
    @testset "Configured CUDA plants" begin
        trace_plant(root, "revolt-copper")
        for branch in ("llowfs", "scc", "scc_unfringed")
            GC.gc()
            CUDA.reclaim()
            replay_cal2(root, branch)
        end
        for name in ("gpi2", "revolt-classic")
            GC.gc()
            CUDA.reclaim()
            trace_plant(root, name)
        end
    end
end

trace_plants(abspath(only(ARGS)))
