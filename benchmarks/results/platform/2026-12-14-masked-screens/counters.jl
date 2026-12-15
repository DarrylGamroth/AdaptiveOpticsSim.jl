# Compare one captured sample of the same camera under all three lowerings.
include("../../../cuda/instruments/masked_screens.jl")

function replay_screens!(graph, jobs, reference)
    for key in (:separate, :dense, :bounded)
        B._with_prepared_device_execution_context(graph.context) do
            Proper.launch_cuda_graph!(jobs[key])
            CUDA.synchronize()
        end
        image = Array(graph_output(graph, :intensity))
        @assert relative_error(image, reference) < 1e-4
    end
end

function profile_screens(root)
    CUDA.allowscalar(false)
    BLAS.set_num_threads(1)
    B.set_fft_provider_threads!(1)
    target = B.compute_device(CUDA.zeros(Float32, 1))
    definition = joinpath(root, "generated", "fitted-no-ghosts", "definition.yaml")
    graph = IC.prepare_system(definition; simulation_graph="scc", target,
        execution=CapturedGraphExecution()).graph
    reference = response!(graph, camera_probes(root)[2])
    jobs = B._with_prepared_device_execution_context(graph.context) do
        trials(Proper.prepare_cuda_graph, graph, target, Val(:scc), screen_variants)
    end
    replay_screens!(graph, jobs, reference)
    CUDA.@profile external=true replay_screens!(graph, jobs, reference)
end

profile_screens(joinpath(abspath(Clocked.SIMULATIONS), "spiders"))
