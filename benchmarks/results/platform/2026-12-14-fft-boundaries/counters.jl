# Profile the same two captured graphs used in the timing comparison.
include("../../../cuda/instruments/fft_boundaries.jl")

function prepare_camera(definition, probe, target, branch, kind, compare)
    gpu = IC.prepare_system(definition; simulation_graph=branch, target,
        execution=CapturedGraphExecution()).graph
    reference = response!(gpu, probe)
    jobs = B._with_prepared_device_execution_context(gpu.context) do
        trials(Proper.prepare_cuda_graph, gpu, target, kind, compare)
    end
    return (; gpu, reference, jobs)
end

function compare_passes!(cameras)
    for camera in cameras, mode in (:separate, :joined)
        B._with_prepared_device_execution_context(camera.gpu.context) do
            Proper.launch_cuda_graph!(getproperty(camera.jobs, mode))
            CUDA.synchronize()
        end
        image = Array(graph_output(camera.gpu, :intensity))
        @assert relative_error(image, camera.reference) < 1e-4
    end
end

function profile_passes(root)
    CUDA.allowscalar(false)
    BLAS.set_num_threads(1)
    B.set_fft_provider_threads!(1)
    target = B.compute_device(CUDA.zeros(Float32, 1))
    definition = joinpath(root, "generated", "fitted-no-ghosts", "definition.yaml")
    probe = camera_probes(root)[2]
    cameras = (prepare_camera(definition, probe, target, "llowfs", Val(:llowfs), separate_screens),
        prepare_camera(definition, probe, target, "scc", Val(:scc), separate_normalizations))
    compare_passes!(cameras)
    CUDA.@profile external=true compare_passes!(cameras)
end

if abspath(PROGRAM_FILE) == @__FILE__
    profile_passes(joinpath(abspath(Clocked.SIMULATIONS), "spiders"))
end
