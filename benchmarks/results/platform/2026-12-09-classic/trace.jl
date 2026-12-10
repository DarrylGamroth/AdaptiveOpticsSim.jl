# Use the same production configuration and complete HIL frame as the timed replay.
include("../2026-12-09-full-prefix/classic/replay.jl")
include("../../../gpu_profile_ranges.jl")

function trace_classic()
    mkpath(OUT)
    isfile(joinpath(OUT, "1-atmosphere_opd.bin")) && error("choose a fresh trace directory")
    BLAS.set_num_threads(1)
    B.set_fft_provider_threads!(1)
    plant = system("production", TARGET)
    @assert captured_graph_node_count(plant.graph) == 5
    replay_block!(plant, 1, WARMUP)
    capture() do
        for sequence in (WARMUP + 1):(WARMUP + 4)
            mark("classic_frame") do
                replay_frame!(plant, sequence)
            end
        end
    end

    # Compare seeded products outside the measured region, including detector noise.
    reset_hil_boundary!(plant.boundary, plant.driver)
    for sequence in 1:4
        replay_frame!(plant, sequence)
        for name in (:atmosphere_opd, :pdm_surface_opd, :pupil_opd, :shwfs_photon_rate, :shwfs_frame)
            values = Array(graph_output(plant.graph, name))
            write(joinpath(OUT, "$(sequence)-$(name).bin"), values)
        end
    end
end

trace_classic()
