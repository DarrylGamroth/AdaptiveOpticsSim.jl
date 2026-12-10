include("replay.jl")
include("../../../gpu_profile_ranges.jl")

function trace_frames()
    graphs = map(MODELS) do name
        graph = prepare_graph(name)
        stage_command!(graph, last(POKES))
        for _ in 1:WARMUP
            step_graph!(graph)
        end
        graph
    end
    capture() do
        for (name, graph) in zip(MODELS, graphs)
            for _ in 1:4
                mark(name) do
                    step_graph!(graph)
                end
            end
        end
    end
    for (name, graph) in zip(MODELS, graphs)
        @assert graph_step_sequence(graph) == WARMUP + 4
        check_frame(graph)
        for product in (:pupil_opd, :photon_rate, :detector_frame, :frame)
            write(joinpath(RUN_DIRECTORY, "$name-$product.bin"), Array(graph_output(graph, product)))
        end
    end
end

trace_frames()
