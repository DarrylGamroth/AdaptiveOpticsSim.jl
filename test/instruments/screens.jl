# The same seed on two array backends need not generate the same turbulence.
# Freeze the phase samples themselves for deterministic optical comparisons.
function instrument_screens(graph)
    sky = AlgorithmGraphs.prepared_graph_node(graph, Val(:atmosphere))
    return map(sky.atmosphere.layers) do layer
        map(AdaptiveOpticsSim.Atmospheres._moving_layer_screens(layer)) do screen
            Array(screen.state.phase_rad)
        end
    end
end

function stage_screens!(graph, screens)
    sky = AlgorithmGraphs.prepared_graph_node(graph, Val(:atmosphere))
    @assert length(sky.atmosphere.layers) == length(screens)
    for (layer, inputs) in zip(sky.atmosphere.layers, screens)
        destinations = AdaptiveOpticsSim.Atmospheres._moving_layer_screens(layer)
        @assert length(destinations) == length(inputs)
        for (screen, values) in zip(destinations, inputs)
            @assert size(screen.state.phase_rad) == size(values)
            copyto!(screen.state.phase_rad, values)
        end
    end
    Backends.synchronize_backend!(Backends.execution_style(sky.pupil.opd))
end
