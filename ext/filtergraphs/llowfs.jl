function O.llowfs_filter_graph(definition::AOG.AlgorithmGraphDefinition)
    length(definition.nodes) == 2 && isempty(definition.delayed_links) &&
        isempty(definition.parameters) && length(definition.links) == 1 &&
        length(definition.outputs) == 1 ||
        throw(ArgumentError("LLOWFS requires one optical train feeding one pixel integration node"))
    pixel_index = findfirst(node -> AOG._node_type(node) === AOG.PixelIntegrationNode{Float32},
        definition.nodes)
    pixel_index === nothing && throw(ArgumentError("LLOWFS requires Float32 pixel integration"))
    train, pixels = definition.nodes[3 - pixel_index], definition.nodes[pixel_index]
    train_name, pixel_name = AOG._node_name(train), AOG._node_name(pixels)
    link = only(definition.links)
    output = only(definition.outputs)
    link.source == AOG.AlgorithmPortReference(train_name, :output) &&
        link.destination == AOG.AlgorithmPortReference(pixel_name, :input) &&
        output.source == AOG.AlgorithmPortReference(pixel_name, :output) &&
        AOG._boundary_name(output) === :intensity ||
        throw(ArgumentError("LLOWFS must export the integrated intensity"))
    input_names = (:pupil_opd, :pupil_amplitude, :dm_opd)
    length(definition.inputs) == length(input_names) && all(input_names) do name
        any(definition.inputs) do input
            AOG._boundary_name(input) === name &&
                input.destination == AOG.AlgorithmPortReference(train_name, name)
        end
    end || throw(ArgumentError("LLOWFS must bind pupil OPD, pupil amplitude, and DM OPD"))
    nodes = (
        (; name=train_name, label=FGA.algorithm_label(OpticalTrainF32), config=(; definition=train)),
        (; name=pixel_name, label=FGA.algorithm_label(PixelIntegrationF32), config=(; definition=pixels)),
    )
    links = ("$train_name:output" => "$pixel_name:input",)
    inputs = NamedTuple{input_names}(map(name -> "$train_name:$name", input_names))
    document = (; nodes, links, inputs, outputs=(; intensity="$pixel_name:output"))
    return (; document, algorithms=(OpticalTrainF32, PixelIntegrationF32))
end
