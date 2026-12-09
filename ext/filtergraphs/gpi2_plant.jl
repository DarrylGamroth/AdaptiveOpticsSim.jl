function gpi2_ports(definition, direction)
    ports = AOG.graph_node_ports(AOG._node_type(definition), definition.config)
    return filter(port -> AOG._port_direction(port) === direction &&
        AOG._port_role(port) === :data, ports)
end

gpi2_port_values(ports, arrays) = NamedTuple{map(AOG._port_name, ports)}(arrays)

function gpi2_parameters(parameters, ::B.HostComputeDevice)
    return parameters
end

function gpi2_parameters(parameters, target::B.AcceleratorComputeDevice)
    return map(parameters) do values
        storage = B.allocate_device_array(target, eltype(values), size(values)...)
        copyto!(storage, values)
    end
end

function prepare_gpi2_node(definition, inputs::Tuple, outputs::Tuple, parameters=(;))
    target = B.compute_device(first(outputs))
    return AOG.prepare_graph_node(AOG._node_type(definition), definition.config,
        definition.props, gpi2_port_values(gpi2_ports(definition, :input), inputs),
        gpi2_port_values(gpi2_ports(definition, :output), outputs),
        gpi2_parameters(parameters, target), target)
end

struct CapturedGPI2Node{O}
    owner::O
end

FGA.preflight(node::CapturedGPI2Node) = AOG._preflight_captured_graph_node!(node.owner)
FGA.preserves_inputs(::CapturedGPI2Node) = true
FGA.enqueue!(node::CapturedGPI2Node) = AOG.enqueue_captured_graph_node!(node.owner)
FGA.complete!(node::CapturedGPI2Node, ::Int32) = AOG._complete_captured_graph_node!(node.owner)
FGA.reset!(node::CapturedGPI2Node) = AOG.reset_graph_node!(node.owner)

gpi2_algorithm(::Type{AOG.PyramidRateNode{Float32}}) = PyramidRateF32
gpi2_algorithm(::Type{AOG.EMCCDDetectorAcquisitionNode{Float32}}) = EMCCDF32
gpi2_algorithm(::Type{AOG.DetectorFrameLayoutNode}) = DetectorFrameLayoutF32

function gpi2_algorithm(type)
    algorithm = gpi2_science_relay_algorithm(type)
    algorithm === nothing && throw(ArgumentError("unsupported GPI2 plant node $type"))
    return algorithm
end

gpi2_node_configuration(node, ::NamedTuple{()}) = (; definition=node)
gpi2_node_configuration(node, parameters) = (; definition=node, parameters)

function gpi2_node_configuration(node::AOG.AlgorithmNodeDefinition{
        Name,AOG.PupilOPDCompositionNode{Float32}}, parameters::NamedTuple{()}) where {Name}
    return (; definition=node, parameters)
end

function gpi2_parameter_bindings(node, bindings)
    name = AOG._node_name(node)
    contracts = AOG._parameter_contracts(values(node.ports))
    parameters = AOG._bind_node_parameters(name, contracts, bindings)
    return NamedTuple{map(AOG._port_name, contracts)}(parameters)
end

gpi2_endpoint(port) = string(AOG._node_name(port), ':', AOG._port_name(port))

function O.gpi2_plant_filter_graph(definition::AOG.AlgorithmGraphDefinition)
    isempty(definition.delayed_links) ||
        throw(ArgumentError("the GPI2 plant recipe requires direct links"))
    admitted = AOG._admitted_graph_nodes(definition)
    bindings = map(definition.parameters) do binding
        AOG.SparseParameterBinding(binding.endpoint, Array(binding.values))
    end
    AOG._validate_parameters!(admitted, bindings, B.HostComputeDevice())
    algorithms = map(node -> gpi2_algorithm(AOG._node_type(node)), definition.nodes)
    nodes = map(definition.nodes, algorithms, values(admitted)) do node, algorithm, contract
        (; name=AOG._node_name(node), label=FGA.algorithm_label(algorithm),
            config=gpi2_node_configuration(node, gpi2_parameter_bindings(contract, bindings)))
    end
    links = map(link -> gpi2_endpoint(link.source) => gpi2_endpoint(link.destination),
        definition.links)
    inputs = NamedTuple{map(AOG._boundary_name, definition.inputs)}(
        map(input -> gpi2_endpoint(input.destination), definition.inputs))
    outputs = NamedTuple{map(AOG._boundary_name, definition.outputs)}(
        map(output -> gpi2_endpoint(output.source), definition.outputs))
    return (; document=(; nodes, links, inputs, outputs), algorithms=Tuple(unique(algorithms)))
end

struct PreparedGPI2HIL{G,I,R,C,O,P,X}
    graph::G
    inputs::I
    replay_inputs::R
    active_commands::C
    command_buffer::C
    initial_commands::C
    outputs::O
    published_outputs::P
    readback_context::X
    exposure_ns::Int
    state::AOG.GraphHILBoundaryState
end

prepare_gpi2_execution(graph, inputs, commands, target) =
    (prepare_execution(graph, target), inputs, nothing, nothing)

function prepare_gpi2_execution(checked, inputs, commands, target::Union{
        B.AcceleratorComputeDevice{B.CUDABackend},
        B.AcceleratorComputeDevice{B.AMDGPUBackend}})
    if !hasmethod(FG.prepare_captured_graph, Tuple{typeof(checked),Any}, (:readback,))
        return prepare_execution(checked, target), inputs, nothing, nothing
    end
    readback = (:frame,)
    graph = prepare_execution(checked, target; readback)
    replay_inputs = gpi2_replay_inputs(graph, inputs, commands, target)
    # Bind diagnostic reads to the backend's prepared context where available.
    context = FG._with_captured_context(graph.context) do
        B._current_device_execution_context(graph.device_outputs.frame)
    end
    return graph, replay_inputs, readback, context
end

gpi2_replay_inputs(graph, inputs, commands, target) = inputs

function gpi2_replay_inputs(graph, inputs, commands,
        ::B.AcceleratorComputeDevice{B.CUDABackend})
    if haskey(inputs, :pupil_amplitude) && !haskey(commands, :pupil_amplitude)
        amplitude = graph.device_inputs.pupil_amplitude
        FG._with_captured_context(graph.context) do
            try
                FG._copy_to_captured!(graph.context, amplitude, inputs.pupil_amplitude)
                FG._synchronize_captured_graph!(graph.context)
            catch
                FG._drain_captured_storage!(graph.context, graph, inputs)
                rethrow()
            end
        end
        # Supplying the captured input itself leaves its fixed storage resident.
        return merge(inputs, (; pupil_amplitude=amplitude))
    end
    return inputs
end

function O.prepare_filtergraphs_gpi2_hil(definition::AOG.AlgorithmGraphDefinition;
        command_input::Tuple, target=B.HostComputeDevice(), exposure_ns=nothing)
    _, detector, _ = pwfs_camera_nodes(definition)
    duration = round(Int, Float64(detector.config.exposure_duration_s)*1e9)
    exposure_ns === nothing || exposure_ns == duration ||
        throw(ArgumentError("the HIL exposure does not match the prepared EMCCD exposure"))
    !isempty(command_input) && allunique(command_input) ||
        throw(ArgumentError("GPI2 command names must be nonempty and distinct"))
    inputs = NamedTuple{map(AOG._boundary_name, definition.inputs)}(
        map(input -> Array(input.values), definition.inputs))
    recipe = O.gpi2_plant_filter_graph(definition)
    checked = FG.prepare_graph(recipe.document; algorithms=recipe.algorithms)
    inputs = FG._validate_external_arrays(:input, checked.input_formats, inputs)
    active = NamedTuple{command_input}(map(name -> getproperty(inputs, name), command_input))
    all(values(active)) do command
        eltype(command) === Float32
    end || throw(ArgumentError("GPI2 HIL commands require Float32 arrays"))
    AOG._validate_hil_command(active)
    graph, replay_inputs, readback, context = prepare_gpi2_execution(checked, inputs, active, target)
    outputs = map(FG.output_formats(graph)) do format
        zeros(format.element_type, format.shape)
    end
    published = readback === nothing ? outputs : NamedTuple{readback}(outputs)
    return PreparedGPI2HIL(graph, inputs, replay_inputs, active, map(copy, active),
        map(copy, active), outputs, published, context, duration,
        AOG.GraphHILBoundaryState())
end

AOG.hil_frame_buffer(owner::PreparedGPI2HIL) = owner.outputs.frame
AOG.hil_command_buffer(owner::PreparedGPI2HIL) = owner.command_buffer
AOG.graph_input(owner::PreparedGPI2HIL, name::Symbol) = getproperty(owner.inputs, name)
AOG.graph_output(owner::PreparedGPI2HIL, name::Symbol) = getproperty(owner.outputs, name)

function AOG.graph_output(owner::PreparedGPI2HIL{<:FG.PreparedCapturedGraph}, name::Symbol)
    output = getproperty(owner.outputs, name)
    haskey(owner.published_outputs, name) && return output
    source = getproperty(owner.graph.device_outputs, name)
    return B._read_prepared_device_buffer!(owner.readback_context, output, source)
end

function AOG.hil_boundary_status(owner::PreparedGPI2HIL)
    state = owner.state
    return (; state.frame_sequence, state.active_command_sequence,
        state.command_response_required, state.failed)
end

function run_gpi2_plant!(owner::PreparedGPI2HIL, metadata)
    result = FG.process!(owner.published_outputs, owner.graph, owner.replay_inputs, metadata)
    result isa NamedTuple && all(values(result)) ||
        throw(AOG.AlgorithmGraphError("the GPI2 plant did not complete a frame"))
    return nothing
end

function AOG.step_hil_frame_at!(owner::PreparedGPI2HIL, driver::AOG._ModelTimeDriver)
    state = owner.state
    state.failed && AOG._throw_hil_boundary_failed()
    state.command_response_required && AOG._throw_hil_command_response_required(state.frame_sequence)
    AOG.model_time_sequence(driver) == state.frame_sequence ||
        throw(AOG.AlgorithmGraphError("the model-time driver and HIL boundary frame sequences are not aligned"))
    try
        timestamp = AOG.next_model_timestamp(driver)
        sequence = state.frame_sequence + UInt64(1)
        sample = FGA.SampleMetadata(sequence; timestamp_nanoseconds=AOG.model_nanoseconds(timestamp),
            exposure_duration_nanoseconds=owner.exposure_ns, terminal=true)
        metadata = map(_ -> sample, owner.inputs)
        run_gpi2_plant!(owner, metadata)
        AOG._commit_model_time!(driver)
        state.frame_sequence = sequence
        state.command_response_required = true
        return (; sequence, timestamp)
    catch
        state.failed = true
        rethrow()
    end
end

function AOG.adopt_hil_command!(owner::PreparedGPI2HIL, sequence::UInt64)
    state = owner.state
    state.failed && AOG._throw_hil_boundary_failed()
    AOG._require_hil_command_sequence(state, sequence)
    AOG._validate_hil_command_shape(owner.command_buffer, owner.active_commands)
    AOG._validate_hil_command(owner.command_buffer)
    try
        AOG._restore_hil_host_commands!(owner.active_commands, owner.command_buffer)
    catch
        state.failed = true
        rethrow()
    end
    return AOG._commit_hil_command!(state, sequence)
end

AOG.adopt_hil_command!(::PreparedGPI2HIL, sequence) =
    throw(AOG.AlgorithmGraphError("HIL command sequence must be UInt64, not $(typeof(sequence))"))

function AOG.discard_hil_command!(owner::PreparedGPI2HIL, sequence::UInt64)
    state = owner.state
    state.failed && AOG._throw_hil_boundary_failed()
    AOG._require_hil_command_sequence(state, sequence)
    state.command_response_required = false
    return sequence
end

AOG.discard_hil_command!(::PreparedGPI2HIL, sequence) =
    throw(AOG.AlgorithmGraphError("HIL command sequence must be UInt64, not $(typeof(sequence))"))

function AOG.reset_hil_boundary!(owner::PreparedGPI2HIL)
    state = owner.state
    state.failed = true
    AOG._validate_hil_command_shape(owner.command_buffer, owner.initial_commands)
    FG.reset!(owner.graph)
    AOG._restore_hil_host_commands!(owner.command_buffer, owner.initial_commands)
    AOG._restore_hil_host_commands!(owner.active_commands, owner.initial_commands)
    fill!(AOG.hil_frame_buffer(owner), 0)
    state.frame_sequence = UInt64(0)
    state.active_command_sequence = UInt64(0)
    state.command_response_required = false
    state.failed = false
    return owner
end

function AOG.reset_hil_boundary!(owner::PreparedGPI2HIL, driver::AOG._ModelTimeDriver)
    AOG.reset_hil_boundary!(owner)
    AOG.reset_model_time!(driver)
    return owner
end
