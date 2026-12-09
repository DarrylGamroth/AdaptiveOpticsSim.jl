# AOS retains its surrounding schedule and binds the Algorithms to its ports.
struct FilterGraphsCameraNode{N} end

function replace_camera_nodes(definition, names)
    nodes = map(definition.nodes) do original
        name = AOG._node_name(original)
        name in names || return original
        return AOG.algorithm_node(name, FilterGraphsCameraNode{AOG._node_type(original)}, original)
    end
    return AOG.algorithm_graph(nodes; definition.name, definition.inputs, definition.outputs,
        definition.links, definition.delayed_links, definition.parameters)
end

function AOG.graph_node_ports(::Type{FilterGraphsCameraNode{N}}, definition::AOG.AlgorithmNodeDefinition) where {N}
    return AOG.graph_node_ports(N, definition.config)
end

struct BoundCameraAlgorithm{P,I,O}
    algorithm::P
    input::I
    output::O
end

function AOG.prepare_graph_node(::Type{FilterGraphsCameraNode{N}}, definition::AOG.AlgorithmNodeDefinition,
        ::NamedTuple{()}, inputs::NamedTuple, outputs::NamedTuple,
        ::NamedTuple{()}, ::B.HostComputeDevice) where {N}
    input, output = only(inputs), only(outputs)
    algorithm = prepare_cpu_camera_algorithm(N, definition, input, output)
    return BoundCameraAlgorithm(algorithm, input, output)
end

# AOS admits the routes and allocates their arrays before preparing the nodes.
# The ordinary FilterGraphs CPU API can receive different arrays on each call.
function prepare_cpu_camera_algorithm(::Type{AOG.ShackHartmannRateNode{Float32}}, definition, input, output)
    return prepare_bound_camera_algorithm(ShackHartmannRateF32, definition,
        prepare_host_shack_hartmann(definition, input, output))
end

function prepare_cpu_camera_algorithm(::Type{AOG.DetectorFrameLayoutNode}, definition, input, output)
    return FGA.prepare_algorithm(DetectorFrameLayoutF32, DetectorFrameLayoutConfiguration(definition))
end

function prepare_bound_camera_algorithm(declaration, definition, prepared)
    ports = AOG.graph_node_ports(AOG._node_type(definition), definition.config)
    formats = map(port -> camera_algorithm_format(port.format), ports)
    return FGA.PreparedAlgorithm(declaration, prepared.plan, prepared.workspace, formats)
end

camera_algorithm_format(format::AOG._GraphPortFormat{T}) where {T} =
    FGA.AlgorithmFormat(T, format.shape, format.schema)

captured_camera_algorithm(::Type{AOG.ShackHartmannRateNode{Float32}}) = prepare_captured_shack_hartmann
captured_camera_algorithm(::Type{AOG.DetectorFrameLayoutNode}) = prepare_captured_detector_frame_layout

function AOG.prepare_graph_node(::Type{FilterGraphsCameraNode{N}}, definition::AOG.AlgorithmNodeDefinition,
        ::NamedTuple{()}, inputs::NamedTuple, outputs::NamedTuple,
        ::NamedTuple{()}, ::B.AcceleratorComputeDevice) where {N}
    return captured_camera_algorithm(N)(definition, only(inputs), only(outputs))
end

function AOG.step_graph_node!(node::BoundCameraAlgorithm)
    FGA.process!(node.output, node.algorithm, node.input)
    return nothing
end

AOG.reset_graph_node!(node::BoundCameraAlgorithm) = FGA.reset!(node.algorithm)

const CapturedCameraAlgorithm = Union{
    CapturedShackHartmannRate,CapturedCMOS,CapturedDetectorFrameLayout,
}
AOG.graph_node_capture_capability(::CapturedCameraAlgorithm) = AOG.GraphNodeCaptureSafe()
AOG.enqueue_captured_graph_node!(node::CapturedCameraAlgorithm) = FGA.enqueue!(node)
AOG.step_graph_node!(node::CapturedCameraAlgorithm) = AOG.step_graph_node!(node.owner)
AOG.reset_graph_node!(node::CapturedCameraAlgorithm) = FGA.reset!(node)

function camera_source(definition, node, port)
    destination = AOG.AlgorithmPortReference(node, port)
    sources = filter(link -> link.destination == destination, definition.links)
    length(sources) == 1 ||
        throw(ArgumentError("camera requires one direct link into $node:$port"))
    return only(sources).source
end

function camera_node(definition, name)
    matches = filter(node -> AOG._node_name(node) === name, definition.nodes)
    length(matches) == 1 || throw(ArgumentError("camera has no node named $name"))
    return only(matches)
end

function camera_chain_nodes(definition, frame_output::Symbol)
    outputs = filter(output -> AOG._boundary_name(output) === frame_output, definition.outputs)
    length(outputs) == 1 || throw(ArgumentError("camera requires a raw frame output named $frame_output"))
    frame = only(outputs).source
    layout = camera_node(definition, AOG._node_name(frame))
    detector_frame = camera_source(definition, AOG._node_name(layout), :detector_frame)
    detector = camera_node(definition, AOG._node_name(detector_frame))
    photon_rate = camera_source(definition, AOG._node_name(detector), :photon_rate)
    optics = camera_node(definition, AOG._node_name(photon_rate))
    map(AOG._port_name, (photon_rate, detector_frame, frame)) == (:photon_rate, :frame, :frame) ||
        throw(ArgumentError("camera requires optical photon rate, a detector frame, and raw frame layout"))
    names = map(AOG._node_name, (optics, detector, layout))
    length(unique(names)) == 3 ||
        throw(ArgumentError("camera requires distinct optics, detector, and layout nodes"))
    return optics, detector, layout
end

function camera_description(nodes, algorithms)
    names = map(AOG._node_name, nodes)
    optics, detector, layout = names
    declarations = map(nodes, names, algorithms) do original, name, algorithm
        (; name, label=FGA.algorithm_label(algorithm), config=(; definition=original))
    end
    document = (; nodes=declarations, inputs=(; opd="$optics:opd"),
        links=("$optics:photon_rate" => "$detector:photon_rate",
            "$detector:frame" => "$layout:detector_frame"),
        outputs=(; frame="$layout:frame"))
    return (; document, algorithms)
end
