struct _GraphPortFormat{T,N}
    shape::NTuple{N,Int}
    schema::String
    layout::Symbol
end

struct _GraphPortContract{Name,Direction,Role,Format<:_GraphPortFormat}
    format::Format
end

@inline _port_name(::_GraphPortContract{Name}) where {Name} = Name
@inline _port_direction(
    ::_GraphPortContract{Name,Direction},
) where {Name,Direction} = Direction
@inline _port_role(
    ::_GraphPortContract{Name,Direction,Role},
) where {Name,Direction,Role} = Role

"""
    graph_port_contract(name, direction, role, T, shape, schema, layout)

Construct one validated graph-side port contract for a graph-node adapter.
`direction` is `:input` or `:output`; `role` is `:data` or `:parameter`; the
portable allocator currently admits `:column_major` layout.
"""
function graph_port_contract(
    name::Symbol,
    direction::Symbol,
    role::Symbol,
    ::Type{T},
    shape::NTuple{N,<:Integer},
    schema::AbstractString,
    layout::Symbol,
) where {T,N}
    _require_graph_name(name, "algorithm port")
    isconcretetype(T) && isbitstype(T) || throw(AlgorithmGraphError(
        "algorithm port $name element type $T must be concrete and isbits",
    ))
    direction in (:input, :output) || throw(AlgorithmGraphError(
        "algorithm port $name has unsupported direction $direction",
    ))
    role in (:data, :parameter) || throw(AlgorithmGraphError(
        "algorithm port $name has unsupported role $role",
    ))
    direction === :output && role === :parameter &&
        throw(AlgorithmGraphError("sparse parameter $name must be an input"))
    isempty(schema) && throw(AlgorithmGraphError(
        "algorithm port $name scientific schema must not be empty",
    ))
    converted = ntuple(Val(N)) do index
        dimension = shape[index]
        dimension isa Bool && throw(AlgorithmGraphError(
            "algorithm port $name dimensions must be integers, not Bool",
        ))
        zero(dimension) < dimension <= typemax(Int) || throw(
            AlgorithmGraphError(
                "algorithm port $name dimensions must be positive and fit " *
                "the host index range",
            ),
        )
        return Int(dimension)
    end
    format = _GraphPortFormat{T,N}(converted, String(schema), layout)
    return _GraphPortContract{name,direction,role,typeof(format)}(format)
end

@inline _validate_port_contract(::_GraphPortContract) = nothing
@inline _validate_port_contract(value) = throw(AlgorithmGraphError(
    "graph-node adapters must return graph port contracts, not $(typeof(value))",
))

@inline _port_names(::Tuple{}) = ()
@inline _port_names(ports::Tuple) =
    (_port_name(first(ports)), _port_names(Base.tail(ports))...)

function _named_tuple(names::Tuple, values::Tuple, role::AbstractString)
    length(names) == length(values) || throw(AlgorithmGraphError(
        "$role name and value counts differ",
    ))
    _require_unique_names(names, role)
    return NamedTuple{names}(values)
end

"""
    graph_node_ports(Node, config)

Return the fixed tuple of graph-side port contracts for one graph-node type and
construction configuration. Port contracts must not depend on initial or live
props.
"""
function graph_node_ports(::Type{Node}, config) where {Node}
    throw(AlgorithmGraphError(
        "no AlgorithmGraphs port adapter is loaded for node type $Node",
    ))
end

"""
    prepare_graph_node(Node, config, props, inputs, outputs, parameters, target)

Prepare one exact single-writer node owner after all graph storage, connections,
and startup sparse parameters have been admitted. The returned owner binds its
run-immutable plan, persistent state, replaceable workspace, and exact named
buffers without changing their identities.
"""
function prepare_graph_node(
    ::Type{Node},
    config,
    props,
    inputs::NamedTuple,
    outputs::NamedTuple,
    parameters::NamedTuple,
    target,
) where {Node}
    throw(AlgorithmGraphError(
        "no AlgorithmGraphs preparation adapter is loaded for node type $Node",
    ))
end

"""
    step_graph_node!(owner)

Execute one prepared graph-node owner against the exact buffers retained during
preparation. Implementations must perform bounded repeated-path work and must
not replace their input, output, parameter, state, or workspace storage.
"""
function step_graph_node!(owner)
    throw(AlgorithmGraphError(
        "the AlgorithmGraphs adapter for $(typeof(owner)) does not implement stepping",
    ))
end

"""
    enqueue_graph_node!(owner)

Submit one prepared graph-node owner without adding a graph-boundary
completion wait. The default calls [`step_graph_node!`](@ref), so adapters need
no second implementation unless they can safely preserve same-context ordering
while deferring a narrower completion boundary.
"""
@inline function enqueue_graph_node!(owner)
    step_graph_node!(owner)
    return nothing
end

"""
    enqueue_captured_graph_node!(owner)

Submit the fixed-address device operation recorded for one capture-safe graph
node. The default reuses [`enqueue_graph_node!`](@ref). Stateful adapters may
specialize this seam when ordinary stream submission also performs host-side
publication that native command-graph replay cannot repeat.
"""
@inline function enqueue_captured_graph_node!(owner)
    enqueue_graph_node!(owner)
    return nothing
end

@inline _preflight_captured_graph_node!(owner) = nothing
# Submit any status transfers on the replay stream before graph completion.
@inline _enqueue_captured_graph_node_status!(owner, context) = nothing
@inline _complete_captured_graph_node!(owner) = nothing

"""
    reset_graph_node!(owner)

Reset one prepared graph-node owner at a serialized graph boundary.
"""
function reset_graph_node!(owner)
    throw(AlgorithmGraphError(
        "the AlgorithmGraphs adapter for $(typeof(owner)) does not implement reset",
    ))
end

"""
    graph_node_capture_capability(owner)

Return `GraphNodeCaptureSafe()` only when `enqueue_graph_node!` submits a
fixed-address, replay-equivalent accelerator command sequence without host
scientific-state mutation, device synchronization, device-result queries,
dynamic execution-storage allocation, or pointer replacement, and when reset
preserves those addresses. Julia compilation, backend recording, and native
graph instantiation are cold preparation work and may allocate; replay must
execute only the retained native graph and its bounded completion hooks. The
conservative default is `GraphNodeCaptureUnsupported()`.
"""
@inline graph_node_capture_capability(owner) =
    GraphNodeCaptureUnsupported()

# Physical compatibility can depend on the scientific products and link timing.
_validate_link_binding(link, source, source_port, destination, destination_port) = nothing

# Numerical extensions can select work from the complete graph output contract
# before the native execution schedule or capture is prepared.
_prepare_output_nodes(nodes, definition, execution) = nodes

_requires_graph_capture(::Type, ::AbstractComputeDevice) = false
