@inline function _trace_enqueue!(graph, nodes, trace::_GraphTrace,
        execution::_PreparedStreamGraphExecution)
    if iszero(trace.width) || trace.offset < 0
        _enqueue_nodes!(values(nodes))
    else
        # A composed prefix, if present, already ran on its owner's path.
        _trace_stream!(values(nodes), trace, length(graph.nodes) - length(nodes) + 1)
    end
    _commit_delayed_links!(graph.delayed_links, graph.state.delayed_values)
    return nothing
end

@inline function _enqueue_node!(node::PreparedGraphNode)
    enqueue_graph_node!(node.owner)
    return nothing
end

@inline _enqueue_nodes!(::Tuple{}) = nothing
@inline function _enqueue_nodes!(nodes::Tuple)
    _enqueue_node!(first(nodes))
    _enqueue_nodes!(Base.tail(nodes))
    return nothing
end

@inline _commit_delayed_links!(::Tuple{}, ::Tuple{}) = nothing
@inline function _commit_delayed_links!(links::Tuple, state_values::Tuple)
    link = first(links)
    _copy_graph_buffer!(first(state_values), link.source)
    _commit_delayed_links!(Base.tail(links), Base.tail(state_values))
    return nothing
end

@inline _reset_delayed_links!(::Tuple{}, ::Tuple{}) = nothing
@inline function _reset_delayed_links!(links::Tuple, state_values::Tuple)
    link = first(links)
    _copy_graph_buffer!(first(state_values), link.initial)
    _reset_delayed_links!(Base.tail(links), Base.tail(state_values))
    return nothing
end

@inline _reset_nodes!(::Tuple{}) = nothing
@inline function _reset_nodes!(nodes::Tuple)
    reset_graph_node!(first(nodes).owner)
    _reset_nodes!(Base.tail(nodes))
    return nothing
end

"""
    GraphStepTicket

Single-use completion ticket for one submitted graph frame. The ticket retains
the exact prepared graph whose stream and mutable execution storage remain in
flight. Call [`wait_graph_step!`](@ref) before reading graph outputs, mutating
graph inputs, resetting the graph, or submitting another frame.
"""
struct GraphStepTicket{Graph<:PreparedAlgorithmGraph}
    graph::Graph
    submission_id::UInt64
end

"""Return the number of graph steps committed since preparation or reset."""
@inline graph_step_sequence(graph::PreparedAlgorithmGraph) =
    graph.state.step_sequence

"""Return whether one submitted graph frame still owns the execution storage."""
@inline graph_step_pending(graph::PreparedAlgorithmGraph) = graph.state.pending

"""Return whether a node failure has stopped this graph run."""
@inline graph_failed(graph::PreparedAlgorithmGraph) = graph.state.failed

@noinline function _throw_graph_step_pending(submission_id::UInt64)
    throw(AlgorithmGraphError(
        "algorithm graph submission $submission_id is still pending; wait for its " *
        "completion ticket before reuse",
    ))
end

@noinline function _throw_stale_graph_step_ticket(submission_id::UInt64)
    throw(AlgorithmGraphError(
        "algorithm graph completion ticket $submission_id is no longer pending",
    ))
end

"""
    copyto_graph_input!(graph::PreparedAlgorithmGraph, name::Symbol, source::AbstractArray) -> graph

Copy values into an existing prepared input under the graph's exact device
execution context. Shape and element type must match exactly. This operation
preserves the input binding, physical units and schema; it does not convert or
reinterpret a quantity, change topology, advance model time or submit a frame.

The graph must have no pending frame and must not be failed. Its single writer
must serialize copying with stepping, reset and other input mutations. Source
production must be complete before this call; retain the source unchanged until
subsequent graph completion, because device copying may be asynchronous. Copies
and subsequent graph work share the prepared context's stream ordering. Caller
device/context selections are restored before return.

Validation failures leave the graph healthy and unchanged. A copying or device
error stops the graph until `reset_graph!`; partial input copies are not rolled
back. Reset does not restore caller-owned external input values.
"""
function copyto_graph_input!(graph::PreparedAlgorithmGraph, name::Symbol, source::AbstractArray)
    state = graph.state
    state.failed && throw(AlgorithmGraphError(
        "the algorithm graph is stopped after a failed step; reset it before reuse",
    ))
    state.pending && _throw_graph_step_pending(state.submission_id)
    destination = graph_input(graph, name)
    size(destination) == size(source) || throw(AlgorithmGraphError(
        "prepared graph input $name shape differs from source",
    ))
    eltype(destination) === eltype(source) || throw(AlgorithmGraphError(
        "prepared graph input $name element type differs from source",
    ))
    try
        _with_prepared_device_execution_context(graph.context) do
            copyto!(destination, source)
            _trace_copy!(graph.trace, destination)
        end
    catch
        state.failed = true
        _drain_failed_graph_submission!(graph)
        rethrow()
    end
    return graph
end

function _drain_failed_graph_submission!(graph::PreparedAlgorithmGraph)
    try
        _with_prepared_device_execution_context(graph.context) do
            _drain_graph_contexts!(
                graph.execution,
                graph.context,
            )
        end
    catch
        # Preserve the submission exception. The graph remains fail-stop, so
        # reset is the only legal next mutation and performs another context
        # synchronization before changing execution storage.
    end
    return nothing
end

"""
    step_graph_async!(graph) -> GraphStepTicket

Submit one complete graph frame in prepared dependency order without synchronizing the
prepared device context at the graph boundary. Submission has bounded capacity
one because the frame owns the graph's outputs, delayed-link storage, node
state/workspaces, and RNG state until its ticket is consumed.

Some node implementations may contain a required host or backend completion
boundary and therefore block during submission. The API promises deferred
graph-boundary completion, not that every admitted node is nonblocking.
"""
function step_graph_async!(graph::PreparedAlgorithmGraph)
    _submit_graph_step!(graph)
    return GraphStepTicket(graph, graph.state.submission_id)
end

# Application-owned work on the retained stream must participate in the
# same reservation, failure drain and ticket lifetime as the complete frame.
# The prefix never replaces a node or publishes an intermediate graph output.
function _step_graph_with_prefix_async!(enqueue!::F, graph::PreparedAlgorithmGraph) where {F}
    _submit_graph_step!(graph, graph.nodes, enqueue!)
    return GraphStepTicket(graph, graph.state.submission_id)
end

_submit_graph_step!(graph::PreparedAlgorithmGraph) =
    _submit_graph_step!(graph, graph.nodes, Returns(nothing))

function _check_graph_submission(state)
    state.failed && throw(AlgorithmGraphError(
        "the algorithm graph is stopped after a failed step; reset it before reuse",
    ))
    state.pending && _throw_graph_step_pending(state.submission_id)
    state.submission_id == typemax(UInt64) && throw(AlgorithmGraphError(
        "algorithm graph submission identifier is exhausted",
    ))
    return nothing
end

function _reserve_graph_step!(state)
    state.submission_id += UInt64(1)
    state.pending = true
    return nothing
end

# A composed caller may supply an already-validated first node's enqueue
# operation and leave the remaining nodes on the ordinary submission path.
function _submit_graph_step!(graph::PreparedAlgorithmGraph, nodes::NamedTuple,
        enqueue_first!::F) where {F}
    state = graph.state
    _check_graph_submission(state)
    _reserve_graph_step!(state)
    try
        _trace_begin!(graph.trace, state.submission_id)
        _preflight_prepared_graph_execution!(graph.execution, nodes)
        _with_prepared_device_execution_context(graph.context) do
            _trace_device!(graph.trace, 1)
            enqueue_first!(graph.execution, graph.nodes)
            _trace_enqueue!(graph, nodes, graph.trace, graph.execution)
            _trace_device!(graph.trace, 2)
            _trace_submitted!(graph.trace)
        end
    catch
        state.failed = true
        _drain_failed_graph_submission!(graph)
        _trace_end!(graph.trace, true)
        state.pending = false
        rethrow()
    end
    return nothing
end

"""
    wait_graph_step!(ticket) -> graph

Wait for the exact submitted frame, publish its sequence, and release the
graph's mutable execution storage. A ticket is single-use. An asynchronous
device failure makes the graph fail-stop until [`reset_graph!`](@ref).
"""
function wait_graph_step!(ticket::GraphStepTicket)
    return _wait_graph_step!(ticket, nothing)
end

# Composed owners may finish publication into their exact borrowed buffers
# before the graph sequence commits. Publication shares the graph's existing
# failure boundary; it cannot leave an advanced, healthy graph after failure.
function _wait_graph_step!(ticket::GraphStepTicket, complete)
    _complete_graph_step!(ticket.graph, ticket.submission_id, complete)
    return ticket.graph
end

function _complete_graph_step!(graph::PreparedAlgorithmGraph, submission_id::UInt64, complete)
    state = graph.state
    state.pending || _throw_stale_graph_step_ticket(submission_id)
    state.submission_id == submission_id || throw(AlgorithmGraphError(
        "algorithm graph completion ticket $submission_id does not match " *
        "pending submission $(state.submission_id)",
    ))
    return _finish_pending_graph_step!(graph, complete)
end

function _finish_pending_graph_step!(graph::PreparedAlgorithmGraph, complete,
        synchronize::F=_synchronize_graph!) where {F}
    state = graph.state
    try
        _with_prepared_device_execution_context(graph.context) do
            # Status transfers may block on pageable host memory. Keep them
            # on the replay stream and defer them to the completion boundary.
            _trace_wait!(graph.trace)
            _enqueue_prepared_graph_status!(graph.execution, graph.nodes, graph.context)
            synchronize(graph.execution, graph.context)
            _trace_synchronized!(graph.trace)
        end
        _complete_prepared_graph_execution!(graph.execution, graph.nodes)
        complete === nothing || complete()
    catch
        state.failed = true
        _drain_failed_graph_submission!(graph)
        _trace_end!(graph.trace, true)
        state.pending = false
        rethrow()
    end
    _commit_graph_step!(state)
    _trace_end!(graph.trace, false)
    return nothing
end

function _commit_graph_step!(state)
    state.step_sequence += UInt64(1)
    state.pending = false
    return nothing
end

"""
    step_graph!(graph)

Invoke every prepared node once in prepared dependency order. Delayed links and the
step sequence publish only after the execution context reports completion. A
thrown node or device error stops the graph until [`reset_graph!`](@ref). This
synchronous call submits and completes one frame before returning.
"""
function step_graph!(graph::PreparedAlgorithmGraph)
    _step_graph!(graph)
    return graph
end

function _step_graph!(graph::PreparedAlgorithmGraph,
        synchronize::F=_synchronize_graph!) where {F}
    _submit_graph_step!(graph)
    return _finish_pending_graph_step!(graph, nothing, synchronize)
end

"""
    reset_graph!(graph)

Reset every prepared graph node through its adapter, restore all
delayed-link initial values, and clear graph failure and sequence state. The
graph remains failed if any reset operation throws.
"""
function reset_graph!(graph::PreparedAlgorithmGraph)
    state = graph.state
    state.pending && _throw_graph_step_pending(state.submission_id)
    state.failed = true
    _with_prepared_device_execution_context(graph.context) do
        try
            # A prior submission or completion failure may have left backend
            # work outstanding even though no usable ticket remains.
            _synchronize_graph!(
                graph.execution,
                graph.context,
            )
            _reset_prepared_graph_execution!(
                graph.execution,
                graph.nodes,
                graph.delayed_links,
                state.delayed_values,
                graph.context,
            )
        finally
            _drain_graph_contexts!(
                graph.execution,
                graph.context,
            )
        end
    end
    state.step_sequence = UInt64(0)
    state.pending = false
    state.failed = false
    return graph
end
