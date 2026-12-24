# Everything below is a cold snapshot of an idle graph. Never return bindings,
# scheduler locks, capture handles or owners to a diagnostics consumer.
function _edge_report(graph, edge, delayed, bytes)
    src, dst = edge.source, edge.destination
    output = graph.nodes[_node_name(src)].outputs[_port_name(src)]
    return (; source=_node_name(src), output=_port_name(src),
        destination=_node_name(dst), input=_port_name(dst), delayed,
        bytes, deferred=output isa AbstractDeferredOutput, copied_bytes=delayed ? bytes : 0)
end

function _graph_edges(graph)
    (; direct, delayed, payload) = graph.connections
    return map((direct..., delayed...), Tuple(eachindex(payload)), payload) do edge, i, bytes
        _edge_report(graph, edge, i > length(direct), bytes)
    end
end

function _critical_path(names, deps, costs)
    ranks = _graph_ranks(deps, costs)
    path = Symbol[]
    i = argmax(i -> ranks[i], deps.roots)
    while true
        push!(path, names[i])
        successors = deps.offsets[i]:(deps.offsets[i + 1] - 1)
        isempty(successors) && break
        i = deps.successors[argmax(k -> ranks[deps.successors[k]], successors)]
    end
    return (; path=Tuple(path), ranks=NamedTuple{names}(Tuple(ranks)))
end

_policy_name(::StreamGraphExecution) = :stream
_policy_name(::CapturedGraphExecution) = :captured
_policy_name(::GroupedStreamGraphExecution) = :grouped
_policy_name(p::ThreadedGraphExecution) = p.scheduling
_policy_groups(policy) = ()
_policy_groups(p::GroupedStreamGraphExecution) = map(_graph_execution_group_names, p.groups)
_profile_times(policy) = nothing
_profile_times(p::ThreadedGraphExecution{<:_GraphCostProfile}) = p.profile.node_ns
_graph_lanes(execution) = 1
_graph_lanes(execution::_PreparedThreadedGraphExecution) = 1 + length(execution.helpers)
_graph_lanes(execution::_PreparedGroupedStreamGraphExecution) = length(execution.contexts)

"""
    graph_execution_report(graph)

Inspect an idle prepared graph without executing it. Return direct and delayed
connections, prepared order, depth, lane count, bound CPU budget, graph storage,
capture requirements, owner capability and one critical path. Ranks use the frozen median nanoseconds
when available, otherwise unit node costs. The parallelism bound ignores
worker limits. Edge bytes are logical payload per successful frame. Direct
edges share storage. Julia-reachable bytes exclude native and device allocations.
"""
function graph_execution_report(graph::PreparedAlgorithmGraph)
    graph_step_pending(graph) && throw(ArgumentError("complete the pending graph step"))
    policy = graph_execution_policy(graph)
    choice = _graph_allocation(policy)
    names = keys(graph.nodes)
    nodes = values(graph.nodes)
    deps, bound, depth = _graph_topology(nodes, graph.connections.direct)
    times = _profile_times(policy)
    costs = isnothing(times) ? ntuple(_ -> UInt64(1), length(names)) : values(times)
    critical = _critical_path(names, deps, costs)
    capture = map(n -> graph_node_capture_capability(n.owner) === GraphNodeCaptureSafe(),
        graph.nodes)
    return (; name=graph.name, target=graph.target, policy=_policy_name(policy),
        captured_nodes=captured_graph_node_count(graph), graph.connections.capture_required,
        groups=_policy_groups(policy),
        order=names, depth=NamedTuple{names}(Tuple(depth)), edges=_graph_edges(graph), capture,
        parallelism_bound=bound, lanes=_graph_lanes(graph.execution),
        budget=isnothing(choice) ? nothing : choice.budget,
        max_graph_bytes=isnothing(choice) ? nothing : choice.max_graph_bytes,
        retained_bytes=Base.summarysize(graph), node_ns=times,
        rank_unit=isnothing(times) ? :nodes : :ns, critical_path=critical.path,
        critical.ranks)
end

function _node_record(t, i, j, name)
    s = t.nodes[(i - 1) * t.width + j]
    return (; name, s.lane, s.ready, s.claimed, s.started, s.finished, s.published, s.failed)
end

"""
    graph_trace(graph; model_ns=nothing)

Copy retained submission and completion timestamps (monotonic host ns).
Optional model timestamps must correspond to the retained frames in order.
CPU stream and threaded nodes record admission, claim, start, finish and publication.
Zero marks an unreached stage, including unpublished failed work. Grouped and
device graphs report frame boundaries and optional stream event duration instead.
A full trace drops subsequent frames, counting them without blocking.
Edge totals cover successfully published retained frames. Wait time includes
status enqueue and synchronization. Trace storage counts the Julia slots.
Input counters cover all successful explicit copyto_graph_input! submissions,
including copies outside the retained interval. Internal node copies, physical
bus traffic, native memory and device storage are outside these counts.
Read only while idle. Graph reset preserves the diagnostic history.
"""
function graph_trace(graph::PreparedAlgorithmGraph; model_ns=nothing)
    graph_step_pending(graph) && throw(ArgumentError("complete the pending graph step"))
    t = graph.trace
    isnothing(t) && throw(ArgumentError("prepare with positive trace_frames"))
    isnothing(model_ns) || length(model_ns) == t.used ||
        throw(DimensionMismatch("supply one model timestamp per retained frame"))
    names = keys(graph.nodes)
    frames = map(1:t.used) do i
        f = t.frames[i]
        nodes = [_node_record(t, i, j, names[j]) for j in 1:t.width]
        stamp = isnothing(model_ns) ? nothing : Int64(model_ns[i])
        return (; f.submission, model_ns=stamp, f.start, f.submitted, f.wait,
            f.synchronized, terminal=f.published, f.device_ns, f.failed, nodes)
    end
    completed = count(f -> !f.failed, frames)
    edges = map(_graph_edges(graph)) do edge
        return (; edge..., activations=completed, payload_bytes=completed * edge.bytes,
            committed_copy_bytes=completed * edge.copied_bytes)
    end
    wait_ns = sum(f -> iszero(f.synchronized) ? UInt64(0) : f.synchronized - f.wait,
        frames; init=UInt64(0))
    return (; name=graph.name, capacity=length(t.frames), t.dropped, completed,
        t.input_copies, t.input_bytes, wait_ns, edges,
        trace_bytes=Base.summarysize((t.frames, t.nodes)), frames)
end

"""
    reset_graph_trace!(graph)

Clear trace counters and slots on an idle graph. Scientific state and graph
sequence are unchanged. This is a cold operation.
"""
function reset_graph_trace!(graph::PreparedAlgorithmGraph)
    graph_step_pending(graph) && throw(ArgumentError("complete the pending graph step"))
    t = graph.trace
    isnothing(t) && throw(ArgumentError("prepare with positive trace_frames"))
    for i in eachindex(t.frames)
        t.frames[i] = _FrameTiming()
    end
    for i in eachindex(t.nodes)
        t.nodes[i] = _NodeTiming()
    end
    t.offset = -1
    t.used = t.dropped = 0
    t.input_copies = t.input_bytes = 0
    return graph
end

"""Write an execution report as Graphviz DOT. Dashed edges carry prior state."""
function write_graph_dot(io::IO, report)
    println(io, "digraph G {")
    for (i, name) in enumerate(report.order)
        label = replace(string(name), "\\" => "\\\\", "\"" => "\\\"", "\n" => "\\n")
        println(io, "  n", i, " [label=\"", label, "\\n", report.ranks[name],
            " ", report.rank_unit, "\"];")
    end
    for e in report.edges
        src = findfirst(==(e.source), report.order)
        dst = findfirst(==(e.destination), report.order)
        println(io, "  n", src, " -> n", dst, " [label=\"", e.bytes, " B\", style=",
            e.delayed ? "dashed" : "solid", "];")
    end
    println(io, "}")
    return nothing
end

"""
    graph_timeline(trace)

Build Perfetto-compatible complete events from a graph_trace snapshot.
Serialize the result with a JSON writer outside the measured loop. Durations
are in microseconds relative to the first host submission. Lanes are logical
workers. Device elapsed time, when available, has no common host epoch.
"""
function graph_timeline(trace)
    origin = isempty(trace.frames) ? UInt64(0) : first(trace.frames).start
    function span(name, lane, start, stop, f, node=nothing)
        args = (; f.submission, f.model_ns, f.device_ns,
            failed=isnothing(node) ? f.failed : node.failed,
            queued_ns=isnothing(node) ? UInt64(0) : node.claimed - node.ready,
            dispatch_ns=isnothing(node) ? UInt64(0) : node.started - node.claimed,
            publish_ns=isnothing(node) || iszero(node.published) ? UInt64(0) :
                node.published - node.finished)
        return (; name, ph="X", pid=1, tid=lane, ts=(start - origin) / 1e3,
            dur=(stop - start) / 1e3, args)
    end
    events = [span(string(trace.name), 0, f.start, f.terminal, f) for f in trace.frames]
    for f in trace.frames
        iszero(f.synchronized) && continue
        push!(events, span("completion wait", 0, f.wait, f.synchronized, f))
    end
    for f in trace.frames, node in f.nodes
        iszero(node.finished) && continue
        push!(events, span(string(node.name), node.lane, node.started, node.finished, f, node))
    end
    return (; traceEvents=events)
end
