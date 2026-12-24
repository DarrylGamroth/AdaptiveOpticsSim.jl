# Each frame owns one fixed slot per node. The coordinator reserves the whole
# frame before waking helpers. Jobs write disjoint slots, and release/claim
# timestamps follow the existing queue lock or batch handoff.
mutable struct _NodeTiming
    ready::UInt64
    claimed::UInt64
    started::UInt64
    finished::UInt64
    published::UInt64
    lane::Int
    failed::Bool
end
_NodeTiming() = _NodeTiming(0, 0, 0, 0, 0, 0, false)

mutable struct _FrameTiming
    submission::UInt64
    start::UInt64
    submitted::UInt64
    wait::UInt64
    synchronized::UInt64
    published::UInt64
    device_ns::Union{Nothing,UInt64}
    failed::Bool
end
_FrameTiming() = _FrameTiming(0, 0, 0, 0, 0, 0, nothing, false)

mutable struct _GraphTrace{E}
    const frames::FixedSizeVectorDefault{_FrameTiming}
    const nodes::FixedSizeVectorDefault{_NodeTiming}
    const width::Int
    const events::E
    used::Int
    dropped::Int
    offset::Int
    input_copies::UInt64
    input_bytes::UInt64
end

# Backends opt in to frame-level event timing on the graph's actual stream.
_trace_events(context) = nothing
_trace_marker!(::Nothing, index) = nothing
_trace_elapsed(::Nothing) = nothing

_trace_width(::HostComputeDevice, ::Union{StreamGraphExecution,ThreadedGraphExecution}, nodes) =
    length(nodes)
_trace_width(target, execution, nodes) = 0

function _prepare_trace(capacity, target, context, nodes, execution)
    iszero(capacity) && return nothing
    width = _trace_width(target, execution, nodes)
    slots = Base.Checked.checked_mul(capacity, width)
    frames = FixedSizeVectorDefault([_FrameTiming() for _ in 1:capacity])
    stamps = FixedSizeVectorDefault([_NodeTiming() for _ in 1:slots])
    return _GraphTrace(frames, stamps, width, _trace_events(context),
        0, 0, -1, UInt64(0), UInt64(0))
end

_trace_begin!(::Nothing, id) = nothing
function _trace_begin!(trace, id)
    if trace.used == length(trace.frames)
        trace.offset = -1
        trace.dropped += trace.dropped < typemax(Int)
        return nothing
    end
    trace.offset = trace.used * trace.width
    trace.used += 1
    frame = trace.frames[trace.used]
    frame.submission = id
    frame.start = time_ns()
    return nothing
end

_trace_copy!(::Nothing, data) = nothing
function _trace_copy!(trace, data)
    trace.input_copies += UInt64(1)
    trace.input_bytes += UInt64(sizeof(data))
    return nothing
end

_trace_device!(::Nothing, index) = nothing
function _trace_device!(trace, index)
    trace.offset >= 0 && _trace_marker!(trace.events, index)
    return nothing
end
_trace_submitted!(::Nothing) = nothing
function _trace_submitted!(trace)
    trace.offset >= 0 && (trace.frames[trace.used].submitted = time_ns())
    return nothing
end
_trace_wait!(::Nothing) = nothing
function _trace_wait!(trace)
    trace.offset >= 0 && (trace.frames[trace.used].wait = time_ns())
    return nothing
end
_trace_synchronized!(::Nothing) = nothing
function _trace_synchronized!(trace)
    if trace.offset >= 0
        frame = trace.frames[trace.used]
        frame.synchronized = time_ns()
        frame.device_ns = _trace_elapsed(trace.events)
    end
    return nothing
end
_trace_end!(::Nothing, failed) = nothing
function _trace_end!(trace, failed)
    trace.offset >= 0 || return nothing
    frame = trace.frames[trace.used]
    frame.failed = failed
    frame.published = time_ns()
    return nothing
end

@inline _trace_slot(::Nothing, i) = nothing
@inline _trace_slot(t, i) = t.offset < 0 ? nothing : t.nodes[t.offset + i]
@inline _ready!(::Nothing) = nothing
@inline _ready!(s::_NodeTiming) = (s.ready = time_ns())
@inline _claim!(::Nothing, lane) = nothing
@inline function _claim!(s::_NodeTiming, lane)
    s.lane = lane
    s.claimed = time_ns()
end
@inline _publish!(::Nothing) = nothing
@inline _publish!(s::_NodeTiming) = (s.published = time_ns())

# A direct CPU stream admits one job at a time. For device and grouped
# execution report only the frame. Host submission is not kernel duration.
@inline _trace_stream!(::Tuple{}, trace, i) = nothing
@inline function _trace_stream!(nodes::Tuple, trace, i)
    slot = _trace_slot(trace, i)
    if isnothing(slot)
        _enqueue_nodes!(nodes)
        return nothing
    end
    _ready!(slot)
    _claim!(slot, 1)
    slot.started = time_ns()
    try
        _enqueue_node!(first(nodes))
    catch
        slot.failed = true
        rethrow()
    finally
        slot.finished = time_ns()
    end
    _publish!(slot)
    _trace_stream!(Base.tail(nodes), trace, i + 1)
    return nothing
end

@inline function _trace_enqueue!(graph, nodes, trace, execution)
    _enqueue_prepared_graph_execution!(execution, nodes, graph.delayed_links,
        graph.state.delayed_values, graph.context)
end
