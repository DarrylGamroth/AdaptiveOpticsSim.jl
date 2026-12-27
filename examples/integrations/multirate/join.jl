# Only the submitting task can retire this ticket. The callback owns disjoint
# outputs, reads completed inputs, and returns with its own work joined.
# If both branches throw, the wait error takes precedence. Its stream must
# be recovered before storage can be reused. Both graphs keep their own flags.
function with_pending_step!(independent!::F, graph, prefix=nothing) where {F}
    ticket = submit_branch!(prefix, graph)
    try
        independent!()
    finally
        wait_graph_step!(ticket)
    end
    return nothing
end

submit_branch!(::Nothing, graph) = step_graph_async!(graph)
function submit_branch!(prefix::F, graph) where {F}
    return AlgorithmGraphs.GraphCore._step_graph_with_prefix_async!(prefix, graph)
end

# One producer and one consumer. The frame owner retires both streams
# before recording a new generation. The producer alone records the event.
struct StreamHandoff{P,C,E}
    producer::P
    consumer::C
    ready::E
end

function StreamHandoff(producer, consumer)
    compute_device(producer) == compute_device(consumer) ||
        throw(ArgumentError("a handoff needs one exact device"))
    event = Backends._with_prepared_device_execution_context(producer) do
        Backends._prepare_device_execution_event(producer)
    end
    return StreamHandoff(producer, consumer, event)
end

signal_ready!(h) = Backends._record_prepared_device_execution_event!(h.ready, h.producer)
await_ready!(h) = Backends._wait_prepared_device_execution_event!(h.ready, h.consumer)
