# The caller owns lane one. Parked tasks only retain their signal, never
# an adapter or a reference to the graph's buffers.
mutable struct _GraphJob{N}
    const node::N
end

mutable struct _GraphSignal{J}
    const start::Base.Event
    const done::Base.Event
    job::Union{Nothing,J}
    failure::Union{Nothing,ThreadedNodeError,Base.CapturedException}
end

struct _PreparedThreadedGraphExecution{P<:ThreadedGraphExecution,S,H<:Tuple}
    policy::P
    schedule::S
    helpers::H
end

# Visit already sorted nodes once. A delayed link reads the prior frame and
# therefore contributes no predecessor to the current frame.
function _graph_batches(nodes, links, workers, trace)
    depth = Dict{Symbol,Int}()
    levels = Vector{Int}[]
    for (i, node) in enumerate(nodes)
        name = _node_name(node)
        level = 1
        for link in links
            _node_name(link.destination) === name || continue
            level = max(level, depth[_node_name(link.source)] + 1)
        end
        depth[name] = level
        level > length(levels) && push!(levels, Int[])
        push!(levels[level], i)
    end
    return Tuple(Tuple(_batch_job(nodes[i], trace, i, lane)
        for (lane, i) in enumerate(indices))
        for level in levels for indices in Iterators.partition(level, workers))
end

# Like _GraphJob, give the signal a stable reference. An inline wrapper
# with mixed fields would be boxed at every assignment to signal.job.
mutable struct _BatchTraceJob{J,T}
    const job::J
    const trace::T
    const index::Int
    const lane::Int
end

_batch_job(node, ::Nothing, i, lane) = _GraphJob(node)
_batch_job(node, trace, i, lane) = _BatchTraceJob(_GraphJob(node), trace, i, lane)
_batch_slot(job) = _trace_slot(job.trace, job.index)

function _run_graph_job!(job::_BatchTraceJob)
    return _time_job!(job.job, _batch_slot(job))
end
@inline _time_job!(job, ::Nothing) = _run_graph_job!(job)
@inline function _time_job!(job, slot::_NodeTiming)
    slot.started = time_ns()
    failure = _run_graph_job!(job)
    slot.finished = time_ns()
    slot.failed = !isnothing(failure)
    return failure
end

@noinline function _run_graph_job!(job::_GraphJob)
    try
        _enqueue_node!(job.node)
    catch cause
        return ThreadedNodeError(_node_name(job.node),
            Base.CapturedException(cause, catch_backtrace()))
    end
    return nothing
end

function _serve_graph_jobs!(signal)
    while true
        wait(signal.start)
        try
            signal.failure = _run_graph_job!(something(signal.job))
        catch cause
            # A scheduler interruption must also leave the helper reusable.
            _cancel_graph_job!(something(signal.job))
            signal.failure = Base.CapturedException(cause, catch_backtrace())
        finally
            signal.job = nothing
            notify(signal.done)
        end
    end
end

function _graph_helper(::Type{J}) where {J}
    signal = _GraphSignal{J}(Base.Event(true), Base.Event(), nothing, nothing)
    notify(signal.done)
    task = Threads.@spawn :default _serve_graph_jobs!(signal)
    return (; signal, task)
end

_attach_trace(preparation, trace) = preparation
_attach_trace(preparation::NamedTuple, trace) = (; preparation..., trace)

function _prepare_graph_execution_preparation(::ThreadedGraphExecution, nodes::Tuple,
        links::Tuple, target::HostComputeDevice, context)
    return (; contexts=(context,), node_contexts=_repeat_graph_node_contexts(nodes, context),
        links)
end

function _prepare_graph_execution(execution::ThreadedGraphExecution, nodes::Tuple,
        delayed_links::Tuple, delayed_values::Tuple, context, preparation)
    if execution.scheduling !== :levels
        return _prepare_ready_execution(execution, nodes, preparation.links, preparation.trace)
    end
    batches = _graph_batches(nodes, preparation.links, execution.workers, preparation.trace)
    width = maximum(length, batches)
    helpers = ntuple(width - 1) do i
        jobs = Tuple(typeof(batch[i + 1]) for batch in batches if length(batch) > i)
        _graph_helper(Union{jobs...})
    end
    return _PreparedThreadedGraphExecution(execution, batches, helpers)
end

@inline _graph_execution_policy(execution::_PreparedThreadedGraphExecution) = execution.policy
@inline _captured_graph_node_count(::_PreparedThreadedGraphExecution) = 0

@inline function _preflight_prepared_graph_execution!(execution::_PreparedThreadedGraphExecution,
        nodes::NamedTuple)
    _check_graph_libraries(execution.policy)
end

# done stays set until the next submission. If the parent is interrupted it
# can wait again for all lanes, including lanes it has already joined.
@inline _signal_graph_jobs!(helpers, ::Tuple{}) = nothing
@inline function _signal_graph_jobs!(helpers, jobs)
    signal = first(helpers).signal
    signal.job = first(jobs)
    reset(signal.done)
    notify(signal.start)
    _signal_graph_jobs!(Base.tail(helpers), Base.tail(jobs))
end

@inline _join_graph_jobs!(helpers, ::Tuple{}, failure) = failure
@inline function _join_graph_jobs!(helpers, jobs, failure)
    signal = first(helpers).signal
    wait(signal.done)
    isnothing(failure) && (failure = signal.failure)
    signal.failure = nothing
    return _join_graph_jobs!(Base.tail(helpers), Base.tail(jobs), failure)
end

_cancel_graph_job!(::Union{_GraphJob,_BatchTraceJob}) = nothing
_admit_batch_job!(::_GraphJob) = nothing
_publish_batch_job!(::_GraphJob) = nothing
function _admit_batch_job!(job::_BatchTraceJob)
    slot = _batch_slot(job)
    _ready!(slot)
    _claim!(slot, job.lane)
end
_publish_batch_job!(job::_BatchTraceJob) = _publish!(_batch_slot(job))

function _run_graph_batch!(helpers, batch)
    jobs = Base.tail(batch)
    isempty(jobs) && return _run_graph_job!(first(batch))
    try
        Base.disable_sigint() do
            _signal_graph_jobs!(helpers, jobs)
        end
        failure = _run_graph_job!(first(batch))
        return _join_graph_jobs!(helpers, jobs, failure)
    catch
        Base.disable_sigint() do
            _cancel_graph_job!(first(batch))
            _join_graph_jobs!(helpers, jobs, nothing)
        end
        rethrow()
    end
end

function _execute_graph_schedule!(batches::Tuple, helpers)
    foreach(batches) do batch
        foreach(_admit_batch_job!, batch)
        failure = _run_graph_batch!(helpers, batch)
        isnothing(failure) || throw(failure)
        foreach(_publish_batch_job!, batch)
    end
    return nothing
end

function _enqueue_prepared_graph_execution!(execution::_PreparedThreadedGraphExecution,
        nodes::NamedTuple, delayed_links::Tuple, delayed_values::Tuple, context)
    _execute_graph_schedule!(execution.schedule, execution.helpers)
    _commit_delayed_links!(delayed_links, delayed_values)
    return nothing
end
