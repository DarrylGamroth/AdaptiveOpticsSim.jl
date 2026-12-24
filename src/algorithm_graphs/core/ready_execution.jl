# One slot per direct link, including separate ports on the same pair of
# nodes. Delayed links are committed by the submitting caller after the join.
struct _GraphDependencies
    incoming::FixedSizeVectorDefault{Int}
    offsets::FixedSizeVectorDefault{Int}
    successors::FixedSizeVectorDefault{Int}
    roots::FixedSizeVectorDefault{Int}
end

function _graph_dependencies(nodes, links)
    n = length(nodes)
    ordinal = Dict(_node_name(node) => i for (i, node) in enumerate(nodes))
    incoming = zeros(Int, n)
    outgoing = [Int[] for _ in 1:n]
    for edge in links
        i = ordinal[_node_name(edge.source)]
        j = ordinal[_node_name(edge.destination)]
        push!(outgoing[i], j)
        incoming[j] += 1
    end
    offsets = ones(Int, n + 1)
    successors = Int[]
    depth = ones(Int, n)
    # Prepared node order is topological, so all incoming depths are final
    # by the time we visit a node. Order simultaneous releases by this index.
    for i in 1:n
        sort!(outgoing[i])
        append!(successors, outgoing[i])
        offsets[i + 1] = length(successors) + 1
        for j in outgoing[i]
            depth[j] = max(depth[j], depth[i] + 1)
        end
    end
    dependencies = _GraphDependencies(FixedSizeVectorDefault(incoming),
        FixedSizeVectorDefault(offsets), FixedSizeVectorDefault(successors),
        FixedSizeVectorDefault(findall(iszero, incoming)))
    # At most one member of a longest chain can run at any given instant.
    return dependencies, n - maximum(depth) + 1
end

mutable struct _GraphReadyQueue
    const changed::Threads.Condition
    const pending::FixedSizeVectorDefault{Int}
    const ready::FixedSizeVectorDefault{Int}
    head::Int
    tail::Int
    stopped::Bool
    failed_index::Int
    failure::Union{Nothing,ThreadedNodeError}
end

struct _ReadyGraphSchedule{J<:Tuple}
    jobs::J
    dependencies::_GraphDependencies
    queue::_GraphReadyQueue
end

# A lane stays on the same task for the whole submission. Its assignment
# changes under the queue lock, without another task launch per node.
mutable struct _ReadyGraphLane{S}
    const schedule::S
    const first_job::Int
end

function _prepare_ready_execution(policy, nodes, links)
    deps, limit = _graph_dependencies(nodes, links)
    width = min(policy.workers, limit)
    queue = _GraphReadyQueue(Threads.Condition(), FixedSizeVectorDefault(zeros(Int, length(nodes))),
        FixedSizeVectorDefault(zeros(Int, length(nodes))), 1, 0, false, 0, nothing)
    schedule = _ReadyGraphSchedule(map(_GraphJob, nodes), deps, queue)
    lanes = ntuple(width) do i
        _ReadyGraphLane(schedule, i <= length(deps.roots) ? deps.roots[i] : 0)
    end
    helpers = ntuple(_ -> _graph_helper(typeof(first(lanes))), width - 1)
    return _PreparedThreadedGraphExecution(policy, lanes, helpers)
end

function _cancel_graph_job!(lane::_ReadyGraphLane)
    queue = lane.schedule.queue
    @lock queue.changed begin
        queue.stopped = true
        notify(queue.changed)
    end
    return nothing
end

# Finish a claimed node and take the next job in one critical section. This
# lock also publishes producer writes before a consumer reads its inputs.
function _next_graph_job!(queue, deps, completed, failure)
    @lock queue.changed begin
        if !isnothing(failure)
            if completed < queue.failed_index
                queue.failed_index = completed
                queue.failure = failure
            end
            queue.stopped = true
            notify(queue.changed)
        elseif !queue.stopped && !iszero(completed)
            before = queue.tail
            for k in deps.offsets[completed]:(deps.offsets[completed + 1] - 1)
                j = deps.successors[k]
                queue.pending[j] -= 1
                if iszero(queue.pending[j])
                    queue.tail += 1
                    queue.ready[queue.tail] = j
                end
            end
            queue.tail > before && notify(queue.changed)
        end
        # Every index enters this FIFO exactly once. Once all jobs have been
        # claimed, idle lanes can retire without waiting for the final writes.
        while !queue.stopped && queue.head <= length(queue.ready)
            if queue.head <= queue.tail
                job = queue.ready[queue.head]
                queue.head += 1
                return job
            end
            wait(queue.changed)
        end
        return 0
    end
end

@noinline function _run_graph_job!(lane::_ReadyGraphLane)
    (; queue, jobs, dependencies) = lane.schedule
    i = lane.first_job
    iszero(i) && (i = _next_graph_job!(queue, dependencies, 0, nothing))
    while !iszero(i)
        failure = _run_graph_job!(jobs[i])
        i = _next_graph_job!(queue, dependencies, i, failure)
    end
    return nothing
end

function _execute_graph_schedule!(lanes::Tuple{_ReadyGraphLane,Vararg}, helpers)
    (; queue, dependencies) = first(lanes).schedule
    copyto!(queue.pending, dependencies.incoming)
    # Reserve all initial jobs before waking any helper. Those jobs must
    # drain even if a sibling fails before they get CPU time.
    queue.tail = length(dependencies.roots)
    copyto!(queue.ready, 1, dependencies.roots, 1, queue.tail)
    queue.head = min(length(lanes), queue.tail) + 1
    queue.stopped = false
    queue.failed_index = typemax(Int)
    try
        failure = _run_graph_batch!(helpers, lanes)
        isnothing(failure) || throw(failure)
        isnothing(queue.failure) || throw(queue.failure)
        return nothing
    finally
        # All lanes have joined. Release captured exceptions and their data.
        queue.failure = nothing
    end
end
