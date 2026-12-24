# One slot per direct link, including separate ports on the same pair of
# nodes. Delayed links are committed by the submitting caller after the join.
struct _GraphDependencies
    incoming::FixedSizeVectorDefault{Int}
    offsets::FixedSizeVectorDefault{Int}
    successors::FixedSizeVectorDefault{Int}
    roots::FixedSizeVectorDefault{Int}
end

function _graph_topology(nodes, links)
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
    return dependencies, n - maximum(depth) + 1, depth
end

function _graph_dependencies(nodes, links)
    deps, bound, _ = _graph_topology(nodes, links)
    return deps, bound
end

# CPU links bind existing buffers and have no separate transfer cost.
# Each child rank is final when its parent is visited in reverse order.
function _graph_ranks(deps, costs)
    ranks = zeros(UInt64, length(costs))
    for i in reverse(eachindex(ranks))
        rest = zero(UInt64)
        for k in deps.offsets[i]:(deps.offsets[i + 1] - 1)
            rest = max(rest, ranks[deps.successors[k]])
        end
        ranks[i] = Base.Checked.checked_add(costs[i], rest)
    end
    return FixedSizeVectorDefault(ranks)
end

@inline _higher_rank(ranks, i, j) =
    ranks[i] > ranks[j] || (ranks[i] == ranks[j] && i < j)

_rank_graph_roots!(deps, nodes, ::Nothing) = nothing
function _rank_graph_roots!(deps, nodes, profile::_GraphCostProfile)
    keys(profile.node_ns) == map(_node_name, nodes) ||
        throw(ArgumentError("cost profile has different prepared nodes"))
    ranks = _graph_ranks(deps, values(profile.node_ns))
    sort!(deps.roots; lt=(i, j) -> _higher_rank(ranks, i, j))
    return ranks
end

mutable struct _GraphReadyQueue{R}
    const changed::Threads.Condition
    const pending::FixedSizeVectorDefault{Int}
    const ready::FixedSizeVectorDefault{Int}
    const ranks::R
    head::Int
    tail::Int
    stopped::Bool
    failed_index::Int
    failure::Union{Nothing,ThreadedNodeError}
end

struct _ReadyGraphSchedule{J<:Tuple,Q<:_GraphReadyQueue,T}
    jobs::J
    dependencies::_GraphDependencies
    queue::Q
    trace::T
end

# A lane stays on the same task for the whole submission. Its assignment
# changes under the queue lock, without another task launch per node.
mutable struct _ReadyGraphLane{S}
    const schedule::S
    const first_job::Int
    const index::Int
end

function _prepare_ready_execution(policy, nodes, links, trace)
    deps, limit = _graph_dependencies(nodes, links)
    ranks = _rank_graph_roots!(deps, nodes, policy.profile)
    width = min(policy.workers, limit)
    queue = _GraphReadyQueue(Threads.Condition(), FixedSizeVectorDefault(zeros(Int, length(nodes))),
        FixedSizeVectorDefault(zeros(Int, length(nodes))), ranks, 1, 0, false, 0, nothing)
    schedule = _ReadyGraphSchedule(map(_GraphJob, nodes), deps, queue, trace)
    lanes = ntuple(width) do i
        _ReadyGraphLane(schedule, i <= length(deps.roots) ? deps.roots[i] : 0, i)
    end
    helpers = ntuple(_ -> _graph_helper(typeof(first(lanes))), width - 1)
    return _PreparedThreadedGraphExecution(policy, lanes, helpers)
end

# Only the unclaimed suffix participates. The common FIFO case appends in
# constant time. Insertion into a short ranked frontier needs no extra storage.
@inline _ready_slot!(queue, j, ::Nothing) = queue.tail
@inline function _ready_slot!(queue, j, ranks)
    i = queue.tail
    while i > queue.head && _higher_rank(ranks, j, queue.ready[i - 1])
        queue.ready[i] = queue.ready[i - 1]
        i -= 1
    end
    return i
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
function _next_graph_job!(queue, deps, completed, failure, trace, lane)
    @lock queue.changed begin
        if !isnothing(failure)
            if completed < queue.failed_index
                queue.failed_index = completed
                queue.failure = failure
            end
            queue.stopped = true
            notify(queue.changed)
        elseif !queue.stopped && !iszero(completed)
            _publish!(_trace_slot(trace, completed))
            before = queue.tail
            for k in deps.offsets[completed]:(deps.offsets[completed + 1] - 1)
                j = deps.successors[k]
                queue.pending[j] -= 1
                if iszero(queue.pending[j])
                    queue.tail += 1
                    slot = _ready_slot!(queue, j, queue.ranks)
                    queue.ready[slot] = j
                    _ready!(_trace_slot(trace, j))
                end
            end
            queue.tail > before && notify(queue.changed)
        end
        # Every index enters the queue exactly once. Once all jobs have been
        # claimed, idle lanes can retire without waiting for the final writes.
        while !queue.stopped && queue.head <= length(queue.ready)
            if queue.head <= queue.tail
                job = queue.ready[queue.head]
                queue.head += 1
                _claim!(_trace_slot(trace, job), lane)
                return job
            end
            wait(queue.changed)
        end
        return 0
    end
end

@noinline function _run_graph_job!(lane::_ReadyGraphLane)
    (; queue, jobs, dependencies, trace) = lane.schedule
    i = lane.first_job
    iszero(i) && (i = _next_graph_job!(queue, dependencies, 0, nothing, trace, lane.index))
    while !iszero(i)
        failure = _time_job!(jobs[i], _trace_slot(trace, i))
        i = _next_graph_job!(queue, dependencies, i, failure, trace, lane.index)
    end
    return nothing
end

function _execute_graph_schedule!(lanes::Tuple{_ReadyGraphLane,Vararg}, helpers)
    (; queue, dependencies, trace) = first(lanes).schedule
    copyto!(queue.pending, dependencies.incoming)
    # Reserve all initial jobs before waking any helper. Those jobs must
    # drain even if a sibling fails before they get CPU time.
    queue.tail = length(dependencies.roots)
    copyto!(queue.ready, 1, dependencies.roots, 1, queue.tail)
    queue.head = min(length(lanes), queue.tail) + 1
    if !isnothing(trace)
        for i in eachindex(dependencies.roots)
            slot = _trace_slot(trace, dependencies.roots[i])
            _ready!(slot)
            i < queue.head && _claim!(slot, i)
        end
    end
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
