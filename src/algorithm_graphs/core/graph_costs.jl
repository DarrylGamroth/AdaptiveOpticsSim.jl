"""
    graph_node_cost_key(Node, config)

Return the immutable scientific configuration and strategy that determine
CPU cost for this adapter. The default uses the configuration itself.
Adapters with mutable owners must supply an immutable description including
dimensions, precision, strategy and any hidden library or model choices.
Never return scratch, random state or products.
"""
graph_node_cost_key(::Type, config) = config

# A process-local cache must not keep the disposable graph alive or change
# identity when a mutable configuration is edited after profiling.
function _check_cost_key(x)
    isbits(x) && return
    ismutable(x) && throw(ArgumentError(
        "mutable graph cost key, define graph_node_cost_key for this adapter"))
    for i in 1:fieldcount(typeof(x))
        _check_cost_key(getfield(x, i))
    end
end
_check_cost_key(::Union{Symbol,String,Type}) = nothing

function _cost_environment(workers)
    mask = if Sys.islinux() && isfile("/proc/thread-self/status")
        m = match(r"Cpus_allowed_list:\s*([0-9,-]+)", read("/proc/thread-self/status", String))
        isnothing(m) ? "" : String(m[1])
    else
        ""
    end
    return (; pid=getpid(), julia=VERSION, cpu=Sys.CPU_NAME, mask, workers,
        pool=Threads.nthreads(:default), fft=FFTW.get_num_threads(), fftw=fftw_threading(),
        measured_ffts=_measured_ffts_enabled(),
        fft_provider=FFTW.fftw_provider, fft_package=Base.pkgversion(FFTW),
        blas=BLAS.get_num_threads(), blas_provider=string(BLAS.get_config()))
end

function _graph_cost_key(definition, workers)
    # The concrete definition type includes node names and adapters, port
    # endpoints, link direction, boundary names, storage types and precision.
    nodes = map(definition.nodes) do node
        key = (graph_node_cost_key(_node_type(node), node.config), node.props)
        _check_cost_key(key)
        return key
    end
    return (; topology=typeof(definition), name=definition.name, nodes,
        inputs=map(x -> size(x.values), definition.inputs),
        parameters=map(x -> size(x.values), definition.parameters),
        delays=map(x -> size(x.initial), definition.delayed_links),
        environment=_cost_environment(workers))
end

_validate_graph_profile(definition, execution) = nothing
function _validate_graph_profile(definition, execution::ThreadedGraphExecution{<:_GraphCostProfile})
    isequal(execution.profile.key, _graph_cost_key(definition, execution.workers)) ||
        throw(ArgumentError("graph cost profile is stale or belongs to another graph"))
    return nothing
end

# Keep dispatch, allocation of timing storage and the frame commit outside
# individual samples. Profiling uses the same materialized host nodes and
# delayed input semantics as a threaded step, in serial topological order.
@noinline function _sample_node_ns!(job::_GraphJob)
    start = time_ns()
    failure = _run_graph_job!(job)
    elapsed = time_ns() - start
    isnothing(failure) || throw(failure)
    return elapsed
end

function _profile_frame!(measurements, row, jobs, graph)
    for i in eachindex(jobs)
        measurements[row, i] = _sample_node_ns!(jobs[i])
    end
    _commit_delayed_links!(graph.delayed_links, graph.state.delayed_values)
    return nothing
end

"""
    profile_graph_costs(factory, definition; workers=2, cached=nothing, warmup=3, samples=11)

Measure per-node median CPU wall times in nanoseconds for `scheduling=:ranked`.
The returned profile exposes a `node_ns` named tuple in prepared order.
Pass it as `cached` to reuse a match or rebuild stale costs. The cache is
local to this Julia process. Use a positive warmup and an odd sample count.

On a miss, `factory()` must return an equivalent disposable graph definition
with independent mutable state, including any nested graphs. Its nodes run
serially for consecutive frames. Supply representative input data. The
live definition is never stepped. Input and sparse parameter contents,
external side effects and changes to hidden tuning state such as FFTW
wisdom are the caller's responsibility. Discard the profile if the
workload or a library implementation changes.
"""
function profile_graph_costs(factory, definition::AlgorithmGraphDefinition;
        workers::Int=2, cached::Union{Nothing,_GraphCostProfile}=nothing,
        warmup::Int=3, samples::Int=11)
    warmup > 0 && samples > 0 && isodd(samples) ||
        throw(ArgumentError("use a positive warmup and a positive odd sample count"))
    policy = ThreadedGraphExecution(workers; scheduling=:ready)
    _admit_graph_execution(HostComputeDevice(), policy)
    key = _graph_cost_key(definition, workers)
    if !isnothing(cached) && cached.warmup == warmup && cached.samples == samples &&
            isequal(cached.key, key)
        return cached
    end
    disposable = factory()
    isequal(_graph_cost_key(disposable, workers), key) ||
        throw(ArgumentError("profile factory must reproduce the target graph configuration"))
    graph = prepare_algorithm_graph(disposable; execution=policy)
    return _measure_graph_profile!(graph, key, warmup, samples)
end

function _measure_graph_profile!(graph, key, warmup, samples)
    jobs = first(graph.execution.schedule).schedule.jobs
    measurements = Matrix{UInt64}(undef, samples, length(jobs))
    for _ in 1:warmup
        _profile_frame!(measurements, 1, jobs, graph)
    end
    for i in 1:samples
        _profile_frame!(measurements, i, jobs, graph)
    end
    median_ns = ntuple(length(jobs)) do i
        partialsort!(view(measurements, :, i), samples ÷ 2 + 1)
    end
    return _GraphCostProfile(key, NamedTuple{keys(graph.nodes)}(median_ns), warmup, samples)
end
