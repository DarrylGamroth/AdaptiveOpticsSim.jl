using AdaptiveOpticsSim.AlgorithmGraphs: replay_graph_cpu!

const POLICIES = (:ranked, :selected, :validated)

function choose(plant, policy, candidates)
    definition = plant.definition
    factory() = deepcopy(definition)
    if policy === :ranked
        profile = AlgorithmGraphs.profile_graph_costs(factory, definition; workers=2)
        execution = ThreadedGraphExecution(2; scheduling=:ranked, profile)
        return (; execution, budget=RANKED, measurements=())
    end
    @assert policy === :selected
    verify = open_loop_verifier(plant)
    choice = tune_graph_cpu(factory, definition, candidates; max_cores=4,
        max_graph_bytes=2^30, verify, warmup=5, samples=21)
    return (; execution=choice, choice.budget, choice.measurements)
end

in_scope(f, execution::ThreadedGraphExecution) = f()
in_scope(f, execution) = with_graph_budget(f, execution)

struct Attempt
    budget::GraphCPUBudget
    run_ms::Float64
    run_bytes::Int
    gc_ms::Float64
    check_ms::Float64
    mismatch::Int
    changed::String
end

# Reduce the bounded trace only after the timed trajectory and verification.
# Do not retain the graph, controller, or any scientific products.
struct TraceSummary
    frames::Int
    nodes::Int
    trace_bytes::Int
    payload_bytes::Int
    copied_bytes::Int
    queued_ns::UInt64
    dispatch_ns::UInt64
    work_ns::UInt64
    publish_ns::UInt64
    wait_ns::UInt64
end

function summarize_trace(graph, n)
    trace = AlgorithmGraphs.graph_trace(graph; model_ns=2_000_000:2_000_000:2_000_000n)
    @assert trace.completed == n && iszero(trace.dropped)
    queued = dispatch = work = publish = UInt64(0)
    nodes = 0
    for f in trace.frames, s in f.nodes
        @assert f.start <= s.ready <= s.claimed <= s.started <= s.finished <=
            s.published <= f.submitted
        nodes += 1
        queued += s.claimed - s.ready
        dispatch += s.started - s.claimed
        work += s.finished - s.started
        publish += s.published - s.finished
    end
    payload = sum(e -> e.payload_bytes, trace.edges; init=0)
    copied = sum(e -> e.committed_copy_bytes, trace.edges; init=0)
    return TraceSummary(n, nodes, trace.trace_bytes, payload, copied, queued, dispatch,
        work, publish, trace.wait_ns)
end

function poison!(history)
    for frame in history, data in frame
        fill!(data, typemax(eltype(data)))
    end
end

function compare_history(history, expected, n)
    i = findfirst(i -> history[i] != expected[i], 1:n)
    isnothing(i) && return (0, "")
    changed = filter(k -> history[i][k] != expected[i][k], keys(expected[i]))
    return (i, join(changed, '+'))
end

function allocate_history(loop, n)
    template = (; raw=loop.rtc.inputs.raw, loop.command, feedback=loop.rtc.inputs[FEEDBACK],
        pupil=graph_output(loop.plant, :pupil_opd))
    history = [map(similar, template) for _ in 1:n]
    poison!(history)
    return history
end

function attempt!(trial, graph, budget)
    (; history, stamps, attempts, spec, port, expected, n) = trial
    loop = prepare_loop(graph, spec, port, true)
    if isnothing(history)
        history = allocate_history(loop, n)
    elseif !isempty(attempts)
        poison!(history)
    end
    times = stamps[length(attempts) + 1]
    run = @timed run_frames!(history, times, loop, n)
    check = @timed compare_history(history, expected, n)
    i, changed = check.value
    push!(attempts, Attempt(budget, 1e3 * run.time, run.bytes, 1e3 * run.gctime,
        1e3 * check.time, i, changed))
    return iszero(i)
end

function replay_definition(plant, data, policy)
    if policy === :staged && !isempty(data.attempts)
        return data.serial_factory()
    end
    return deepcopy(plant.definition)
end

function compare_policy!(data, policy, prior, cache_dir, workload_key, save_wisdom;
        candidates=CANDIDATES, max_cores=4)
    loaded = @timed load_plant(data.spec)
    plant = loaded.value
    trial = (; data..., plant.port)
    load_ms = 1e3 * loaded.time
    if policy === :validated || policy === :staged
        expected_frames = policy === :staged ? data.expected_frames : nothing
        # A build fixture must reconstruct its seeded decision. A key drift
        # must fail the build before starting a machine-dependent search.
        function prepare_verify()
            Base.generating_output() && error("missing precompile fixture decision")
            return open_loop_verifier(plant)
        end
        result = replay_graph_cpu!(() -> replay_definition(plant, data, policy), plant.definition,
            candidates; prepare_verify, frames=data.n,
            max_cores, max_graph_bytes=2^30, cache_dir, workload_key,
            expected_frames, diagnostics=get(data, :diagnostics, nothing),
            trace_frames=get(data, :trace_frames, 0)) do graph, budget
            valid = attempt!(trial, graph, budget)
            if get(data, :trace_frames, 0) > 0
                push!(data.traces, summarize_trace(graph, data.n))
            end
            return valid
        end
        if !isnothing(save_wisdom)
            # A dedicated process and a private, newly created cache directory.
            mktemp(dirname(save_wisdom)) do path, io
                close(io)
                FFTW.export_wisdom(path)
                FFTW.import_wisdom(path)
                Base.rename(path, save_wisdom)
            end
        end
        source = result.cache_hit ? :hit : :miss
        return (; load_ms, select_ms=1e-6 * result.selection_ns, result.measurements,
            source, choice=nothing)
    end
    search = @timed isnothing(prior) ? choose(plant, policy, CANDIDATES) : prior
    choice = search.value
    in_scope(choice.execution) do
        graph = prepare_algorithm_graph(plant.definition; execution=choice.execution)
        attempt!(trial, graph, choice.budget)
    end
    source = isnothing(prior) ? :fresh : :reuse
    measurements = isnothing(prior) ? choice.measurements : ()
    return (; load_ms, select_ms=1e3 * search.time, measurements, source, choice)
end
