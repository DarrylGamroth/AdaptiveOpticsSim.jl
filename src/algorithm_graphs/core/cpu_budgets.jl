# A scope can span a whole simulation. Avoid holding a lock that inhibits
# finalizers on the calling thread for that long. External users of the
# process-wide numerical libraries must be quiescent throughout.
const _budget_active = Threads.Atomic{Bool}(false)

_graph_core_count(b::GraphCPUBudget) = b.workers * max(b.fftw_threads, b.blas_threads)
_graph_core_count(p::ThreadedGraphExecution) =
    isnothing(p.allocation) ? p.workers : _graph_core_count(p.allocation.budget)
_combined(b) = b.workers > 1 && max(b.fftw_threads, b.blas_threads) > 1

function _check_budget(b, limit)
    _graph_core_count(b) <= limit ||
        throw(ArgumentError("graph and library teams exceed the CPU budget"))
    if _combined(b)
        min(b.fftw_threads, b.blas_threads) == 1 ||
            throw(ArgumentError("combine graph workers with only one numerical team"))
        b.fftw_threads == 1 || fftw_threading() === :native ||
            throw(ArgumentError("combined graph and FFT teams require native FFTW workers"))
    end
    return nothing
end

@inline _check_graph_libraries(::StreamGraphExecution{Nothing}) = nothing
@inline _check_graph_libraries(::ThreadedGraphExecution{P,Nothing}) where {P} =
    _check_serial_libraries()
@inline _check_graph_libraries(policy) = _check_graph_counts(policy.allocation.budget)
@inline function _check_graph_counts(b)
    FFTW.get_num_threads() == b.fftw_threads && BLAS.get_num_threads() == b.blas_threads ||
        throw(ArgumentError("FFTW or BLAS thread count differs from the prepared graph budget"))
    return nothing
end

function _admit_graph_execution(target, policy::StreamGraphExecution{<:_GraphCPUChoice})
    target == HostComputeDevice() || throw(AlgorithmGraphError("CPU budget requires a host graph"))
    _check_cpu_workers(_graph_core_count(policy.allocation.budget))
    _check_graph_libraries(policy)
    return policy
end

function _with_cpu_budget(f, budget)
    Threads.atomic_cas!(_budget_active, false, true) &&
        throw(ArgumentError("cannot nest or overlap graph CPU budget scopes"))
    try
        fft, blas = FFTW.get_num_threads(), BLAS.get_num_threads()
        try
            fft == budget.fftw_threads || FFTW.set_num_threads(budget.fftw_threads)
            blas == budget.blas_threads || BLAS.set_num_threads(budget.blas_threads)
            _check_graph_counts(budget)
            return f()
        finally
            Base.disable_sigint() do
                try
                    BLAS.get_num_threads() == blas || BLAS.set_num_threads(blas)
                finally
                    FFTW.get_num_threads() == fft || FFTW.set_num_threads(fft)
                end
            end
        end
    finally
        _budget_active[] = false
    end
end

struct _GraphCPUMeasurement
    budget::GraphCPUBudget
    median_ns::UInt64
    p95_ns::UInt64
    graph_bytes::Int
end

include("cpu_diagnostics.jl")

# Count all Julia-reachable storage, including products and scratch. Do this
# outside timing and before the first numerical operation on each owner.
function _check_graph_bytes(graph, limit)
    bytes = Base.summarysize(graph)
    bytes <= limit || throw(ArgumentError(
        "prepared CPU graph retains $bytes Julia bytes, exceeding the limit of $limit"))
    return bytes
end

function _resolve_graph_execution(definition, target, choice::_GraphCPUChoice)
    # Keep diagnostic measurements out of the live graph and its byte limit.
    allocation = _GraphCPUChoice(choice.budget, choice.key, choice.profile,
        choice.max_graph_bytes, ())
    policy = choice.budget.workers == 1 ? StreamGraphExecution(allocation) :
        ThreadedGraphExecution(allocation)
    return _resolve_graph_execution(definition, target, policy)
end

_graph_allocation(policy) = nothing
_graph_allocation(policy::Union{StreamGraphExecution,ThreadedGraphExecution}) =
    policy.allocation

_check_graph_allocation(graph, ::Nothing) = graph
function _check_graph_allocation(graph, choice::_GraphCPUChoice)
    _check_graph_bytes(graph, choice.max_graph_bytes)
    return graph
end

_validate_cpu_choice(definition, ::Nothing, previous) = nothing
function _validate_cpu_choice(definition, choice::_GraphCPUChoice, previous)
    isnothing(previous) || throw(ArgumentError("CPU tuning requires freshly prepared owners"))
    isequal(_graph_cost_key(definition, choice.budget.workers), choice.key) ||
        throw(ArgumentError("CPU budget choice does not match the graph or host"))
    return nothing
end

function _budget_topology(d)
    nodes = map(node -> (_node_name(node), _node_type(node)), d.nodes)
    return (nodes, typeof(d.inputs), typeof(d.outputs), typeof(d.links),
        typeof(d.delayed_links), typeof(d.parameters))
end

# A nested owner can change concrete scratch type when it is built under
# a different FFT thread count. Compare the adapter's declared cost key
# across budgets, then bind the exact concrete type for this trial and replay.
function _candidate_key(definition, trial, workers)
    expected = _graph_cost_key(definition, workers)
    typeof(trial) === typeof(definition) && return expected
    actual = _graph_cost_key(trial, workers)
    _budget_topology(definition) == _budget_topology(trial) &&
        typeof(expected.nodes) === typeof(actual.nodes) &&
        isequal(merge(expected, (; topology=actual.topology)), actual) ||
        throw(ArgumentError("CPU budget factory changed the graph or adapter cost keys"))
    return actual
end

function _disposable_graph(definition, key, budget, profile, limit, trace_frames=0)
    execution = _GraphCPUChoice(budget, key, profile, limit, ())
    return prepare_algorithm_graph(definition; execution, trace_frames)
end

function _budget_trial!(verify, graph, b)
    start = time_ns()
    step_graph!(graph)
    elapsed = time_ns() - start
    verify(graph, b) === true ||
        throw(ArgumentError("graph CPU candidate failed the supplied product check"))
    return elapsed
end

# Compare projected savings over the caller's horizon with the remaining
# synchronous steps. Preparation already paid for is a sunk cost.
function _can_amortize(incumbent, estimate, frames, steps)
    estimate < incumbent || return false
    return widen(incumbent - estimate) * UInt128(frames) >= widen(estimate) * UInt128(steps)
end

function _measure_budget!(verify, graph, b, warmup, samples, limit, screen, row)
    times = Vector{UInt64}(undef, samples)
    for i in 1:warmup
        elapsed = _budget_trial!(verify, graph, b)
        i > warmup - 3 && (times[i - warmup + 3] = elapsed)
    end
    if !isnothing(screen)
        pilot = partialsort!(view(times, 1:3), 2)
        isnothing(row) || (row.pilot_ns = pilot)
        if !_can_amortize(screen.best, pilot, screen.frames, samples)
            _reason!(row, :pilot)
            _check_graph_bytes(graph, limit)
            return nothing
        end
    end
    for i in eachindex(times)
        times[i] = _budget_trial!(verify, graph, b)
    end
    bytes = _check_graph_bytes(graph, limit)
    sort!(times)
    return _GraphCPUMeasurement(b, times[samples ÷ 2 + 1], times[cld(19 * samples, 20)], bytes)
end

function _probe_budget(factory, verify, definition, b, limit, warmup, samples,
        screen=nothing, row=nothing)
    _reason!(row, :probing)
    return _with_cpu_budget(b) do
        trial = factory()
        key = _candidate_key(definition, trial, b.workers)
        profile = nothing
        if b.workers > 1
            probe = _disposable_graph(trial, key, b, nothing, limit)
            profile = _measure_graph_profile!(probe, key, 3, 11)
            if !isnothing(screen)
                _check_graph_bytes(probe, limit)
                deps = first(probe.execution.schedule).schedule.dependencies
                costs = values(profile.node_ns)
                path = maximum(_graph_ranks(deps, costs))
                work = foldl(Base.Checked.checked_add, costs)
                estimate = max(path, cld(work, UInt64(b.workers)))
                isnothing(row) || (row.profile_ns = estimate)
                if !_can_amortize(screen.best, estimate, screen.frames, warmup + samples)
                    _reason!(row, :profile)
                    return nothing
                end
            end
            trial = factory()
        end
        graph = _disposable_graph(trial, key, b, profile, limit)
        result = _measure_budget!(verify, graph, b, warmup, samples, limit, screen, row)
        isnothing(result) && return nothing
        if !isnothing(row)
            row.measurement = result
            row.reason = :confirmed
        end
        return (; key, profile, result)
    end
end

_budget_order(m) = (m.median_ns, _graph_core_count(m.budget), m.p95_ns)
function _choose_budget(measurements)
    pure = filter(m -> !_combined(m.budget), measurements)
    best = argmin(_budget_order, pure)
    winner = best
    for m in measurements
        _combined(m.budget) || continue
        # Require at least 5% median improvement with no p95 regression.
        100 * widen(m.median_ns) <= 95 * widen(best.median_ns) || continue
        m.p95_ns <= best.p95_ns || continue
        _budget_order(m) < _budget_order(winner) && (winner = m)
    end
    return winner
end

# FFTs and matrix products execute in sequence on a single graph lane.
# Include the actual limit even when it is not a power of two.
function _library_budgets(max_cores)
    max_cores > 0 || throw(ArgumentError("positive CPU limit required"))
    _check_cpu_workers(max_cores)
    counts = Int[1]
    while last(counts) <= max_cores ÷ 2
        push!(counts, 2 * last(counts))
    end
    last(counts) == max_cores || push!(counts, max_cores)
    return Tuple(GraphCPUBudget(; fftw_threads, blas_threads)
        for fftw_threads in counts for blas_threads in counts)
end

"""
    tune_graph_cpu(factory, definition[, candidates]; verify, max_cores,
                   max_graph_bytes, warmup=5, samples=21, expected_frames=nothing, diagnostics=nothing)

Omit `candidates` to tune FFTW and BLAS within one graph worker. Try every
pair of thread counts from powers of two up to `max_cores` and the limit
itself. This requires sequential use of the two libraries, without nested
parallelism. For a narrower search or graph parallelism, pass a tuple of
[`GraphCPUBudget`](@ref) values. Include the serial baseline and each
combined team's separate branch and library controls.

Give the tuner exclusive use of FFTW and BLAS. It changes their
thread counts temporarily and restores both on all exits. It never selects
a different FFTW worker implementation. Only trials that combine multiple
graph workers with multiple FFTW threads require `:native`.

For each trial `factory()` must build a fresh, equivalent, privately owned
definition. Nested owners may vary their storage with library settings
when their immutable `graph_node_cost_key` still matches. A live graph
must match the concrete layout of the chosen trial exactly.
Branch candidates use ranked scheduling. After each warmed or
measured synchronous step, `verify(graph, budget)` must return `true` for
correct products. Any error aborts the search. The memory limit applies to
each prepared graph's Julia storage by `Base.summarysize`. Allow additional
space for transient preparation, native plans, library buffers and stacks.

The result exposes `budget` and `measurements` with median and p95 in
nanoseconds. A trial combining multiple graph workers with a threaded
library must improve the best single-layer median by 5% without increasing
p95. Apply the result in this process with [`with_graph_budget`](@ref).

By default measure every candidate. Supply a positive `expected_frames`
across anticipated uses to screen challengers against the best confirmed
median. Use at least three warmups. The serial control always completes.
The last three warmups estimate whether the remaining samples can pay
for themselves. A branch profile also estimates the critical path.
Pass [`GraphCPUDiagnostics`](@ref) to inspect intermediate screening decisions.
Only fully measured candidates appear in `measurements` or can win.
Screening is a heuristic and may miss the fastest team.
"""
function tune_graph_cpu(factory, definition::AlgorithmGraphDefinition;
        max_cores::Int, kwargs...)
    return tune_graph_cpu(factory, definition, _library_budgets(max_cores);
        max_cores, kwargs...)
end

function tune_graph_cpu(factory, definition::AlgorithmGraphDefinition, candidates::Tuple;
        verify, max_cores::Int, max_graph_bytes::Int, warmup::Int=5, samples::Int=21,
        expected_frames::Union{Nothing,Int}=nothing,
        diagnostics::Union{Nothing,GraphCPUDiagnostics}=nothing)
    _check_cpu_search(candidates, max_cores, max_graph_bytes, warmup, samples, expected_frames)
    _start_search!(diagnostics, candidates, max_cores, max_graph_bytes, expected_frames)
    return _search_graph_cpu(factory, verify, definition, candidates, max_graph_bytes,
        warmup, samples, expected_frames, diagnostics)
end

function _check_cpu_search(candidates, max_cores, max_graph_bytes, warmup, samples,
        expected_frames)
    max_cores > 0 && max_graph_bytes > 0 ||
        throw(ArgumentError("positive core and graph storage limits required"))
    _check_cpu_workers(max_cores)
    warmup > 0 && samples >= 21 && isodd(samples) ||
        throw(ArgumentError("use positive warmup and an odd sample count of at least 21"))
    isnothing(expected_frames) || (expected_frames > 0 && warmup >= 3) ||
        throw(ArgumentError("staged search needs a positive horizon and at least three warmups"))
    Base.Checked.checked_add(warmup, samples)
    all(b -> b isa GraphCPUBudget, candidates) ||
        throw(ArgumentError("supply GraphCPUBudget candidates"))
    GraphCPUBudget() in candidates && allunique(candidates) ||
        throw(ArgumentError("include serial execution and distinct CPU budgets"))
    for b in candidates
        _check_budget(b, max_cores)
        if _combined(b)
            outer = GraphCPUBudget(; workers=b.workers)
            inner = GraphCPUBudget(; fftw_threads=b.fftw_threads, blas_threads=b.blas_threads)
            outer in candidates && inner in candidates ||
                throw(ArgumentError("combined budgets need matching single-layer controls"))
        end
    end
    return nothing
end

function _search_graph_cpu(factory, verify, definition, candidates, max_graph_bytes,
        warmup, samples, ::Nothing, diagnostics)
    trials = map(candidates) do b
        _probe_budget(factory, verify, definition, b, max_graph_bytes, warmup, samples,
            nothing, _candidate(diagnostics, b))
    end
    measurements = map(t -> t.result, trials)
    winner = _choose_budget(measurements)
    trial = trials[findfirst(==(winner), measurements)]
    choice = _GraphCPUChoice(winner.budget, trial.key, trial.profile, max_graph_bytes, measurements)
    return _finish_search!(diagnostics, choice)
end

# Try wider library teams first. A combined team may only challenge fully
# measured controls. Do not keep disposable graph owners between trials.
_screen_order(b) = (b.workers > 1, _combined(b), -_graph_core_count(b))
function _confirmed_controls(b, measurements)
    _combined(b) || return true
    outer = GraphCPUBudget(; workers=b.workers)
    inner = GraphCPUBudget(; fftw_threads=b.fftw_threads, blas_threads=b.blas_threads)
    return any(m -> m.budget == outer, measurements) &&
        any(m -> m.budget == inner, measurements)
end

function _search_graph_cpu(factory, verify, definition, candidates, limit,
        warmup, samples, frames::Int, diagnostics)
    serial = GraphCPUBudget()
    best = _probe_budget(factory, verify, definition, serial, limit, warmup, samples,
        nothing, _candidate(diagnostics, serial))
    measurements = [best.result]
    for b in sort!(collect(candidates); by=_screen_order)
        b == serial && continue
        row = _candidate(diagnostics, b)
        isnothing(row) || (row.incumbent_ns = best.result.median_ns)
        if !_confirmed_controls(b, measurements)
            _reason!(row, :missing_control)
            continue
        end
        # Even ideal linear scaling must repay the trial (and any profile).
        steps = warmup + samples + (b.workers > 1 ? 14 : 0)
        if widen(frames) * (_graph_core_count(b) - 1) < steps
            _reason!(row, :horizon)
            continue
        end
        screen = (; best=best.result.median_ns, frames)
        trial = _probe_budget(factory, verify, definition, b, limit, warmup, samples, screen, row)
        isnothing(trial) && continue
        push!(measurements, trial.result)
        _choose_budget(measurements) == trial.result && (best = trial)
    end
    choice = _GraphCPUChoice(best.result.budget, best.key, best.profile, limit, Tuple(measurements))
    return _finish_search!(diagnostics, choice)
end

"""
    with_graph_budget(f, choice)

Temporarily apply the chosen FFTW and BLAS counts. Prepare fresh owners
with `prepare_algorithm_graph(definition; execution=choice)` in this scope.
Return `f()` and restore the caller's counts even on failure. Finish work and retire
all tickets inside the scope. This operation requires exclusive use of the
process libraries. Do not change counts, start nested teams or reuse plans
built outside the scope. Retune after changes to the workload or FFT wisdom.
"""
function with_graph_budget(f, choice::_GraphCPUChoice)
    b = choice.budget
    _check_cpu_workers(_graph_core_count(b))
    return _with_cpu_budget(f, b)
end
