# A portable performance hint. The live profile still has a process-local key.
function _cpu_replay_path(directory, definition, candidates, workload, controls)
    isempty(strip(directory)) && throw(ArgumentError("supply a CPU cache directory"))
    isempty(strip(workload)) && throw(ArgumentError("supply a CPU replay workload key"))
    key = _graph_cost_key(definition, 1)
    environment = merge(key.environment, (; pid=0))
    identity = (:cpu_replay_v1, pkgversion(@__MODULE__), Sys.MACHINE,
        first(Sys.cpu_info()).model, FFTW.version, merge(key, (; environment)),
        candidates, workload, controls)
    digest = bytes2hex(sha256(repr(identity; context=:limit => false)))
    return joinpath(directory, digest * ".cpu")
end

function _cpu_record(path, index, costs)
    payload = join((index, costs...), '\t')
    digest = bytes2hex(sha256(string(basename(path), '|', payload)))
    return string(payload, '\t', digest, '\n')
end

function _read_cpu_record(path, candidates, n)
    islink(path) && throw(ArgumentError("unexpected CPU cache symlink"))
    isfile(path) || return nothing
    # At most one decimal UInt64 per node, the index and a digest.
    record = open(io -> String(read(io, 96 + 21n)), path)
    isascii(record) || return nothing
    fields = split(record, '\t'; limit=n + 3)
    index = tryparse(Int, first(fields))
    (isnothing(index) || !(1 <= index <= length(candidates))) && return nothing
    budget = candidates[index]
    count = budget.workers == 1 ? 0 : n
    length(fields) == count + 2 || return nothing
    costs = UInt64[]
    for i in 1:count
        cost = tryparse(UInt64, fields[i + 1])
        (isnothing(cost) || cost > typemax(UInt64) ÷ n) && return nothing
        push!(costs, cost)
    end
    values = Tuple(costs)
    record == _cpu_record(path, index, values) || return nothing
    return (; budget, costs=values)
end

function _write_cpu_record(path, candidates, decision)
    index = findfirst(==(decision.budget), candidates)
    mkpath(dirname(path); mode=0o700)
    mktemp(dirname(path)) do temporary, io
        write(io, _cpu_record(path, index, decision.costs))
        close(io)
        Base.rename(temporary, path)
    end
    return nothing
end

function _replay_decision(replay!, factory, definition, decision, frames, limit, trace_frames)
    (; budget, costs) = decision
    return _with_cpu_budget(budget) do
        trial = factory()
        key = _candidate_key(definition, trial, budget.workers)
        profile = if budget.workers > 1
            order = _graph_node_order(_node_names(trial.nodes), trial.links)
            _GraphCostProfile(key, NamedTuple{order}(costs), 3, 11)
        end
        graph = _disposable_graph(trial, key, budget, profile, limit, trace_frames)
        valid = replay!(graph, budget)
        _check_graph_counts(budget)
        !graph_step_pending(graph) && !graph_failed(graph) &&
            graph_step_sequence(graph) == frames ||
            throw(ArgumentError("CPU replay must complete the requested frames"))
        _check_graph_bytes(graph, limit)
        valid isa Bool || throw(ArgumentError("CPU replay must return a Bool"))
        return valid
    end
end

"""
    replay_graph_cpu!(replay!, factory, definition[, candidates]; prepare_verify,
        frames, workload_key, cache_dir, max_cores, max_graph_bytes, warmup=5,
        samples=21, expected_frames=nothing, diagnostics=nothing, trace_frames=0)

Run a private CPU trajectory with a validated, reusable budget. Supply the
same independent factory, candidate controls and exclusive library access
as for [`tune_graph_cpu`](@ref). Omit `candidates` to use its one-worker
FFTW and BLAS search. On a miss `prepare_verify()` builds that
search's step verifier. A hit skips the search. Both paths prepare a new
graph and call `replay!(graph, budget)` under the selected library counts.
Set `expected_frames` to the total number of frames across planned uses
to opt into staged tuning. It must cover this run and is part of the
decision key. The reference and replay always cover exactly `frames`.

Complete exactly `frames` synchronous graph steps and compare the entire
history against an independent reference. Return `true` for agreement and
`false` only for a numerical mismatch. The latter retries a nonserial
budget once with a fresh serial graph. Supply fresh controller state and
fully overwrite private results on **each** invocation. Publish only after
this function returns. Exceptions propagate without retry.

Pass [`GraphCPUDiagnostics`](@ref) to keep cache and search evidence. A positive
`trace_frames` records the replay graphs only, within the graph storage limit.
Inspect [`graph_trace`](@ref) inside the callback after completing all steps.

Use a trusted local directory with one writer. Include representative
inputs, parameters, model revisions, seeds, FFT planning and the validation
contract in the nonempty string `workload_key`. The cache adds graph cost
keys, runtime settings, candidates, limits and horizon. It stores only
the candidate index and ranked node costs. Manage FFTW wisdom separately.
The result reports the accepted `budget`, `cache_hit`, any `rejected` budget,
`selection_ns` before replay and search `measurements` (empty on a hit).
"""
function replay_graph_cpu!(replay!, factory, definition::AlgorithmGraphDefinition;
        max_cores::Int, kwargs...)
    return replay_graph_cpu!(replay!, factory, definition, _library_budgets(max_cores);
        max_cores, kwargs...)
end

function replay_graph_cpu!(replay!, factory, definition::AlgorithmGraphDefinition,
        candidates::Tuple; prepare_verify, frames::Int, workload_key::AbstractString,
        cache_dir::AbstractString, max_cores::Int, max_graph_bytes::Int,
        warmup::Int=5, samples::Int=21, expected_frames::Union{Nothing,Int}=nothing,
        diagnostics::Union{Nothing,GraphCPUDiagnostics}=nothing, trace_frames::Int=0)
    start = time_ns()
    trace_frames >= 0 || throw(ArgumentError("negative frame trace capacity"))
    frames > 0 || throw(ArgumentError("positive CPU replay length required"))
    isnothing(expected_frames) || expected_frames >= frames ||
        throw(ArgumentError("expected_frames must cover the CPU replay"))
    _check_cpu_search(candidates, max_cores, max_graph_bytes, warmup, samples, expected_frames)
    _start_search!(diagnostics, candidates, max_cores, max_graph_bytes, expected_frames)
    controls = (; frames, max_cores, max_graph_bytes, warmup, samples)
    settings = isnothing(expected_frames) ? controls : (; controls..., expected_frames)
    path = _cpu_replay_path(cache_dir, definition, candidates, workload_key, settings)
    decision = _read_cpu_record(path, candidates, length(definition.nodes))
    _record_lookup!(diagnostics, path, decision)
    cache_hit = !isnothing(decision)
    measurements = ()
    if !cache_hit
        choice = _search_graph_cpu(factory, prepare_verify(), definition, candidates,
            max_graph_bytes, warmup, samples, expected_frames, diagnostics)
        measurements = choice.measurements
        costs = isnothing(choice.profile) ? () : values(choice.profile.node_ns)
        decision = (; choice.budget, costs)
    end
    # Only a verified replay can publish a selected budget.
    isnothing(diagnostics) || (diagnostics.selected = nothing)
    selection_ns = time_ns() - start
    rejected = nothing
    if !_replay_decision(replay!, factory, definition, decision, frames, max_graph_bytes, trace_frames)
        cache_hit && rm(path)
        rejected = decision.budget
        if !isnothing(diagnostics)
            diagnostics.rejected = rejected
            _reason!(_candidate(diagnostics, rejected), :rejected)
        end
        decision = (; budget=GraphCPUBudget(), costs=())
        rejected != decision.budget &&
            _replay_decision(replay!, factory, definition, decision, frames, max_graph_bytes, trace_frames) ||
            throw(ArgumentError("serial CPU replay failed validation"))
    end
    if !cache_hit || !isnothing(rejected)
        _write_cpu_record(path, candidates, decision)
    end
    if !isnothing(diagnostics)
        diagnostics.selected = decision.budget
        isnothing(rejected) || _reason!(_candidate(diagnostics, decision.budget), :fallback)
    end
    return (; decision.budget, cache_hit, rejected, selection_ns, measurements)
end
