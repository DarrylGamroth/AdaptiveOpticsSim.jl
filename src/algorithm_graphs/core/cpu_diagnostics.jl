# Cold search evidence, owned by the caller and never retained by a graph.
Base.@kwdef mutable struct _CandidateDecision
    budget::GraphCPUBudget
    reason::Symbol = :untried
    incumbent_ns::Union{Nothing,UInt64} = nothing
    profile_ns::Union{Nothing,UInt64} = nothing
    pilot_ns::Union{Nothing,UInt64} = nothing
    measurement::Union{Nothing,_GraphCPUMeasurement} = nothing
end

"""
    GraphCPUDiagnostics()

Optional caller-owned evidence for one CPU search or replay. Pass as
`diagnostics` to [`tune_graph_cpu`](@ref) or [`replay_graph_cpu!`](@ref).
Each admitted search replaces prior evidence. Inspect `decisions` in candidate
order, `cache`, `key`, `selected` and `rejected` after the call. A missing
key cannot identify which input changed. No scientific data are recorded.
"""
Base.@kwdef mutable struct GraphCPUDiagnostics
    decisions::Vector{_CandidateDecision} = _CandidateDecision[]
    max_cores::Int = 0
    max_graph_bytes::Int = 0
    expected_frames::Union{Nothing,Int} = nothing
    cache::Symbol = :unused
    key::String = ""
    selected::Union{Nothing,GraphCPUBudget} = nothing
    rejected::Union{Nothing,GraphCPUBudget} = nothing
end

_start_search!(::Nothing, candidates, cores, bytes, frames) = nothing
function _start_search!(d, candidates, cores, bytes, frames)
    d.decisions = [_CandidateDecision(; budget) for budget in candidates]
    d.max_cores, d.max_graph_bytes, d.expected_frames = cores, bytes, frames
    d.cache, d.key = :unused, ""
    d.selected = d.rejected = nothing
    return nothing
end

_candidate(::Nothing, b) = nothing
_candidate(d, b) = only(row for row in d.decisions if row.budget == b)
_reason!(::Nothing, reason) = nothing
_reason!(row, reason) = (row.reason = reason)

function _finish_search!(d, choice)
    isnothing(d) && return choice
    d.selected = choice.budget
    control = argmin(_budget_order, filter(m -> !_combined(m.budget), choice.measurements))
    for m in choice.measurements
        row = _candidate(d, m.budget)
        row.measurement = m
        row.reason = if m.budget == choice.budget
            :selected
        elseif _combined(m.budget) && 100 * widen(m.median_ns) > 95 * widen(control.median_ns)
            :insufficient_gain
        elseif _combined(m.budget) && m.p95_ns > control.p95_ns
            :tail_regression
        else
            :lower_priority
        end
    end
    return choice
end

function _record_lookup!(d, path, decision)
    isnothing(d) && return nothing
    d.key = basename(path)
    d.cache = if !isnothing(decision)
        for row in d.decisions
            row.reason = row.budget == decision.budget ? :cached : :bypassed
        end
        :hit
    elseif isfile(path)
        :invalid_record
    else
        :no_matching_key
    end
    return nothing
end
