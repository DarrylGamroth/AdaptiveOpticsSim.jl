"""Offline reports for bounded sets of already prepared, ordered subgraphs."""
module Placement

using Base.Checked: checked_add, checked_mul

# Costs are for the supplied horizon, including private waits and closes.
# Measure overlapping operations as a single region. Only independent,
# sequential regions may have their times summed.
Base.@kwdef struct Option
    name::Symbol
    target::Symbol
    median_ns::Float64
    p95_ns::Float64
    device_bytes::Int = 0
    host_bytes::Int = 0
    workers::Int = 1
    # Internal transfers are already included in a measured region's cost.
    internal_bytes::Int = 0
    transfers::Int = 0
end

# A producer publishes one frozen product. All remote readers share one
# synchronized copy per activation, with the same shape and lifetime.
Base.@kwdef struct Product
    bytes::Int
    count::Int
    median_ns::Float64
    p95_ns::Float64
end

Base.@kwdef struct Region{O,R,W}
    id::Symbol
    options::O
    reads::R = ()
    writes::W = ()
    pinned::Symbol = :either
    product::Union{Product,Nothing} = nothing
end

Base.@kwdef struct Budget
    device_bytes::Int
    host_bytes::Int
    cut_bytes::Int
    total_bytes::Int
    workers::Int = 1
    candidates::Int = 64
end

require(condition, reason) = condition || throw(ArgumentError(reason))

function validate(regions, budget)
    require(!isempty(regions), "empty workload")
    require(min(budget.device_bytes, budget.host_bytes, budget.cut_bytes,
        budget.total_bytes) >= 0 && budget.workers > 0 && budget.candidates > 0,
        "invalid resources")
    ids = Set{Symbol}()
    state = Set{Symbol}()
    count = 1
    for r in regions
        require(r.id ∉ ids && all(in(ids), r.reads) && allunique(r.reads),
            "duplicate region or unsatisfied dependency")
        push!(ids, r.id)
        require(r.pinned in (:host, :device, :either), "unknown binding")
        for key in r.writes
            require(key ∉ state, "state requires a single writer")
            push!(state, key)
        end
        product = r.product
        if !isnothing(product)
            require(product.count > 0 && product.bytes > 0 &&
                0 < product.median_ns <= product.p95_ns < Inf, "invalid transfer cost")
        end
        require(!isempty(r.options) && allunique(o.name for o in r.options),
            "missing or duplicate alternative")
        count = checked_mul(count, length(r.options))
        require(count <= budget.candidates, "candidate bound exceeded")
        for o in r.options
            require(o.target in (:host, :device) && o.workers > 0 &&
                min(o.host_bytes, o.device_bytes, o.internal_bytes, o.transfers) >= 0 &&
                iszero(o.transfers) == iszero(o.internal_bytes) &&
                0 < o.median_ns <= o.p95_ns < Inf, "invalid option")
        end
    end
end

function estimate(regions, options, budget)
    reason = :eligible
    device = host = workers = cut = total = transfers = 0
    median = tail = 0.0
    for (i, (r, o)) in enumerate(zip(regions, options))
        if r.pinned !== :either && o.target !== r.pinned
            reason = :pinned
        end
        workers = max(workers, o.workers)
        median += o.median_ns
        tail += o.p95_ns
        device = checked_add(device, o.device_bytes)
        host = checked_add(host, o.host_bytes)
        cut = max(cut, o.internal_bytes)
        transfers = checked_add(transfers, o.transfers)
        total = checked_add(total, checked_mul(o.internal_bytes, o.transfers))
        remote = any(j -> r.id in regions[j].reads && options[j].target !== o.target,
            (i + 1):length(regions))
        remote || continue
        p = r.product
        if isnothing(p)
            reason = :no_transfer
            continue
        end
        cut = max(cut, p.bytes)
        transfers = checked_add(transfers, p.count)
        total = checked_add(total, checked_mul(p.bytes, p.count))
        if o.target === :device
            host = checked_add(host, p.bytes)
        else
            device = checked_add(device, p.bytes)
        end
        median += p.median_ns * p.count
        tail += p.p95_ns * p.count
    end
    require(isfinite(tail), "cost overflow")
    if reason === :eligible
        reason = workers > budget.workers ? :workers :
            device > budget.device_bytes ? :device_memory :
            host > budget.host_bytes ? :host_memory :
            cut > budget.cut_bytes ? :cut : total > budget.total_bytes ? :traffic : :eligible
    end
    return (; choices=map(o -> o.name, options), reason, device, host, workers, cut,
        total, transfers, median_ns=median, p95_ns=tail)
end

"""Report the control and at most one challenger for independent qualification.

Input order is the execution and tie order. The first option in every region
defines the control. An estimate alone can never authorize execution.
"""
function forecast(regions::Tuple, budget::Budget)
    validate(regions, budget)
    candidates = Iterators.product(map(r -> r.options, regions)...)
    rows = vec(map(options -> estimate(regions, options, budget), collect(candidates)))
    control = first(rows)
    require(control.reason === :eligible, "control violates budget or binding")
    selected = 1
    for (i, row) in enumerate(rows)
        if row.reason === :eligible && row.median_ns <= 0.95 * control.median_ns &&
                row.p95_ns <= 0.95 * control.p95_ns && row.median_ns < rows[selected].median_ns
            selected = i
        end
    end
    return (; rows, selected)
end

end
