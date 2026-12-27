# A bounded, data-only offline record. Each qualified row has two complete
# control comparisons. Rejected or partial observations can guide ordering
# but never authorize a strategy. One writer owns a cache directory.
struct CampaignObservation
    strategy::String
    reason::Symbol
    median_ns::Float64
    p95_ns::Float64
    lower_ns::Float64
    upper_ns::Float64
    peak::Int
    prepare_ns::Int
end

struct CampaignProfile
    expected::Int
    search_ns::Int
    rows::Vector{CampaignObservation}
end

function campaign_choice(profile, expected)
    expected > 0 || throw(ArgumentError("invalid horizon"))
    for horizon in (profile.expected, expected), row in profile.rows
        # Preserve a paid choice even for a short follow-up. For a previously
        # uneconomic candidate test the conservative saving at the new horizon.
        row.reason === :qualified || continue
        if row.lower_ns > profile.search_ns / horizon
            return row.strategy
        end
    end
    return "whole"
end

function campaign_order(strategies, prior)
    candidates = collect(Iterators.drop(strategies, 1))
    isnothing(prior) && return candidates
    function priority(strategy)
        index = findfirst(r -> r.strategy == strategy, prior.rows)
        isnothing(index) && return (1, 0.0)
        row = prior.rows[index]
        return row.reason === :qualified ? (0, row.median_ns) : (2, row.median_ns)
    end
    return sort!(candidates; by=priority)
end

const CAMPAIGN_REASONS = (:control, :qualified, :prefix, :timing, :history, :unavailable,
    :budget)

function parse_observation(line, allowed)
    fields = split(line, ',')
    length(fields) == 8 || return nothing
    name, label = fields[1:2]
    name in allowed && label in string.(CAMPAIGN_REASONS) || return nothing
    values = map(x -> tryparse(Float64, x), fields[3:6])
    all(x -> !isnothing(x) && isfinite(x), values) || return nothing
    median, tail, low, high = values
    peak, setup = tryparse.(Int, fields[7:8])
    (isnothing(peak) || isnothing(setup)) && return nothing
    0 <= peak <= DEVICE_LIMIT && setup >= 0 || return nothing
    0 <= median <= tail && low <= high || return nothing
    (name == "whole") == (label == "control") || return nothing
    if label in ("qualified", "control")
        median > 0 && peak > 0 || return nothing
        label == "qualified" && low <= 0 && return nothing
    end
    return CampaignObservation(name, Symbol(label), median, tail, low, high, peak, setup)
end

function read_campaign(path, key, strategies)
    isfile(path) && !islink(path) || return nothing
    data = open(io -> read(io, RECORD_LIMIT + 1), path)
    length(data) <= RECORD_LIMIT && all(b -> 0x20 <= b <= 0x7e, data) || return nothing
    fields = split(String(data), '|')
    5 <= length(fields) <= length(strategies) + 4 && fields[1] == key || return nothing
    bytes2hex(sha256(join(fields[1:end-1], '|'))) == fields[end] || return nothing
    expected, cost = tryparse.(Int, fields[2:3])
    (isnothing(expected) || isnothing(cost)) && return nothing
    expected > 0 && cost > 0 || return nothing
    rows = CampaignObservation[]
    for line in fields[4:end-1]
        row = parse_observation(line, strategies)
        isnothing(row) && return nothing
        any(r -> row.strategy == r.strategy, rows) && return nothing
        push!(rows, row)
    end
    first(rows).strategy == "whole" || return nothing
    profile = CampaignProfile(expected, cost, rows)
    length(rows) == length(strategies) || campaign_choice(profile, expected) != "whole" ||
        return nothing
    return profile
end

function publish_campaign(path, key, strategies, profile)
    (islink(path) || (ispath(path) && !isfile(path))) &&
        throw(ArgumentError("expected a regular campaign record"))
    lines = map(profile.rows) do r
        join((r.strategy, r.reason, r.median_ns, r.p95_ns, r.lower_ns,
            r.upper_ns, r.peak, r.prepare_ns), ',')
    end
    payload = join((key, profile.expected, profile.search_ns, lines...), '|')
    mktemp(dirname(path)) do tmp, io
        write(io, payload, "|", bytes2hex(sha256(payload)))
        close(io)
        isnothing(read_campaign(tmp, key, strategies)) && error("invalid campaign record")
        Base.rename(tmp, path)
    end
    return nothing
end
