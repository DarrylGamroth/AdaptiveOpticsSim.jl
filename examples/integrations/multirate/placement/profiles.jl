# Local, single-writer calibration evidence. No execution object crosses processes.
using SHA

const BLOCK = 5
const WARM_LIMIT = 30
const PROFILE_LIMIT = 4096

function steady_control(samples)
    n = length(samples)
    2BLOCK <= n <= WARM_LIMIT && iszero(n % BLOCK) || return false
    a = quantiles(view(samples, (n - 2BLOCK + 1):(n - BLOCK))).median_ns
    b = quantiles(view(samples, (n - BLOCK + 1):n)).median_ns
    return 0 < a < Inf && 0 < b < Inf && abs(a - b) <= 0.02 * a
end

# Feedback costs are signed differences per refresh. Reader and transfer
# costs are positive totals for a trajectory. Dispersion is the median
# absolute deviation in the same units. Never substitute it for a measured p95.
struct ProbeCost
    median_ns::Float64
    p95_ns::Float64
    mad_ns::Float64
    peak::Int
end

function probe_cost(samples, peak)
    stats = quantiles(samples)
    mad = quantiles(abs.(samples .- stats.median_ns)).median_ns
    return ProbeCost(stats.median_ns, stats.p95_ns, mad, peak)
end

const READER_COSTS = (:opd, :fast_device, :fast_host, :slow_device, :slow_host)

function valid_cost(cost, feedback, limit)
    (; median_ns, p95_ns, mad_ns, peak) = cost
    return -1e10 < median_ns <= p95_ns < 1e10 && 0 <= mad_ns < 1e10 &&
        0 <= peak <= limit && (feedback || median_ns > 0)
end

function profile_payload(key, names, costs)
    fields = [key, "shortlist_confirmed"]
    for (name, cost) in zip(names, costs)
        push!(fields, join((name, cost.median_ns, cost.p95_ns, cost.mad_ns, cost.peak), ','))
    end
    return join(fields, '|')
end

function load_profile(path, key, names, limit)
    isfile(path) && !islink(path) || return nothing
    bytes = open(io -> read(io, PROFILE_LIMIT + 1), path)
    length(bytes) <= PROFILE_LIMIT && all(b -> 0x20 <= b <= 0x7e, bytes) || return nothing
    fields = split(String(bytes), '|')
    length(fields) == length(names) + 3 || return nothing
    fields[1] == key && fields[2] == "shortlist_confirmed" || return nothing
    bytes2hex(sha256(join(fields[1:end-1], '|'))) == last(fields) || return nothing
    costs = ProbeCost[]
    for (i, name) in enumerate(names)
        parts = split(fields[i + 2], ',')
        length(parts) == 5 && first(parts) == string(name) || return nothing
        m, t, d = tryparse.(Float64, parts[2:4])
        peak = tryparse(Int, parts[5])
        any(isnothing, (m, t, d, peak)) && return nothing
        cost = ProbeCost(m, t, d, peak)
        valid_cost(cost, names != READER_COSTS, limit) || return nothing
        push!(costs, cost)
    end
    if first(names) === :device
        ref = first(costs)
        iszero(ref.median_ns) && iszero(ref.p95_ns) && iszero(ref.mad_ns) || return nothing
    end
    return costs
end

function save_profile(path, key, names, costs, limit)
    length(names) == length(costs) || throw(ArgumentError("missing costs"))
    regular_destination(path) ||
        throw(ArgumentError("expected a regular calibration record"))
    payload = profile_payload(key, names, costs)
    mktemp(dirname(path)) do temp, io
        write(io, payload, "|", bytes2hex(sha256(payload)))
        close(io)
        load_profile(temp, key, names, limit) == costs ||
            throw(ArgumentError("invalid calibration record"))
        Base.rename(temp, path)
    end
    return nothing
end

regular_destination(path) = !islink(path) && (!ispath(path) || isfile(path))

function usable_deltas(reference, costs, count)
    return all(costs) do cost
        center = reference.median_ns + count * cost.median_ns
        0 < center <= center * (reference.p95_ns / reference.median_ns) < Inf
    end
end

# A hit is only a hint. A failed reset, device submission or scientific
# check must retire it even when no ordinary qualification result exists.
function check_profile!(f, path)
    try
        return f()
    catch
        if !isempty(path) && isfile(path) && !islink(path)
            try
                invalidate_decision(path)
            catch err
                @warn "Could not retire failed placement evidence" exception=err
            end
        end
        rethrow()
    end
end
