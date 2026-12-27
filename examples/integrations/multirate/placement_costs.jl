# Fixed 10 ms experiment. In addition to source refreshes, the 19
# effective commands refresh the pupil unless a source already did so.
function refresh_count(period)
    period > 0 || throw(ArgumentError("expected a positive source period"))
    return cld(10_000_000, period) + count(t -> !iszero(t % period), 700_000:500_000:9_700_000)
end

function placement_modes(path, grid, cut_limit)
    path in (:native, :proper) || throw(ArgumentError("unknown science path"))
    grid > 0 && cut_limit >= 0 || throw(ArgumentError("invalid cut budget"))
    bytes = Base.Checked.checked_mul(Base.Checked.checked_mul(grid, grid), sizeof(Float32))
    modes = [:device, :device_overlap]
    path === :native && push!(modes, :event)
    bytes <= cut_limit && append!(modes, (:host_science, :host_overlap))
    return modes
end

# Keep the actual overlap, staging and join cost inside each measured
# trajectory. Do not add isolated transfer times to this estimate.
function predict_placement(lo, hi, count)
    lo.count <= count <= hi.count && hi.count > lo.count ||
        throw(ArgumentError("placement outside the calibrated range"))
    weight = (count - lo.count) / (hi.count - lo.count)
    blend(a, b) = a + weight * (b - a)
    return (; count, median_ns=blend(lo.median_ns, hi.median_ns),
        p95_ns=blend(lo.p95_ns, hi.p95_ns), peak=max(lo.peak, hi.peak))
end

# Keep serial on a marginal saving. Otherwise prefer the fastest admitted
# median, using the existing order to resolve equal scores.
function placement_winner(modes, estimates, limit)
    first(modes) === :device || throw(ArgumentError("missing serial control"))
    ref = estimates[:device]
    ref.peak <= limit || throw(ArgumentError("serial exceeds storage budget"))
    winner = :device
    for mode in modes
        alt = estimates[mode]
        if alt.peak <= limit && alt.median_ns <= 0.95 * ref.median_ns &&
                alt.p95_ns <= 0.95 * ref.p95_ns &&
                alt.median_ns < estimates[winner].median_ns
            winner = mode
        end
    end
    return winner
end

# Exclude ties declared in advance. An observed separation is significant
# for this experiment only when it exceeds the 5% policy margin.
function ranking_inversions(modes, predicted, actual, metric)
    count = 0
    for a in modes, b in modes
        better = getproperty(actual[a], metric) < 0.95 * getproperty(actual[b], metric)
        worse = getproperty(predicted[a], metric) > getproperty(predicted[b], metric)
        count += better && worse
    end
    return count
end

function held_out_gate(modes, predicted, observed, selected)
    best = minimum(m -> observed[m].median_ns, modes)
    regret = observed[selected].median_ns / best - 1
    median_inversions = ranking_inversions(modes, predicted, observed, :median_ns)
    tail_inversions = ranking_inversions(modes, predicted, observed, :p95_ns)
    control, chosen = observed[:device], observed[selected]
    promotion = selected === :device || (chosen.median_ns <= 0.95 * control.median_ns &&
        chosen.p95_ns <= 0.95 * control.p95_ns)
    accepted = regret <= 0.05 && promotion && iszero(median_inversions + tail_inversions)
    return (; regret, median_inversions, tail_inversions, promotion, accepted)
end
