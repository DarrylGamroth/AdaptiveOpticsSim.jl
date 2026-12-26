# Half-open horizon. A simultaneous effective command and source change
# refresh the same pupil once, including when evaluating only a prefix.
function refresh_count(period, horizon)
    period > 0 || throw(ArgumentError("expected a positive source period"))
    0 < horizon <= 10_000_000 || throw(ArgumentError("outside the 10 ms experiment"))
    return cld(horizon, period) +
        count(t -> !iszero(t % period), 700_000:500_000:(horizon - 1))
end

# Only whole, synchronized controls establish the tail. Prefixes estimate
# a paired change per optical refresh, with no shape or cadence extrapolation.
function shape_estimate(controls, baseline, alternative, prefix_count, count)
    length(controls) >= 20 || throw(ArgumentError("need 20 complete controls for p95"))
    length(baseline) == length(alternative) >= 3 ||
        throw(ArgumentError("need matched control and challenger prefixes"))
    0 < prefix_count < count || throw(ArgumentError("invalid refresh counts"))
    for samples in (controls, baseline, alternative)
        all(t -> isfinite(t) && t > 0, samples) || throw(ArgumentError("invalid timing"))
    end
    delta = quantiles(Float64.(alternative) .- Float64.(baseline)).median_ns / prefix_count
    return shape_estimate(quantiles(Float64.(controls)), delta, count)
end

function shape_estimate(reference, delta, count)
    median_ns = reference.median_ns + count * delta
    p95_ns = median_ns * (reference.p95_ns / reference.median_ns)
    0 < median_ns <= p95_ns < Inf || throw(ArgumentError("unusable shape calibration"))
    return (; median_ns, p95_ns, delta)
end
