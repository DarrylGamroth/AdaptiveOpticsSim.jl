# This is an offline application policy. Short campaigns can still use a
# decision already paid for by a previous run. The cutoff is a conservative
# estimate from the 6.3 whole/optimized exposure difference on rtc.
function search_campaign(expected)
    expected > 0 || throw(ArgumentError("expected a positive campaign length"))
    return expected >= 120
end

function advances_screen(estimate, control)
    return estimate.median_ns <= 0.95 * control.median_ns
end

# Both orderings must improve, even when one exceptionally fast trial
# could otherwise pay for the entire campaign.
function admits_campaign(candidate, control, expected, cost_ns)
    length(candidate) == length(control) == 2 || throw(ArgumentError("need two pairs"))
    expected > 0 && cost_ns >= 0 || throw(ArgumentError("invalid campaign costs"))
    return all(zip(candidate, control)) do (trial, baseline)
        trial.median_ns <= 0.95 * baseline.median_ns &&
            trial.p95_ns <= 0.95 * baseline.p95_ns &&
            baseline.total_ns - trial.total_ns > cost_ns / expected
    end
end
