# A cold, application-level comparison. One sample is one complete pair of
# fresh and reset trajectories on the same preparation, all times in ns.
struct RateSample
    prepare::Int
    fresh::Int
    reset::Int
    reuse::Int
    function RateSample(prepare, fresh, reset, reuse)
        all(>(0), (prepare, fresh, reset, reuse)) ||
            throw(ArgumentError("expected positive elapsed times"))
        return new(prepare, fresh, reset, reuse)
    end
end

function rate_costs(samples)
    length(samples) >= 20 || throw(ArgumentError("need at least 20 paired trials"))
    return (; prepare=quantiles(map(s -> s.prepare, samples)),
        fresh=quantiles(map(s -> s.fresh, samples)),
        reset=quantiles(map(s -> s.reset, samples)),
        reuse=quantiles(map(s -> s.reuse, samples)))
end

# Keep the costs correlated within each trial. Never add per-stage p95s.
function forecast(samples, trajectories::Int, tuning_ns::Real)
    trajectories > 0 || throw(ArgumentError("expected a positive trajectory count"))
    isfinite(tuning_ns) && tuning_ns >= 0 || throw(ArgumentError("invalid tuning cost"))
    costs = rate_costs(samples)
    total = map(samples) do s
        Float64(s.prepare) + s.fresh + (trajectories - 1) * (Float64(s.reset) + s.reuse)
    end
    run = trajectories == 1 ? costs.fresh : costs.reuse
    return (; costs, run, total, amortized_ns=(quantiles(total).median_ns + tuning_ns) /
        trajectories)
end

# In a close comparison prefer the earlier, simpler policy. A positive lower
# quartile requires a consistent saving over paired blocks, including tuning
# when comparing with the untuned serial control. This is a spread diagnostic,
# not a confidence interval for a population percentile.
function compare_rates(candidate, reference, trajectories, tuning_ns)
    length(candidate.total) == length(reference.total) ||
        throw(ArgumentError("unpaired trajectories"))
    savings = sort(reference.total .- candidate.total .- tuning_ns)
    lower_ns = savings[cld(length(savings), 4)] / trajectories
    upper_ns = savings[cld(3length(savings), 4)] / trajectories
    verdict = if candidate.run.median_ns > 0.95 * reference.run.median_ns
        :median
    elseif candidate.run.p95_ns > 0.95 * reference.run.p95_ns
        :tail
    elseif candidate.costs.fresh.p95_ns > reference.costs.fresh.p95_ns
        :first_tail
    elseif candidate.amortized_ns >= reference.amortized_ns
        :cost
    elseif lower_ns <= 0
        :uncertain
    else
        :admit
    end
    return (; lower_ns, upper_ns, verdict)
end

function choose_rate_placement(modes, trials, trajectories, tuning_ns)
    first(modes) === :device || throw(ArgumentError("start with the serial device control"))
    predictions = map(modes) do mode
        forecast(trials[mode], trajectories, mode === :device ? 0 : tuning_ns)
    end
    selected = 1
    for i in 2:length(modes)
        compare_rates(predictions[i], first(predictions), trajectories,
            tuning_ns).verdict === :admit || continue
        if selected == 1 || compare_rates(predictions[i], predictions[selected],
                trajectories, 0).verdict === :admit
            selected = i
        end
    end
    return (; mode=modes[selected], predictions)
end
