# Screen disposable plants in prior order. Prefixes only reject. A candidate
# must still pass two full paired trajectories before independent verification.
function prefix_matches(history, truth, range)
    for i in range, key in keys(truth[i])
        a, b = history[i][key], truth[i][key]
        typeof(a) === typeof(b) && size(a) == size(b) || return false
        reinterpret(UInt8, vec(a)) == reinterpret(UInt8, vec(b)) || return false
    end
    return true
end

function screen_prefix!(folder, name, strategy, loop, range, expected)
    fence!()
    result = @timed begin
        device_frames!(loop, range)
        fence!()
    end
    @assert graph_step_sequence(loop.plant.graph) == last(range)
    check = @timed prefix_matches(loop.history, expected, range)
    from = max(9, first(range))
    stats = quantiles(diff(view(loop.stamps, from:last(range)+1)))
    peak = Int(peak_used())
    record!(joinpath(folder, "prefix.csv"), (; name, strategy, frames=last(range),
        result.bytes, elapsed_s=result.time, compare_s=check.time,
        compile_s=result.compile_time + check.compile_time, valid=check.value,
        peak, stats...))
    return (; stats..., valid=check.value, peak)
end

function screen_loop(folder, name, spec, strategy; previous=nothing)
    setup = @timed begin
        owner = isnothing(previous) ? build_loop(spec, strategy) : reset_loop(previous)
        fence!()
    end
    record!(joinpath(folder, "prepare.csv"), (; name, strategy, setup_s=setup.time,
        setup_bytes=setup.bytes, compile_s=setup.compile_time, reset=!isnothing(previous)))
    return (; loop=owner, prepare_ns=round(Int, setup.time * 1e9))
end

function train_pair(folder, name, reference, strategy, challenger, control, trial)
    function measure(loop, mode)
        # Do not retain a second history or type-specialized graph in the
        # profile. Only the reset owner may write the disposable products.
        row = measure_loop(folder, name, loop.spec, mode, :train, trial, reference;
            previous=loop)
        return (; row.valid, row.stats.median_ns, row.stats.p95_ns, row.total_ns,
            peak=Int(row.peak))
    end
    if isodd(trial)
        baseline = measure(control, "whole")
        candidate = measure(challenger, strategy)
    else
        candidate = measure(challenger, strategy)
        baseline = measure(control, "whole")
    end
    baseline.valid || error("changed whole trajectory")
    return (; candidate, baseline)
end

function qualify_candidate(folder, name, reference, strategy, plant, control, peak, trial)
    pair = train_pair(folder, name, reference, strategy, plant.loop, control, trial)
    peak = max(peak, pair.candidate.peak, pair.baseline.peak)
    if !pair.candidate.valid
        return CampaignObservation(strategy, :history, 0, 0, 0, 0, peak, plant.prepare_ns)
    end
    other = train_pair(folder, name, reference, strategy, plant.loop, control, trial + 1)
    peak = max(peak, other.candidate.peak, other.baseline.peak)
    tests = (pair.candidate, other.candidate)
    controls = (pair.baseline, other.baseline)
    reason = !other.candidate.valid ? :history :
        admits_campaign(tests, controls, 1, 0) ? :qualified : :timing
    savings = map((a, b) -> b.total_ns - a.total_ns, tests, controls)
    return CampaignObservation(strategy, reason, sum(r -> r.median_ns, tests) / 2,
        sum(r -> r.p95_ns, tests) / 2, extrema(savings)..., peak, plant.prepare_ns)
end

function try_challenger(folder, name, spec, strategy, truth, reference, control, trial)
    reset_peak!()
    # Keep the 6.4 preparation reserve. Earlier challengers no longer
    # have strong references here. Reclaim them only under pool pressure.
    if peak_used() + 2 * 1024^3 > DEVICE_LIMIT
        begin_pool!()
        peak_used() + 2 * 1024^3 <= DEVICE_LIMIT ||
            return CampaignObservation(strategy, :budget, 0, 0, 0, 0, peak_used(), 0)
    end
    plant = try
        screen_loop(folder, name, spec, strategy)
    catch err
        err isa CU.NativeCallbackUnavailable || rethrow()
        return CampaignObservation(strategy, :unavailable, 0, 0, 0, 0, peak_used(), 0)
    end
    for (range, baseline, factor) in ((1:32, control.first, 1.0), (33:64, control.last, 0.95))
        result = screen_prefix!(folder, name, strategy, plant.loop, range, truth)
        result.peak <= DEVICE_LIMIT || error("screen exceeded pool budget")
        if !result.valid || result.median_ns > baseline.median_ns * factor
            return CampaignObservation(strategy, result.valid ? :prefix : :history,
                result.median_ns, result.p95_ns, 0, 0, result.peak, plant.prepare_ns)
        end
    end
    return qualify_candidate(folder, name, reference, strategy, plant, control.loop,
        Int(peak_used()), trial)
end

function tune_loop(folder, name, spec, strategies, reference, expected, prior)
    base = measure_loop(folder, name, spec, "whole", :first, 0, reference)
    base.valid || error("reference changed")
    start = time_ns()
    reset_peak!()
    saved = isnothing(reference.session) ? nothing : reference.session.reference
    truth = isnothing(saved) ? base.loop.history : saved.history
    # Only an independent, verified copy permits resetting the first owner.
    plant = screen_loop(folder, name, spec, "whole";
        previous=isnothing(saved) ? nothing : base.loop)
    first = screen_prefix!(folder, name, "whole", plant.loop, 1:32, truth)
    last = screen_prefix!(folder, name, "whole", plant.loop, 33:64, truth)
    first.valid && last.valid && last.peak <= DEVICE_LIMIT ||
        error("whole capture failed its screen")
    rows = [CampaignObservation("whole", :control, last.median_ns, last.p95_ns,
        0, 0, last.peak, plant.prepare_ns)]
    control = (; plant.loop, first, last)
    for (index, strategy) in enumerate(campaign_order(strategies, prior))
        row = try_challenger(folder, name, spec, strategy, truth, reference, control,
            2 * index - 1)
        push!(rows, row)
        elapsed = Int(time_ns() - start)
        if row.reason === :qualified && row.lower_ns > elapsed / expected
            return CampaignProfile(expected, elapsed, rows)
        end
    end
    return CampaignProfile(expected, Int(time_ns() - start), rows)
end
