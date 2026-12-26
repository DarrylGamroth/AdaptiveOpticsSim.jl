# Prefixes are disposable and can only reject. Cross the 64-frame boundary
# using a reset before any trajectory is eligible for publication.
function screen_prefix!(folder, name, strategy, loop, range, expected)
    fence!()
    result = @timed begin
        device_frames!(loop, range)
        fence!()
    end
    @assert graph_step_sequence(loop.plant.graph) == last(range)
    peak = peak_used()
    peak <= DEVICE_LIMIT || return nothing
    # Compare each product, including the sign of zero, against the first
    # verified complete history. Skip initial launches for timing only.
    for i in range, k in keys(expected[i])
        isequal(loop.history[i][k], expected[i][k]) || return nothing
    end
    from = max(9, first(range))
    stats = quantiles(diff(view(loop.stamps, from:last(range)+1)))
    record!(joinpath(folder, "prefix.csv"), (; name, strategy, frames=last(range),
        result.bytes, elapsed_s=result.time, peak, stats...))
    return stats
end

function screen_loop(folder, name, spec, strategy, expected)
    # Reserve room for one more plant using the worst 6.3 observed
    # screen peak. A budget miss discards this trial and its successors.
    strategy == "whole" || peak_used() + 2 * 1024^3 <= DEVICE_LIMIT || return nothing
    setup = @timed try
        build_loop(spec, strategy)
    catch err
        err isa CU.NativeCallbackUnavailable || rethrow()
        return nothing
    end
    loop = setup.value
    record!(joinpath(folder, "prepare.csv"), (; name, strategy, setup_s=setup.time,
        setup_bytes=setup.bytes, compile_s=setup.compile_time))
    first = screen_prefix!(folder, name, strategy, loop, 1:32, expected)
    isnothing(first) && return nothing
    return (; loop, first)
end

function qualify_campaign!(folder, name, reference, strategies, plants, ranked,
        expected, start)
    isnothing(first(ranked)) && error("whole capture failed its screen")
    finalists = findall(!isnothing, ranked)
    high = Int(peak_used())
    control = first(ranked)
    filter!(i -> i != 1 && advances_screen(ranked[i], control), finalists)
    sort!(finalists; by=i -> ranked[i].median_ns)
    # A fast but inaccurate prefix cannot disqualify the runner-up.
    # Keep the same two full control measurements for every challenger.
    if isempty(finalists)
        return PlacementDecision("whole", reference.digest, control.median_ns,
            control.p95_ns, high, Int(time_ns() - start))
    end
    stats = Dict(i => NamedTuple{(:median_ns, :p95_ns, :total_ns),
        Tuple{Float64,Int,Float64}}[] for i in (1, finalists...))
    function measure!(i, trial)
        loop = plants[i].loop
        test = measure_loop(folder, name, loop.spec, strategies[i], :train,
            trial, reference; previous=loop)
        high = max(high, Int(test.peak))
        test.valid || return false
        push!(stats[i], (; median_ns=test.stats.median_ns,
            p95_ns=Int(test.stats.p95_ns), test.total_ns))
        return true
    end
    winner = 1
    measure!(1, 1) || error("changed whole trajectory")
    for i in finalists
        valid = measure!(i, 1) && measure!(i, 2)
        if length(stats[1]) == 1
            measure!(1, 2) || error("changed whole trajectory")
        end
        if valid && admits_campaign(stats[i], stats[1], expected, Int(time_ns() - start))
            winner = i
            break
        end
    end
    chosen = stats[winner]
    return PlacementDecision(strategies[winner], reference.digest,
        quantiles([r.median_ns for r in chosen]).median_ns,
        quantiles([r.p95_ns for r in chosen]).median_ns, high, Int(time_ns() - start))
end

function tune_loop(folder, name, spec, strategies, reference, expected)
    control = measure_loop(folder, name, spec, "whole", :first, 0, reference)
    control.valid || error("reference changed")
    start = time_ns()
    reset_peak!()
    truth = control.loop.history
    plants = map(s -> screen_loop(folder, name, spec, s, truth), strategies)
    if peak_used() > DEVICE_LIMIT
        return PlacementDecision("whole", reference.digest, control.stats.median_ns,
            control.stats.p95_ns, control.peak, Int(time_ns() - start))
    end
    isnothing(first(plants)) && error("unstable whole capture")
    ranked = map(strategies, plants) do strategy, plant
        if isnothing(plant) || (strategy != "whole" &&
                plant.first.median_ns > first(plants).first.median_ns)
            return nothing
        end
        return screen_prefix!(folder, name, strategy, plant.loop, 33:64, truth)
    end
    return qualify_campaign!(folder, name, reference, strategies, plants, ranked,
        expected, start)
end
