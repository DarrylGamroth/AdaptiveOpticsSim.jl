# Run in a fresh process per revision and order. No profiling in this driver.
include("placement.jl")
include("rate_costs.jl")

# The Linux per-thread scheduling delay is sampled outside the timer. A
# migration to a different Julia worker invalidates that diagnostic alone.
function scheduler_sample()
    path = "/proc/thread-self/schedstat"
    isfile(path) || return (0, 0)
    return Threads.threadid(), parse(Int, split(read(path, String))[2])
end

function timed_trajectory!(sim, reference, native)
    worker, before = scheduler_sample()
    timed = @timed trajectory!(sim)
    last_worker, after = scheduler_sample()
    delay = worker == last_worker && worker > 0 ? after - before : missing
    actual = snapshot(sim)
    expected = something(reference, actual)
    @assert actual.state == expected.state
    relative = norm(actual.image - expected.image) / norm(expected.image)
    @assert relative <= 8e-4
    native && @assert actual.image == expected.image
    return actual, (; ns=round(Int, timed.time * 1e9), bytes=timed.bytes,
        gc_ns=round(Int, timed.gctime * 1e9), delay, relative)
end

function lifecycle!(folder, mode, phase, trial, seed, reference)
    native = mode in (:device, :device_overlap, :event)
    setup = @elapsed begin
        sim = prepare_case(mode, seed)
        fence!()
    end
    expected, fresh = timed_trajectory!(sim, reference, native)
    reset = @elapsed begin
        reset_simulation!(sim)
        fence!()
    end
    # Both placements of the same seeded run must replay exactly.
    _, reuse = timed_trajectory!(sim, expected, true)
    peak = peak_used()
    @assert peak <= 8 * 1024^3
    sample = RateSample(round(Int, setup * 1e9), fresh.ns, round(Int, reset * 1e9), reuse.ns)
    record!(joinpath(folder, "samples.csv"), (; phase, trial, mode, seed,
        prepare_ns=sample.prepare, fresh_ns=sample.fresh, reset_ns=sample.reset,
        reuse_ns=sample.reuse, fresh_bytes=fresh.bytes, reuse_bytes=reuse.bytes,
        fresh_gc_ns=fresh.gc_ns, reuse_gc_ns=reuse.gc_ns, fresh_delay_ns=fresh.delay,
        reuse_delay_ns=reuse.delay, fresh.relative, peak))
    return expected, sample
end

function measure_block(folder, seed, phase, count, order)
    trials = Dict(mode => RateSample[] for mode in MODES)
    reference = nothing
    for i in 0:count
        # Keep garbage collection enabled. Bound accumulation of old plants
        # without forcing a collection immediately before every measurement.
        i % 4 == 0 && begin_pool!()
        sequence = iszero(i) || isodd(i + order) ? MODES : reverse(MODES)
        for mode in sequence
            actual, sample = lifecycle!(folder, mode, phase, i, seed, reference)
            isnothing(reference) && (reference = actual)
            i > 0 && push!(trials[mode], sample)
        end
    end
    return trials
end

function freeze_costs(folder, trials, tuning_ns)
    for n in (1, 20, 200, 2000)
        choice = choose_rate_placement(MODES, trials, n, tuning_ns)
        for (mode, estimate) in zip(MODES, choice.predictions)
            costs = estimate.costs
            check = compare_rates(estimate, first(choice.predictions), n,
                mode === :device ? 0 : tuning_ns)
            record!(joinpath(folder, "forecasts.csv"), (; n, mode, selected=choice.mode,
                tuning_ns, prepare_ns=costs.prepare.median_ns, fresh_ns=costs.fresh.median_ns,
                fresh_p95=costs.fresh.p95_ns, reset_ns=costs.reset.median_ns,
                reuse_ns=costs.reuse.median_ns, reuse_p95=costs.reuse.p95_ns,
                estimate.amortized_ns, check.lower_ns, check.upper_ns,
                verdict=mode === :device ? :control : check.verdict))
        end
    end
end

function qualify(args)
    backend, output, process = args
    order = parse(Int, process)
    folder = joinpath(output, backend, process)
    ispath(folder) && error("supply an unused results directory")
    mkpath(folder)
    # Include the first five disposable uses and any remaining compilation in
    # the search bill. Archive these separately from the 40 training pairs.
    start = time_ns()
    trials = measure_block(folder, 17, :train, 40, order)
    tuning_ns = time_ns() - start
    freeze_costs(folder, trials, tuning_ns)
    @show tuning_ns
    flush(stdout)
    measure_block(folder, 29, :held, 100, order)
end

abspath(PROGRAM_FILE) == (@__FILE__) && qualify(ARGS)
