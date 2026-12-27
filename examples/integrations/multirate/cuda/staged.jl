# Offline qualification for the native 128 × 128 two-rate fixture. The OPD
# cut budget is zero, so both science strategies that stage to CPU are illegal.
include("../qualify.jl")
include("../decision_cache.jl")
const RESIDENT = (:device, :device_overlap, :event)

# Only this pinned fixture has the 4 × 2 reference and 1 × 8 inverse.
# Preserve the exact CPU products used for the GPU reference. Recomputing
# calibration inside each trial measures a different lifecycle.
function prepare_calibration(folder, key)
    path = joinpath(folder, "calibration-" * key)
    islink(path) && error("unexpected calibration symlink")
    if isfile(path)
        record = open(io -> read(io, 97), path)
        if length(record) == 96
            payload = record[33:end]
            values = reinterpret(Float32, payload)
            if sha256([codeunits(key); payload]) == record[1:32] &&
                    all(isfinite, values) && any(!iszero, view(values, 9:16))
                return (; reference=reshape(copy(values[1:8]), 4, 2),
                    matrix=reshape(copy(values[9:16]), 1, 8)), true
            end
        end
    end
    calibration = M.calibrate(Timing(), GRID)
    @assert size(calibration.reference) == (4, 2) && size(calibration.matrix) == (1, 8)
    values = [vec(calibration.reference); vec(calibration.matrix)]
    @assert all(isfinite, values) && eltype(values) == Float32
    data = reinterpret(UInt8, values)
    mktemp(folder) do temp, io
        write(io, sha256([codeunits(key); data]), data)
        close(io)
        Base.rename(temp, path)
    end
    return calibration, false
end

function resident_case(mode, seed, calibration)
    mode in RESIDENT || error("requires device-resident science")
    placement = M.RatePlacement(; overlap=mode !== :device, field_event=mode === :event)
    timing = Timing()
    limits = M.Limits()
    M.validate(timing, STOP, limits)
    owner = M.prepare_loop(timing, seed, :native, 0, TARGET, GRID; placement, calibration)
    return M.Simulations.prepare_simulation(owner, M.operations(timing);
        horizon=STOP, limits=M.schedule_limits(limits))
end

function rate_digest(sim)
    (; state, image) = snapshot(sim)
    return decision_key(model_nanoseconds(first(state)), state[2:end-1],
        bytes2hex(sha256(reinterpret(UInt8, vec(last(state))))),
        size(image), bytes2hex(sha256(reinterpret(UInt8, vec(image)))))
end

function resident_run(mode, seed, calibration)
    setup = @elapsed begin
        sim = resident_case(mode, seed, calibration)
        fence!()
    end
    run = @timed trajectory!(sim)
    return (; sim, digest=rate_digest(sim), peak=peak_used(),
        setup_ns=round(Int, setup * 1e9), ns=round(Int, run.time * 1e9), run.bytes)
end

function repeat_rate!(sim, expected)
    reset = @elapsed begin
        reset_simulation!(sim)
        fence!()
    end
    run = @elapsed trajectory!(sim)
    rate_digest(sim) == expected || error("different replay after reset")
    return round(Int, reset * 1e9), round(Int, run * 1e9)
end

function screen_rates(folder, calibration)
    # Reuse the three disposable owners. A short screen can reject work
    # but never admit it. Alternate directions to reduce ordering effects.
    plants = map(mode -> resident_run(mode, 17, calibration), RESIDENT)
    expected = first(plants).digest
    all(p -> p.digest == expected, plants) || error("different screening products")
    peak_used() <= DEVICE_LIMIT || error("screen exceeds pool budget")
    times = zeros(Int, 3, 4)
    for i in axes(times, 2)
        for j in (isodd(i) ? (1, 2, 3) : (3, 2, 1))
            reset, ns = repeat_rate!(plants[j].sim, expected)
            times[j, i] = ns
            record!(joinpath(folder, "screen.csv"), (; trial=i, mode=RESIDENT[j], reset, ns))
        end
    end
    medians = map(row -> quantiles(row).median_ns, eachrow(times))
    keep = [RESIDENT[i] for i in eachindex(RESIDENT) if
        i == 1 || medians[i] <= 0.95 * medians[1]]
    return keep, expected
end

function qualify_rates(folder, horizon, calibration)
    started = time_ns()
    modes, expected = screen_rates(folder, calibration)
    trials = Dict(mode => RateSample[] for mode in modes)
    # Use independent preparations for the fresh p95 guard. Reusing a
    # reset plant here would silently change the quantity being tested.
    for i in 1:20
        for mode in (isodd(i) ? modes : reverse(modes))
            result = resident_run(mode, 17, calibration)
            result.digest == expected || error("fresh training result changed")
            reset, reuse = repeat_rate!(result.sim, expected)
            peak_used() <= DEVICE_LIMIT || error("qualification exceeds pool budget")
            sample = RateSample(result.setup_ns, result.ns, reset, reuse)
            push!(trials[mode], sample)
            record!(joinpath(folder, "pairs.csv"), (; trial=i, mode, result.setup_ns,
                fresh_ns=result.ns, reset_ns=reset, reuse_ns=reuse, result.peak))
        end
    end
    # Count the cost of compiling the decision procedure before scoring.
    choose_rate_placement(modes, trials, horizon, 0)
    elapsed = Int(time_ns() - started)
    winner = choose_rate_placement(modes, trials, horizon, elapsed).mode
    costs = rate_costs(trials[winner])
    return (; winner, costs, elapsed, candidates=length(modes))
end

function rate_session(folder, cache, source, horizon, attempt)
    start = time_ns()
    scientific = decision_key(:resident_v2, source, device_identity(), GRID, model_nanoseconds(STOP))
    calibration_ns = @elapsed begin
        calibration, calibration_hit = prepare_calibration(cache, scientific)
    end
    calibration_ns = round(Int, calibration_ns * 1e9)
    reference_key = decision_key(scientific, calibration.reference, calibration.matrix, 29)
    reference_path = joinpath(cache, "reference-" * reference_key)
    reference = read_reference(reference_path, reference_key)
    key = decision_key(reference_key, horizon,
        RESIDENT, 17, 29, DEVICE_LIMIT)
    path = joinpath(cache, key)
    decision = load_decision(path, key, string.(RESIDENT))
    if !isnothing(decision) && decision.reference != reference
        decision = nothing
    end
    lookup_ns = Int(time_ns() - start) - calibration_ns
    candidates = search_ns = reference_ns = 0
    status = :hit
    # Below the expected payback horizon, avoid the cold search entirely.
    if isnothing(decision) && horizon < 2000
        status = :short
        result = resident_run(:device, 29, calibration)
        if isnothing(reference)
            write_reference(reference_path, reference_key, result.digest)
        elseif result.digest != reference
            error("serial reference changed")
        end
        retried = false
        mode = :device
    else
        if isnothing(decision)
            status = :miss
            if isnothing(reference)
                seconds = @elapsed begin
                    reference = resident_run(:device, 29, calibration).digest
                    write_reference(reference_path, reference_key, reference)
                end
                reference_ns = round(Int, seconds * 1e9)
            end
            search = qualify_rates(folder, horizon, calibration)
            candidates, search_ns = search.candidates, search.elapsed
            stats = search.costs.reuse
            decision = PlacementDecision(string(search.winner), reference,
                stats.median_ns, stats.p95_ns, peak_used(), search_ns)
        end
        result, retried = verified_replay(path, decision.strategy, "device",
                decision.reference) do strategy
            resident_run(Symbol(strategy), 29, calibration)
        end
        mode = retried ? :device : Symbol(decision.strategy)
        retried && (status = :retry)
    end
    result.peak <= DEVICE_LIMIT || error("run exceeds pool budget")
    complete_ns = time_ns() - start
    verify_reuse(path, key, status === :miss ? decision : nothing) do
        for trial in 1:100
            reset, ns = repeat_rate!(result.sim, result.digest)
            record!(joinpath(folder, "reuse.csv"), (; attempt, mode, trial, reset, ns))
        end
        peak_used() <= DEVICE_LIMIT || error("reset exceeds device budget")
    end
    record!(joinpath(folder, "sessions.csv"), (; attempt, horizon, status, mode,
        lookup_ns, calibration_hit, calibration_ns, reference_ns, candidates,
        search_ns, retried, result.setup_ns,
        result.ns, result.peak, result.digest, complete_ns))
end

function staged(args)
    backend, folder, cache, horizon = args
    backend == "cuda" || error("CUDA required")
    ispath(folder) && error("supply an unused output directory")
    mkpath(folder)
    mkpath(cache)
    n = parse(Int, horizon)
    n > 0 || error("positive horizon required")
    begin_pool!()
    source_s = @elapsed source = placement_sources(backend, "cuda")
    record!(joinpath(folder, "startup.csv"), (; source_s))
    for attempt in 1:2
        @time rate_session(folder, cache, source, n, attempt)
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && staged(ARGS)
