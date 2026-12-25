# One process, one instrument. The control uses the archived whole-graph
# path with the same completeness checks and timing boundaries.
const SCRIPT_ENTRY = time()
include("cuda_strategies.jl")
include("../decision_cache.jl")
include("device_history.jl")

function loop_strategies(spec)
    components = values(YAML.load_file(spec.declaration)["components"])
    pyramid = any(node -> get(node, "template", "") == "pyramid", components)
    return pyramid ? ("whole", "overlap", "mask", "intensity") : ("whole", "overlap")
end

function build_loop(spec, strategy)
    if strategy in ("mask", "intensity")
        result = Backends.with(CU._pyramid_native_store => Symbol(strategy)) do
            prepare_device_loop(spec, :whole)
        end
        sensor = AlgorithmGraphs.prepared_graph_node(result.plant.graph, Val(:pwfs))
        ws = sensor.prepared.workspace.modulation_batch.fft_workspace
        ws isa CU.NativeMaskWorkspace || throw(CU.NativeCallbackUnavailable())
        isnothing(ws.intensity) == (strategy == "mask") || error("wrong callback layout")
        return result
    end
    return prepare_device_loop(spec, Symbol(strategy))
end

function reset_loop(loop)
    (; plant, spec) = loop
    if hasproperty(plant, :air)
        reset_graph!(plant.air)
        reset_graph!(plant.mirror)
    end
    reset_graph!(plant.graph)
    fill!(loop.command, 0f0)
    rtc = prepare_rtc(spec)
    owner = FG.prepare_scheduled_inputs(rtc.graph; buffer_depth=2)
    return (; loop..., rtc, owner)
end

function measure_loop(folder, name, spec, strategy, phase, trial, reference; previous=nothing)
    # Reclaim old candidate plants before comparing memory peaks. A live
    # lookup or reuse must never force a full process-wide collection.
    if phase in (:screen, :train)
        begin_pool!()
    else
        fence!()
        reset_peak!()
    end
    setup = @timed begin
        loop = isnothing(previous) ? build_loop(spec, strategy) : reset_loop(previous)
        fence!()
    end
    result = @timed begin
        device_frames!(loop)
        fence!()
    end
    peak = peak_used()
    phase === :selected || peak <= DEVICE_LIMIT || error("device pool budget exceeded")
    @assert graph_step_sequence(loop.plant.graph) == FRAMES
    check = @timed verify_history!(reference, loop.history)
    (; actual, verifier, retained) = check.value
    valid = actual == reference.digest
    samples = diff(loop.stamps)
    stats = quantiles(samples)
    key = (; name, phase, trial, strategy)
    row = (; key..., digest=actual, valid, verifier, retained, peak, setup_s=setup.time,
        setup_bytes=setup.bytes, run_s=result.time, run_bytes=result.bytes,
        gc_s=result.gctime, verify_s=check.time, stats...)
    record!(joinpath(folder, "runs.csv"), row)
    open(joinpath(folder, "frames.csv"), "a") do io
        iszero(filesize(io)) && println(io, "name,phase,trial,strategy,frame,ns")
        for i in eachindex(samples)
            println(io, name, ',', phase, ',', trial, ',', strategy, ',', i, ',', samples[i])
        end
    end
    println(row)
    flush(stdout)
    return (; loop, digest=actual, valid, peak, stats)
end

function tune_loop(folder, name, spec, strategies, reference)
    # Reject a changed history even for a provisional screen. Screen once
    # on private owners before timing the survivors in alternating order.
    measure(strategy, phase, trial) =
        measure_loop(folder, name, spec, strategy, phase, trial, reference)
    measure("whole", :first, 0).valid || error("reference changed")
    start = time_ns()
    control = measure("whole", :screen, 0)
    control.valid || error("unstable reference")
    active = ["whole"]
    for strategy in Base.tail(strategies)
        test = try
            measure(strategy, :screen, 0)
        catch err
            err isa CU.NativeCallbackUnavailable || rethrow()
            continue
        end
        test.valid && test.stats.median_ns <= 0.95 * control.stats.median_ns &&
            push!(active, strategy)
    end
    if length(active) == 1
        return PlacementDecision("whole", reference.digest, control.stats.median_ns,
            control.stats.p95_ns, control.peak, Int(time_ns() - start))
    end
    medians = Dict(s => Float64[] for s in active)
    tails = Dict(s => Float64[] for s in active)
    peaks = Dict(s => 0 for s in active)
    for trial in 1:3
        for strategy in (isodd(trial) ? active : reverse(active))
            test = measure(strategy, :train, trial)
            test.valid || error("unstable candidate history")
            push!(medians[strategy], test.stats.median_ns)
            push!(tails[strategy], test.stats.p95_ns)
            peaks[strategy] = max(peaks[strategy], test.peak)
        end
    end
    middle(d, s) = quantiles(d[s]).median_ns
    best = "whole"
    for strategy in active[2:end]
        if middle(medians, strategy) <= 0.95 * middle(medians, best) &&
                middle(tails, strategy) <= 0.95 * middle(tails, best)
            best = strategy
        end
    end
    return PlacementDecision(best, reference.digest, middle(medians, best), middle(tails, best),
        peaks[best], Int(time_ns() - start))
end

function run_campaign(folder, name, spec, identity, reference, cache, baseline, attempt)
    started = time_ns()
    strategies = baseline ? ("whole",) : loop_strategies(spec)
    key = decision_key(:closed_loop_v1, identity, device_identity(), reference.digest,
        strategies, FRAMES, DEVICE_LIMIT)
    path = joinpath(cache, key)
    cached = baseline ? nothing : load_decision(path, key, strategies)
    hit = !isnothing(cached) && cached.reference == reference.digest
    lookup_ns = time_ns() - started
    status = baseline ? :control : hit ? :hit : :miss
    decision = baseline || hit ? cached : tune_loop(folder, name, spec, strategies, reference)
    strategy = baseline ? "whole" : decision.strategy
    search_ns = status == :miss ? decision.search_ns : 0
    selected, retry = verified_replay(path, strategy, "whole", reference.digest) do mode
        try
            measure_loop(folder, name, spec, mode, :selected, attempt, reference)
        catch err
            baseline && rethrow()
            err isa CU.NativeCallbackUnavailable || rethrow()
            (; peak=0, digest="")
        end
    end
    requested = strategy
    if retry
        strategy = "whole"
        status = :retry
    end
    total_ns = time_ns() - started
    elapsed_s = time() - SCRIPT_ENTRY
    verify_reuse(path, key, status === :miss ? decision : nothing) do
        loop = selected.loop
        for trial in 1:3
            result = measure_loop(folder, name, spec, strategy, :reuse,
                (attempt - 1) * 3 + trial, reference; previous=loop)
            result.valid || error("reset failed history verification")
            loop = result.loop
        end
    end
    row = (; name, attempt, status, requested, strategy, retry, lookup_ns, search_ns, total_ns,
        since_entry_s=elapsed_s, digest=selected.digest)
    record!(joinpath(folder, "sessions.csv"), row)
    println(row)
    flush(stdout)
end

function instrument_reuse(args)
    backend, root, name, folder, cache, refs, build = args
    backend == "cuda" && build in ("control", "candidate") || error("invalid mode")
    ispath(folder) && error("supply an unused output directory")
    mkpath(folder)
    mkpath(cache)
    load_s = time() - SCRIPT_ENTRY
    _, pinned = only(filter(pair -> first(pair) == name, CASES))
    spec = inputs_for(joinpath(root, name), pinned)
    digest = read(joinpath(refs, name * ".sha256"), String)
    occursin(r"^[a-f0-9]{64}$", digest) || error("invalid control digest")
    reference = history_check(digest)
    baseline = build == "control"
    keys = @timed baseline ? pinned :
        decision_key(pinned, placement_sources(backend, "instruments"))
    record!(joinpath(folder, "startup.csv"), (; name, load_s, source_s=keys.time,
        ready_s=time() - SCRIPT_ENTRY))
    for attempt in 1:2
        run_campaign(folder, name, spec, keys.value, reference, cache, baseline, attempt)
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && instrument_reuse(ARGS)
