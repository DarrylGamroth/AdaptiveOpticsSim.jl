# One process, one instrument. The control uses the archived whole-graph
# path with the same completeness checks and timing boundaries.
const SCRIPT_ENTRY = time()
include("cuda_strategies.jl")
include("../decision_cache.jl")
include("device_history.jl")
include("../campaign_profiles.jl")
include("screen.jl")

function loop_strategies(spec)
    components = values(YAML.load_file(spec.declaration)["components"])
    pyramid = any(node -> get(node, "template", "") == "pyramid", components)
    return pyramid ? ("whole", "endpoints", "intensity", "mask", "overlap") : ("whole", "overlap")
end

function build_loop(spec, strategy)
    if strategy in ("mask", "intensity", "endpoints")
        result = Backends.with(CU._pyramid_native_store => Symbol(strategy)) do
            prepare_device_loop(spec, :whole)
        end
        sensor = AlgorithmGraphs.prepared_graph_node(result.plant.graph, Val(:pwfs))
        ws = sensor.prepared.workspace.modulation_batch.fft_workspace
        ws isa CU.NativeMaskWorkspace || throw(CU.NativeCallbackUnavailable())
        isnothing(ws.intensity) == (strategy == "mask") || error("wrong callback layout")
        isnothing(ws.pupil) == (strategy != "endpoints") || error("wrong load layout")
        return result
    end
    return prepare_device_loop(spec, Symbol(strategy))
end

function measure_loop(folder, name, spec, strategy, phase, trial, reference; previous=nothing)
    # Do not force a full collection on a live lookup or reset.
    fence!()
    reset_peak!()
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
    total_ns = 1e9 * (setup.time + result.time + check.time)
    return (; loop, digest=actual, valid, peak, stats, total_ns)
end

function run_campaign(folder, name, spec, identity, reference, cache, baseline, attempt, expected)
    started = time_ns()
    strategies = baseline ? ("whole",) : loop_strategies(spec)
    key = decision_key(:campaign_v3, identity, device_identity(), reference.digest,
        strategies, FRAMES, DEVICE_LIMIT)
    path = joinpath(cache, key)
    prior = baseline ? nothing : read_campaign(path, key, strategies)
    refresh = get(ENV, "REVOLT_REFRESH_PROFILE", "0") == "1" && attempt == 1
    status = baseline ? :control : !isnothing(prior) && !refresh ? :hit :
        search_campaign(expected) ? :miss : :short
    lookup_ns = time_ns() - started
    profile = status === :miss ?
        tune_loop(folder, name, spec, strategies, reference, expected, prior) : prior
    strategy = status in (:control, :short) ? "whole" : campaign_choice(profile, expected)
    if status === :hit && campaign_choice(profile, profile.expected) != strategy
        profile = CampaignProfile(expected, profile.search_ns, profile.rows)
        status = :rescored
    end
    search_ns = status === :miss ? profile.search_ns : 0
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
    session = DeviceSession(selected.loop)
    try
        verify_reuse(path, key, nothing) do
            replay_campaign!(session, reference, 3) do loop, trial
                measure_loop(folder, name, spec, strategy, :reuse,
                    (attempt - 1) * 3 + trial, reference; previous=loop)
            end
        end
        if status in (:miss, :rescored)
            publish_campaign(path, key, strategies, profile)
            for r in profile.rows
                record!(joinpath(folder, "profile.csv"), (; attempt, r.strategy,
                    r.reason, r.median_ns, r.p95_ns, r.lower_ns, r.upper_ns,
                    r.peak, r.prepare_ns))
            end
        end
    finally
        close(session)
    end
    row = (; name, attempt, expected, status, requested, strategy, retry, lookup_ns, search_ns, total_ns,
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
    expected = parse(Int, get(ENV, "REVOLT_EXPECTED_LOOPS", "1"))
    search_campaign(expected) # Validate even for a saved choice.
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
        run_campaign(folder, name, spec, keys.value, reference, cache, baseline, attempt, expected)
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && instrument_reuse(ARGS)
