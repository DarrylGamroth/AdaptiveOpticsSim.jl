# Start one fresh CPU process per invocation. See ../README.md for the order.
const PROCESS_START = parse(Float64, get(ENV, "REVOLT_START", string(time())))
const SCRIPT_START = time()
include("replay.jl")
include("reference_cache.jl")

const EXPECTED_FRAMES = 10 * FRAMES

function baseline!(spec, digest, policy, directory, restarting)
    FFTW.forget_wisdom()
    if policy === :staged
        key = reference_key(digest, FRAMES)
        base = cached_reference(directory, key, FRAMES) do
            reference(spec)
        end
        return (; expected=base.hashes, base.digest, base, serial_frames=base.hit ? 0 : FRAMES)
    end
    # Pair every phase with the first writer's serial plans. The 5.6 reader
    # has its own saved plans and must regenerate the same direct history.
    plans = if policy === :validated && restarting
        Backends._import_fft_wisdom(joinpath(directory, "validated.fftw"))
        nothing
    else
        serial = read_record(joinpath(directory, "serial.fftw"),
            reference_key(digest, FRAMES), MAX_PLAN_BYTES)
        restore_plans!(directory, serial) || error("missing paired serial plans")
        serial
    end
    expected = reference(spec)
    return (; expected, digest=history_digest(expected), base=plans, serial_frames=FRAMES)
end

function serial_definition(build, directory, wisdom)
    @assert FFTW.get_num_threads() == BLAS.get_num_threads() == 1
    restore_plans!(directory, wisdom) || error("lost serial planning data")
    return build().definition
end

function staged!(data, directory, cache, baseline)
    restore_plans!(directory, baseline.wisdom) || error("lost serial planning data")
    plans = optimized_plans!(cache, baseline)
    key = baseline.identity * bytes2hex(plans.generation)
    # Rebuild even nested plant owners under the original serial wisdom
    # before the scheduler prepares a retry. Never copy suspect plans.
    serial_factory() = serial_definition(() -> load_plant(data.spec), directory, baseline.wisdom)
    result = try
        compare_policy!((; data..., serial_factory), :staged, nothing, cache, key, nothing)
    finally
        # A numerical rejection is exceptional. Diagnose it with the original
        # serial plans, even when the independent serial retry also failed.
        if any(a -> !iszero(a.mismatch), data.attempts)
            restore_plans!(directory, baseline.wisdom) || error("cannot restore serial plans")
            direct = reference(data.spec)
            i, changed = compare_history(direct, baseline.hashes, FRAMES)
            iszero(i) || error("serial reference drift at exposure $i in $changed")
        end
    end
    if result.source === :miss || length(data.attempts) > 1
        write_record(plans.path, baseline.identity, [plans.generation; export_plans(cache)])
    end
    return result
end

function measure!(files, name, digest, spec, policy, mode, directory)
    restarting = mode == :restart
    timing = @timed Base.invokelatest(baseline!, spec, digest, policy, directory, restarting)
    baseline = timing.value
    println(name, " ", policy, " ", mode, " direct frames=", baseline.serial_frames,
        " digest=", baseline.digest)
    flush(stdout)
    workload = join(("revolt-v1", digest, baseline.digest, Base.pkgversion(FG),
        Base.pkgversion(FGA), Base.pkgversion(PipeWireAORTC)), '|')
    prior = nothing
    rounds = restarting ? (0:1) : (0:2)
    for round in rounds
        # Preserve slot 0 for the cold reader. Two further independent searches
        # on the writers. Older policies reuse their in-process choice in round 2.
        cache = joinpath(directory, string(policy), string(restarting ? 0 : round))
        mkpath(cache; mode=0o700)
        save = policy === :validated && !restarting ?
            joinpath(directory, round == 0 ? "validated.fftw" : "warmed.fftw") : nothing
        key = (name, mode, round, policy)
        data = (; spec, history=nothing, expected=baseline.expected, n=FRAMES,
            attempts=Attempt[], stamps=ntuple(_ -> zeros(UInt64, FRAMES + 1), 2),
            expected_frames=EXPECTED_FRAMES)
        if !restarting && policy !== :staged && (round < 2 || policy === :validated)
            restore_plans!(directory, baseline.base) || error("lost paired serial plans")
        end
        round > 0 && GC.gc(true)
        timed = try
            if policy === :staged
                @timed Base.invokelatest(staged!, data, directory, cache, baseline.base)
            else
                @timed Base.invokelatest(compare_policy!, data, policy, prior, cache,
                    workload, save)
            end
        catch
            write_attempts(files, key, data)
            rethrow()
        end
        finish = time()
        @assert FFTW.get_num_threads() == BLAS.get_num_threads() == 1
        write_trial(files, key, timed, data)
        if round == 0
            diagnostic = policy === :staged && length(data.attempts) > 1 ? FRAMES : 0
            println(files.cold, join((name, mode, policy, baseline.digest,
                baseline.serial_frames + diagnostic, 1e3 * (SCRIPT_START - PROCESS_START),
                1e3 * timing.time, 1e3 * timing.compile_time, timing.bytes,
                1e3 * (finish - PROCESS_START)), ','))
            flush(files.cold)
        end
        round == 1 && (prior = timed.value.choice)
    end
end

function restart(args)
    length(args) == 5 || error("supply checkout, experiment, instrument, policy and mode")
    root, experiment, name, raw_policy, raw_mode = args
    policy, mode = Symbol(raw_policy), Symbol(raw_mode)
    policy in (POLICIES..., :staged) || error("unknown policy")
    mode in (:initial, :restart) || error("unknown mode")
    mode === :restart && !(policy in (:staged, :validated)) && error("no persistent choice")
    Threads.nthreads(:default) == 4 || error("run with --threads=4,0")
    Backends.configure_fftw_threading!(:native)
    digest = last(only(filter(c -> first(c) == name, CASES)))
    spec = inputs_for(abspath(root, name), digest)
    directory = mkpath(joinpath(experiment, name); mode=0o700)
    headers = (;
        runs="source,frames,attempts,workers,fft,valid,load_ms,select_ms,run_ms,total_ms," *
            "total_bytes,total_gc_ms,compile_ms,process_peak_bytes",
        attempts="attempt,workers,fft,run_ms,run_bytes,gc_ms,check_ms,mismatch,changed",
        frames="attempt,frame,elapsed_ns",
        search="workers,fft,median_ns,p95_ns,graph_bytes",
        cold="instrument,mode,policy,digest,serial_frames,launch_ms,reference_ms," *
            "reference_compile_ms,reference_bytes,wall_ms")
    files = map(keys(headers)) do k
        path = joinpath(experiment, string(k, ".csv"))
        file = open(path, "a")
        if iszero(filesize(path))
            prefix = k === :cold ? "" : "instrument,mode,round,policy,"
            println(file, prefix, headers[k])
        end
        return file
    end
    fft, blas = FFTW.get_num_threads(), BLAS.get_num_threads()
    try
        FFTW.set_num_threads(1)
        BLAS.set_num_threads(1)
        measure!(NamedTuple{keys(headers)}(files), name, digest, spec, policy, mode, directory)
    finally
        foreach(close, files)
        FFTW.set_num_threads(fft)
        BLAS.set_num_threads(blas)
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && restart(ARGS)
