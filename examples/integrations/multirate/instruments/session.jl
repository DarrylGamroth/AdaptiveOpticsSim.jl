# One fresh process, followed by a new plant and controller in the same process.
const SCRIPT_START = time()
const PROCESS_START = parse(Float64, get(ENV, "REVOLT_START", string(SCRIPT_START)))
length(ARGS) == 6 || error("supply checkout, experiment, instrument, build, limit and trial")
const BUILD = ARGS[4]

# Keep graph type names equally qualified in both CPU key representations.
# Loading the script imports into Main can change how Julia prints those types.
module ScriptControl
    if ARGS[4] == "script"
        include("src/loop.jl")
        include("src/policies.jl")
        include("reference_cache.jl")
        include("src/staged.jl")
        include("src/session.jl")
    end
end

if BUILD == "script"
    const App = ScriptControl
elseif BUILD in ("plain", "workload")
    import REVOLTReplay
    const App = REVOLTReplay
    App.WORKLOAD_ENABLED == (BUILD == "workload") || error("wrong workload preference")
else
    error("unknown build")
end
const IMPORT_MS = 1e3 * (time() - SCRIPT_START)

function record_trial(path, row)
    open(path, "a") do io
        iszero(filesize(path)) && println(io, join(keys(row), ','))
        println(io, join(values(row), ','))
    end
end

function record_attempts(experiment, key, log)
    for (index, a) in enumerate(log.attempts)
        durations = sort!(diff(log.stamps[index]))
        n = length(durations)
        b = a.budget
        record_trial(joinpath(experiment, "attempts.csv"), (; key..., index, n,
            b.workers, b.fftw_threads, b.blas_threads, a.run_ms, a.run_bytes, a.gc_ms,
            median_ns=(durations[n ÷ 2] + durations[n ÷ 2 + 1]) / 2,
            p95_ns=durations[cld(95n, 100)], p99_ns=durations[cld(99n, 100)],
            max_ns=last(durations), a.check_ms, a.mismatch, a.changed))
        if index <= length(log.traces)
            s = log.traces[index]
            record_trial(joinpath(experiment, "traces.csv"), (; key..., index, s.frames,
                s.nodes, s.trace_bytes, s.payload_bytes, s.copied_bytes, s.queued_ns,
                s.dispatch_ns, s.work_ns, s.publish_ns, s.wait_ns))
        end
    end
    for row in log.diagnostics.decisions
        b = row.budget
        record_trial(joinpath(experiment, "decisions.csv"), (; key..., log.diagnostics.cache,
            b.workers, b.fftw_threads, b.blas_threads, row.reason, row.incumbent_ns,
            row.profile_ns, row.pilot_ns))
    end
end

function measure!(session, root, experiment, name, trial, round)
    directory = joinpath(experiment, name)
    key = (; name, build=BUILD, limit=session.limit, trial, round)
    log = App.diagnostics(App.FRAMES; trace=get(ENV, "REVOLT_TRACE", "0") == "1")
    timed = try
        @timed Base.invokelatest(App.replay!, session, log, root, name, directory)
    catch
        record_attempts(experiment, key, log)
        rethrow()
    end
    finish = time()
    peak = Sys.maxrss()
    @assert App.FFTW.get_num_threads() == App.BLAS.get_num_threads() == 1
    v = timed.value
    record_attempts(experiment, key, log)
    for m in v.result.measurements
        b = m.budget
        record_trial(joinpath(experiment, "search.csv"), (; key..., b.workers,
            b.fftw_threads, m.median_ns, m.p95_ns, m.graph_bytes))
    end
    record_trial(joinpath(experiment, "runs.csv"), (; key..., v.digest, v.serial_frames,
        v.verifier, v.retained, v.result.source, attempts=length(v.attempts),
        launch_ms=1e3 * (SCRIPT_START - PROCESS_START), import_ms=IMPORT_MS,
        v.reference_ms, v.reference_bytes, v.reference_compile_ms,
        v.result.load_ms, v.result.select_ms, total_ms=1e3 * timed.time,
        total_bytes=timed.bytes, compile_ms=1e3 * timed.compile_time,
        gc_ms=1e3 * timed.gctime, peak, wall_ms=round == 0 ?
            1e3 * (finish - PROCESS_START) : 1e3 * timed.time))
    println(key, " ", v.result.source, " ", v.verifier, " ", timed.time, " s")
    flush(stdout)
end

function experiment(args)
    Threads.nthreads(:default) == 4 || error("run with --threads=4,0")
    App.Backends.configure_fftw_threading!(:native)
    root, directory, name, _, raw_limit, raw_trial = args
    trial = parse(Int, raw_trial)
    repeats = parse(Int, get(ENV, "REVOLT_WARM_RUNS", "1"))
    repeats >= 0 || error("negative repeat count")
    session = App.ReplaySession(parse(Int, raw_limit))
    fft, blas = App.FFTW.get_num_threads(), App.BLAS.get_num_threads()
    try
        App.FFTW.set_num_threads(1)
        App.BLAS.set_num_threads(1)
        for round in 0:repeats
            round > 0 && GC.gc(true)
            measure!(session, abspath(root), directory, name, trial, round)
        end
    finally
        close(session)
        App.FFTW.set_num_threads(fft)
        App.BLAS.set_num_threads(blas)
    end
end

experiment(ARGS)
