# Full-loop comparison. Launch the writer and reader in separate CPU processes.
include("benchmark.jl")
using AdaptiveOpticsSim.AlgorithmGraphs: replay_graph_cpu!

const POLICIES = (:ranked, :selected, :validated)

struct Attempt
    budget::GraphCPUBudget
    run_ms::Float64
    run_bytes::Int
    gc_ms::Float64
    check_ms::Float64
    mismatch::Int
    changed::String
end

function poison!(history)
    for frame in history, data in frame
        fill!(data, typemax(eltype(data)))
    end
end

function compare_history(history, expected, n)
    i = findfirst(i -> history[i] != expected[i], 1:n)
    isnothing(i) && return (0, "")
    changed = filter(k -> history[i][k] != expected[i][k], keys(expected[i]))
    return (i, join(changed, '+'))
end

function allocate_history(loop, n)
    template = (; raw=loop.rtc.inputs.raw, loop.command, feedback=loop.rtc.inputs[FEEDBACK],
        pupil=graph_output(loop.plant, :pupil_opd))
    history = [map(similar, template) for _ in 1:n]
    poison!(history)
    return history
end

function attempt!(trial, graph, budget)
    (; history, stamps, attempts, spec, port, expected, n) = trial
    loop = prepare_loop(graph, spec, port, true)
    if isnothing(history)
        history = allocate_history(loop, n)
    elseif !isempty(attempts)
        poison!(history)
    end
    times = stamps[length(attempts) + 1]
    run = @timed run_frames!(history, times, loop, n)
    check = @timed compare_history(history, expected, n)
    i, changed = check.value
    push!(attempts, Attempt(budget, 1e3 * run.time, run.bytes, 1e3 * run.gctime,
        1e3 * check.time, i, changed))
    return iszero(i)
end

function replay_definition(plant, data, policy)
    if policy === :staged && !isempty(data.attempts)
        return data.serial_factory()
    end
    return deepcopy(plant.definition)
end

function compare_policy!(data, policy, prior, cache_dir, workload_key, save_wisdom)
    loaded = @timed load_plant(data.spec)
    plant = loaded.value
    trial = (; data..., plant.port)
    load_ms = 1e3 * loaded.time
    if policy === :validated || policy === :staged
        expected_frames = policy === :staged ? data.expected_frames : nothing
        result = replay_graph_cpu!(() -> replay_definition(plant, data, policy), plant.definition,
            CANDIDATES; prepare_verify=() -> open_loop_verifier(plant), frames=data.n,
            max_cores=4, max_graph_bytes=2^30, cache_dir, workload_key,
            expected_frames) do graph, budget
            attempt!(trial, graph, budget)
        end
        if !isnothing(save_wisdom)
            # A dedicated process and a private, newly created cache directory.
            mktemp(dirname(save_wisdom)) do path, io
                close(io)
                FFTW.export_wisdom(path)
                FFTW.import_wisdom(path)
                Base.rename(path, save_wisdom)
            end
        end
        source = result.cache_hit ? :hit : :miss
        return (; load_ms, select_ms=1e-6 * result.selection_ns, result.measurements,
            source, choice=nothing)
    end
    search = @timed isnothing(prior) ? choose(plant, policy, CANDIDATES) : prior
    choice = search.value
    in_scope(choice.execution) do
        graph = prepare_algorithm_graph(plant.definition; execution=choice.execution)
        attempt!(trial, graph, choice.budget)
    end
    source = isnothing(prior) ? :fresh : :reuse
    measurements = isnothing(prior) ? choice.measurements : ()
    return (; load_ms, select_ms=1e3 * search.time, measurements, source, choice)
end

function write_attempts(files, key, data)
    for (index, a) in enumerate(data.attempts)
        stamps = data.stamps[index]
        for i in 1:data.n
            println(files.frames, join((key..., index, i, stamps[i + 1] - stamps[i]), ','))
        end
        println(files.attempts, join((key..., index, a.budget.workers, a.budget.fftw_threads,
            a.run_ms, a.run_bytes, a.gc_ms, a.check_ms, a.mismatch, a.changed), ','))
    end
    flush(files.attempts)
    flush(files.frames)
end

function write_trial(files, key, timed, data)
    result = timed.value
    for m in result.measurements
        b = m.budget
        println(files.search, join((key..., b.workers, b.fftw_threads, m.median_ns,
            m.p95_ns, m.graph_bytes), ','))
    end
    write_attempts(files, key, data)
    final = last(data.attempts)
    println(files.runs, join((key..., result.source, data.n, length(data.attempts),
        final.budget.workers, final.budget.fftw_threads, Int(iszero(final.mismatch)),
        result.load_ms, result.select_ms, final.run_ms, 1e3 * timed.time,
        timed.bytes, 1e3 * timed.gctime, 1e3 * timed.compile_time, Sys.maxrss()), ','))
    foreach(flush, files)
    println(key, " ", result.source, " total_s=", timed.time, " attempts=",
        [(a.budget.workers, a.budget.fftw_threads, a.mismatch) for a in data.attempts])
    flush(stdout)
end

function series!(files, name, digest, spec, directory, reader)
    FFTW.forget_wisdom()
    wisdom = joinpath(directory, "plans.fftw")
    imported = @timed reader && FFTW.import_wisdom(wisdom)
    serial = @timed reference(spec)
    expected = serial.value
    identity = history_digest(expected)
    baseline = joinpath(directory, "reference.sha256")
    if reader
        readchomp(baseline) == identity || error("reference changed after wisdom import")
    else
        write(baseline, identity)
    end
    println(files.references, join((name, identity, 1e3 * imported.time, 1e3 * serial.time,
        maximum(x -> maximum(abs, x.command), expected)), ','))
    flush(files.references)
    println(name, " serial reference ", identity)
    flush(stdout)
    workload_key = join(("revolt-v1", digest, identity, Base.pkgversion(FG),
        Base.pkgversion(FGA), Base.pkgversion(PipeWireAORTC)), '|')
    history = [map(similar, first(expected)) for _ in 1:FRAMES]
    stamps = (zeros(UInt64, FRAMES + 1), zeros(UInt64, FRAMES + 1))
    ranked = selected = nothing
    for round in 0:3
        n = round == 0 ? PREFIX : FRAMES
        # Two independently populated entries. Round 3 reuses round 2.
        slot = round == 0 ? (reader ? "warm-b" : "warm-a") : string(min(round, 2))
        path = joinpath(directory, slot)
        order = xor(reader, round == 2) ? reverse(POLICIES) : POLICIES
        for (position, policy) in enumerate(order)
            prior = round != 3 || policy === :validated ? nothing :
                policy === :ranked ? ranked : selected
            save = !reader && round in (1, 2) ? wisdom : nothing
            data = (; history, stamps, attempts=Attempt[], spec, expected, n)
            poison!(history)
            GC.gc(true)
            key = (name, round, position, policy)
            timed = try
                @timed Base.invokelatest(compare_policy!, data, policy, prior, path,
                    workload_key, save)
            catch
                write_attempts(files, key, data)
                rethrow()
            end
            @assert FFTW.get_num_threads() == BLAS.get_num_threads() == 1
            write_trial(files, key, timed, data)
            if round == 2
                policy === :ranked && (ranked = timed.value.choice)
                policy === :selected && (selected = timed.value.choice)
            end
        end
    end
end

function compare_replay(args)
    length(args) == 3 && args[3] in ("writer", "reader") ||
        error("supply instrument checkout, experiment directory and writer or reader")
    Threads.nthreads(:default) == 4 || error("run with --threads=4,0")
    Backends.configure_fftw_threading!(:native)
    root, directory, mode = args
    reader = mode == "reader"
    reader || mkdir(directory)
    destination = mkdir(joinpath(directory, mode))
    headers = (;
        runs="source,frames,attempts,workers,fft,valid,load_ms,select_ms,run_ms,total_ms," *
            "total_bytes,total_gc_ms,compile_ms,process_peak_bytes",
        attempts="attempt,workers,fft,run_ms,run_bytes,gc_ms,check_ms,mismatch,changed",
        frames="attempt,frame,elapsed_ns",
        search="workers,fft,median_ns,p95_ns,graph_bytes",
        references="instrument,digest,import_ms,reference_ms,peak_command_m")
    files = map(keys(headers)) do key
        open(joinpath(destination, string(key, ".csv")), "w")
    end
    fft, blas = FFTW.get_num_threads(), BLAS.get_num_threads()
    try
        FFTW.set_num_threads(1)
        BLAS.set_num_threads(1)
        for (key, file) in zip(keys(headers), files)
            prefix = key === :references ? "" : "instrument,round,position,policy,"
            println(file, prefix, headers[key])
        end
        for (name, digest) in CASES
            spec = inputs_for(abspath(root, name), digest)
            cache = joinpath(directory, name)
            reader || mkdir(cache)
            series!(NamedTuple{keys(headers)}(files), name, digest, spec, cache, reader)
        end
    finally
        foreach(close, files)
        FFTW.set_num_threads(fft)
        BLAS.set_num_threads(blas)
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && compare_replay(ARGS)
