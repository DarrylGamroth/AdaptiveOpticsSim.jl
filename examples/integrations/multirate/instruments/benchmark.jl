# Run in a dedicated CPU process. See ../README.md for affinity and invocation.
include("src/loop.jl")
include("src/policies.jl")

function fresh!(history, stamps, spec, n, policy, candidates)
    loaded = @timed load_plant(spec)
    plant = loaded.value
    selection = @timed choose(plant, policy, candidates)
    choice = selection.value
    bound, run = in_scope(choice.execution) do
        setup = @timed begin
            graph = prepare_algorithm_graph(plant.definition; execution=choice.execution)
            prepare_loop(graph, spec, plant.port, true)
        end
        elapsed = @timed run_frames!(history, stamps, setup.value, n)
        return setup.time, elapsed
    end
    return (; choice.budget, choice.measurements, load_ms=1e3 * loaded.time,
        select_ms=1e3 * selection.time, select_bytes=selection.bytes,
        bind_ms=1e3 * bound, run_ms=1e3 * run.time, run_bytes=run.bytes,
        run_gc_ms=1e3 * run.gctime)
end

function record(files, key, timed, stamps, n)
    d = timed.value
    b = d.budget
    for m in d.measurements
        c = m.budget
        println(files.search, join((key..., c.workers, c.fftw_threads, m.median_ns,
            m.p95_ns, m.graph_bytes, Int(c == b)), ','))
    end
    for i in 1:n
        println(files.frames, join((key..., i, stamps[i + 1] - stamps[i]), ','))
    end
    println(files.runs, join((key..., n, b.workers, b.fftw_threads, b.blas_threads,
        d.load_ms, d.select_ms, d.select_bytes, d.bind_ms, d.run_ms, d.run_bytes,
        d.run_gc_ms, 1e3 * timed.time, timed.bytes, 1e3 * timed.gctime,
        1e3 * timed.compile_time, Sys.maxrss()), ','))
    foreach(flush, files)
    println(key, " frames=", n, " team=", (b.workers, b.fftw_threads),
        " total_s=", timed.time)
    flush(stdout)
end

function benchmark!(files, name, spec, reverse_order, candidates, expected)
    println(name, " serial reference ", history_digest(expected),
        " peak absolute command (m) ", maximum(x -> maximum(abs, x.command), expected))
    flush(stdout)
    history = [map(similar, first(expected)) for _ in 1:FRAMES]
    stamps = zeros(UInt64, FRAMES + 1)
    pair = reverse_order ? (:selected, :ranked) : (:ranked, :selected)
    for trial in 0:2
        n = iszero(trial) ? PREFIX : FRAMES
        order = isodd(trial) ? reverse(pair) : pair
        for (position, policy) in enumerate(order)
            # Pre-touch and poison the entire destination outside timing.
            for i in 1:n, product in history[i]
                fill!(product, typemax(eltype(product)))
            end
            GC.gc(true)
            timed = @timed Base.invokelatest(fresh!, history, stamps, spec, n, policy,
                candidates)
            @assert FFTW.get_num_threads() == BLAS.get_num_threads() == 1
            for i in 1:n
                if history[i] != expected[i]
                    changed = filter(k -> history[i][k] != expected[i][k], keys(expected[i]))
                    error("serial mismatch at $name $policy frame $i on " *
                        "$(timed.value.budget), changed $changed")
                end
            end
            record(files, (name, trial, position, policy), timed, stamps, n)
        end
    end
end

function compare_instruments(files, root, reverse_order, wisdom)
    println(files.runs, "instrument,trial,position,policy,frames,workers,fft,blas," *
        "load_ms,select_ms,select_bytes,bind_ms,run_ms,run_bytes,run_gc_ms," *
        "total_ms,total_bytes,total_gc_ms,compile_ms,process_peak_bytes")
    println(files.frames, "instrument,trial,position,policy,frame,elapsed_ns")
    println(files.search, "instrument,trial,position,policy,workers,fft,median_ns," *
        "p95_ns,graph_bytes,selected")
    fixed = !isnothing(wisdom)
    candidates = fixed ? (GraphCPUBudget(), RANKED) : CANDIDATES
    fixed && reverse_order && FFTW.import_wisdom(wisdom)
    for (name, digest) in CASES
        fixed && name != "revolt-copper" && continue
        spec = inputs_for(joinpath(root, name), digest)
        expected = reference(spec)
        fixed && !reverse_order && FFTW.export_wisdom(wisdom)
        benchmark!(files, name, spec, reverse_order, candidates, expected)
    end
end

function main(args)
    reverse_order = !isempty(args) && last(args) == "--reverse"
    count = length(args) - reverse_order
    count == 2 || (count == 4 && args[3] == "--copper-fixed-fft") ||
        error("supply checkout, output directory, [--copper-fixed-fft FILE] [--reverse]")
    wisdom = count == 4 ? args[4] : nothing
    if !isnothing(wisdom)
        (reverse_order ? isfile(wisdom) : !ispath(wisdom)) ||
            error("use a new wisdom path for forward and its saved file for reverse")
    end
    Threads.nthreads(:default) == 4 || error("run with --threads=4,0")
    Backends.configure_fftw_threading!(:native)
    directory = mkdir(args[2])
    fft, blas = FFTW.get_num_threads(), BLAS.get_num_threads()
    try
        FFTW.set_num_threads(1)
        BLAS.set_num_threads(1)
        open(joinpath(directory, "runs.csv"), "w") do runs
            open(joinpath(directory, "frames.csv"), "w") do frames
                open(joinpath(directory, "search.csv"), "w") do search
                    compare_instruments((; runs, frames, search), abspath(args[1]),
                        reverse_order, wisdom)
                end
            end
        end
    finally
        FFTW.set_num_threads(fft)
        BLAS.set_num_threads(blas)
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && main(ARGS)
