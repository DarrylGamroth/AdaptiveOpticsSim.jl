# Full-trajectory comparison. Run one process at a time, see README.md.
include("branches.jl")
using AdaptiveOpticsSim.AlgorithmGraphs: GraphCPUBudget, with_graph_budget

const RATE_CANDIDATES = (GraphCPUBudget(), GraphCPUBudget(workers=2),
    GraphCPUBudget(fftw_threads=2), GraphCPUBudget(fftw_threads=4),
    GraphCPUBudget(workers=2, fftw_threads=2))
const WIDTH = 256
const RANKED = GraphCPUBudget(workers=2)
const REPLAYS = 24

horizon_for(periods) = ModelTimestamp(10_000_000 * periods)
in_budget(f, ::Nothing) = f()
in_budget(f, choice) = with_graph_budget(f, choice)
allocation(::Nothing) = RANKED
allocation(choice) = choice.budget

# The last WFS close has a pending readout at the horizon. Every earlier
# frame has exactly one effective command 200 microseconds after close.
function terminal(sim, periods)
    p, s = sim.owner.plant, sim.owner.state
    counts = statistics(sim)
    n = 20 * periods
    @assert simulation_time(sim) == horizon_for(periods)
    @assert counts.samples == 2n && counts.wfs_frames == counts.readout_sequence == n
    @assert counts.ready == counts.updates == s.retired == n - 1
    @assert counts.science_frames == periods
    @assert counts.held == counts.late == counts.pending_command_sequence == 0
    @assert !counts.partial_science && !counts.partial_wfs
    @assert s.applied_ns == (n - 1) * 500_000 + 200_000
    @assert graph_step_sequence(p.pyramid) == graph_step_sequence(p.science.graph) == 3n - 1
    @assert isnothing(p.rates) || graph_step_sequence(p.rates) == 3n - 1
    @assert all(g -> !graph_step_pending(g) && !graph_failed(g), Multirate.plant_graphs(p))
    return (; command=s.applied, time=s.applied_ns, wfs=copy(sim.owner.readout_frame),
        image=copy(science_frame(sim)), counts)
end

# A separate event-by-event pass checks intermediate science closes, WFS
# frames and effective commands without copying images in the timed loop.
function observe!(sim, periods)
    wfs = Matrix{Float32}[]
    science = Matrix{Float32}[]
    commands = Float32[]
    p, s = sim.owner.plant, sim.owner.state
    while !isnothing(next_event_time(sim))
        stamp = step_event!(sim)
        if graph_step_sequence(p.wfs.detector) > length(wfs)
            push!(wfs, copy(sim.owner.readout_frame))
            @assert stamp == ModelTimestamp(length(wfs) * 500_000)
        end
        if graph_step_sequence(p.camera.detector) > length(science)
            push!(science, copy(science_frame(sim)))
            @assert stamp == horizon_for(length(science))
        end
        if s.updates > length(commands)
            push!(commands, s.applied)
            @assert s.applied_ns == length(commands) * 500_000 + 200_000
        end
    end
    @assert length(science) == periods && length(wfs) == length(commands) + 1 == 20periods
    @assert all(isfinite, commands) && any(!iszero, commands)
    @assert all(x -> all(isfinite, x) && maximum(x) > 0, science)
    return (; wfs, science, commands, result=terminal(sim, periods))
end

function validate_history!(sim, choice, periods, oracle)
    actual = in_budget(choice) do
        reset_simulation!(sim)
        observe!(sim, periods)
    end
    exact = allocation(choice).fftw_threads == 1
    for (images, refs) in ((actual.wfs, oracle.wfs), (actual.science, oracle.science))
        @assert all(isapprox(a, b; rtol=8e-4) for (a, b) in zip(images, refs))
    end
    @assert all(isapprox(a, b; atol=2e-11) for (a, b) in zip(actual.commands, oracle.commands))
    exact && @assert actual == oracle
    return nothing
end

function execute_loop!(sim, stop)
    result = @timed run_until!(sim, stop)
    @assert result.value == stop
    return (; run_ms=result.time * 1e3, run_bytes=result.bytes, run_gc_ms=result.gctime * 1e3)
end

function new_loop(path, periods, choice)
    stop = horizon_for(periods)
    return in_budget(choice) do
        config = isnothing(choice) ? (; branch_workers=2, branch_scheduling=:ranked) :
            (; branch_budget=choice)
        setup = @timed prepare_simulation(; resolution=WIDTH, path, horizon=stop,
            seed=17, config...)
        sim = setup.value
        run = execute_loop!(sim, stop)
        return (; sim, choice, prepare_ms=setup.time * 1e3, reset_ms=0.0, run...)
    end
end

function fresh_loop(path, periods, policy)
    if policy === :ranked
        return (; tune_ms=0.0, tune_bytes=0, new_loop(path, periods, nothing)...)
    end
    search = @timed Multirate.tune_rate_budget(RATE_CANDIDATES; resolution=WIDTH, path,
        max_cores=4, max_graph_bytes=128 * 1024^2)
    return (; tune_ms=search.time * 1e3, tune_bytes=search.bytes,
        new_loop(path, periods, search.value)...)
end

function replay_loop!(sim, choice)
    return in_budget(choice) do
        reset = @timed reset_simulation!(sim)
        run = execute_loop!(sim, STOP)
        return (; sim, choice, tune_ms=0.0, tune_bytes=0, prepare_ms=0.0,
            reset_ms=reset.time * 1e3, run...)
    end
end

function record(io, report, timed, path, periods, phase, round, position, policy, oracle)
    d = timed.value
    b = allocation(d.choice)
    @assert FFTW.get_num_threads() == BLAS.get_num_threads() == 1
    result = terminal(d.sim, periods)
    compare(result, oracle.result, b.fftw_threads == 1)
    if !isnothing(d.choice) && phase !== :reuse
        for m in d.choice.measurements
            c = m.budget
            println(report, join((path, 10periods, phase, round, c.workers,
                c.fftw_threads, m.median_ns, m.p95_ns, m.graph_bytes, Int(b == c)), ','))
        end
        flush(report)
    end
    println(io, join((path, 10periods, phase, round, position, policy, b.workers,
        b.fftw_threads, b.blas_threads, d.tune_ms, d.tune_bytes, d.prepare_ms,
        d.reset_ms, d.run_ms, d.run_bytes, d.run_gc_ms, timed.time * 1e3,
        timed.bytes, timed.gctime * 1e3, timed.compile_time * 1e3,
        result.counts.updates, result.counts.science_frames), ','))
    flush(io)
    return nothing
end

function compare_loops(io, report, path, reverse_order)
    pair = reverse_order ? (:selected, :ranked) : (:ranked, :selected)
    # Charge first dispatch and compilation from entry to the harness call.
    first_runs = map(pair) do policy
        @timed Base.invokelatest(fresh_loop, path, 1, policy)
    end
    short = observe!(prepare_simulation(; path, resolution=WIDTH), 1)
    for (position, policy) in enumerate(pair)
        data = first_runs[position]
        record(io, report, data, path, 1, :first, 0, position, policy, short)
        validate_history!(data.value.sim, data.value.choice, 1, short)
    end

    # Retain the second warmed pair for the reset-and-replay experiment.
    owners = nothing
    for round in 1:2
        order = isodd(round) ? reverse(pair) : pair
        owners = map(enumerate(order)) do (position, policy)
            data = @timed Base.invokelatest(fresh_loop, path, 1, policy)
            record(io, report, data, path, 1, :fresh, round, position, policy, short)
            return data.value
        end
    end
    for owner in owners
        validate_history!(owner.sim, owner.choice, 1, short)
        warm = replay_loop!(owner.sim, owner.choice)
        compare(terminal(warm.sim, 1), short.result, allocation(warm.choice).fftw_threads == 1)
    end
    GC.gc(true)
    for round in 1:REPLAYS
        for position in 1:2
            index = isodd(round) ? position : 3 - position
            d = owners[index]
            data = @timed Base.invokelatest(replay_loop!, d.sim, d.choice)
            record(io, report, data, path, 1, :reuse, round, position, pair[index], short)
        end
    end

    periods = 40
    stop = horizon_for(periods)
    long = observe!(prepare_simulation(; path, resolution=WIDTH, horizon=stop), periods)
    for round in 1:2
        order = isodd(round) ? pair : reverse(pair)
        for (position, policy) in enumerate(order)
            data = @timed Base.invokelatest(fresh_loop, path, periods, policy)
            record(io, report, data, path, periods, :fresh, round, position, policy, long)
            if round == 2
                validate_history!(data.value.sim, data.value.choice, periods, long)
            end
        end
    end
end

function benchmark_loop(io, report, reverse_order)
    Threads.nthreads(:default) == 4 || error("run with --threads=4,0")
    Backends.configure_fftw_threading!(:native)
    fft, blas = FFTW.get_num_threads(), BLAS.get_num_threads()
    try
        budget!(1, 1)
        println(io, "path,model_ms,phase,round,position,policy,workers,fft,blas,tune_ms,tune_bytes,prepare_ms,reset_ms,run_ms,run_bytes,run_gc_ms,total_ms,total_bytes,total_gc_ms,compile_ms,updates,science_frames")
        println(report, "path,model_ms,phase,round,workers,fft,median_ns,p95_ns,graph_bytes,selected")
        for path in (:proper, :native)
            compare_loops(io, report, path, reverse_order)
        end
    finally
        budget!(fft, blas)
    end
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    ARGS in (String[], ["--reverse"]) || error("use no arguments or --reverse")
    benchmark_loop(stdout, stderr, !isempty(ARGS))
end
