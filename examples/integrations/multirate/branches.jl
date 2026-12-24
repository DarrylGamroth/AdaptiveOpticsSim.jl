# Run with --threads=2,0. Use a fresh process for each FFTW worker policy.
using AdaptiveOpticsSim.AlgorithmGraphs
using AdaptiveOpticsSim.Backends
using FFTW, LinearAlgebra, Test
include("Multirate.jl")
using .Multirate

const STOP = ModelTimestamp(10_000_000)
const MODE = "--native" in ARGS ? :native : :default

function budget!(fft, blas)
    FFTW.set_num_threads(fft)
    BLAS.set_num_threads(blas)
    @assert (FFTW.get_num_threads(), BLAS.get_num_threads()) == (fft, blas)
end

function products(sim)
    p, s = sim.owner.plant, sim.owner.state
    @assert graph_step_sequence(p.air) == 40
    @assert graph_step_sequence(p.wfs.detector) == 20
    @assert graph_step_sequence(p.science.graph) == graph_step_sequence(p.pyramid) == 59
    @assert isnothing(p.rates) || graph_step_sequence(p.rates) == 59
    @assert graph_step_sequence(p.camera.detector) == 1
    @assert s.updates == s.delivered == 19 && s.readout.sequence == 20
    @assert s.held == s.late == 0
    return (; command=s.applied, time=s.applied_ns, wfs=copy(sim.owner.readout_frame),
        image=copy(science_frame(sim)), counts=statistics(sim))
end

function trace!(sim)
    frames = Matrix{Float32}[]
    commands = Tuple{Int64,Float32}[]
    while !isnothing(next_event_time(sim))
        step_event!(sim)
        if graph_step_sequence(sim.owner.plant.wfs.detector) > length(frames)
            push!(frames, copy(sim.owner.readout_frame))
        end
        s = sim.owner.state
        if s.updates > length(commands)
            push!(commands, (s.applied_ns, s.applied))
        end
    end
    @assert length(frames) == 20 && length(commands) == 19
    return (; frames, commands, products=products(sim))
end

function check_branches(path, branch_scheduling)
    ref = prepare_simulation(; path, resolution=128)
    expected = trace!(ref)
    sim = prepare_simulation(; path, resolution=128, branch_workers=2, branch_scheduling)
    profile = graph_execution_policy(sim.owner.plant.rates).profile
    @test isnothing(profile) == (branch_scheduling !== :ranked)
    @test iszero(graph_step_sequence(sim.owner.plant.pyramid))
    @test trace!(sim) == expected
    reset_simulation!(sim)
    @test graph_execution_policy(sim.owner.plant.rates).scheduling === branch_scheduling
    @test graph_execution_policy(sim.owner.plant.rates).profile === profile
    run_until!(sim, ModelTimestamp(650_000))
    @test step_event!(sim) == ModelTimestamp(700_000)
    run_until!(sim, STOP)
    @test products(sim) == expected.products
    reset_simulation!(sim)
    reset_simulation!(ref)
    run_until!(ref, STOP)
    reset_simulation!(ref)
    # Proper allocates entrance and propagation scratch on first use after
    # reconstruction. Charge both first uses, then compare the warmed interval.
    serial_bytes = @allocated run_until!(ref, STOP)
    branch_bytes = @allocated run_until!(sim, STOP)
    @test branch_bytes == serial_bytes
    path === :native && @test iszero(branch_bytes)
    reset_simulation!(sim)
    step_event!(sim)
    @test (@allocated run_until!(sim, STOP)) == 0
    @test products(sim) == expected.products
    @test FFTW.get_num_threads() == BLAS.get_num_threads() == 1

    # Inject a stopped child on each lane. The other branch must drain before
    # failure is published. Recover through the normal cold reset path.
    for name in (:pyramid_rate, :science_rate)
        reset_simulation!(sim)
        step_event!(sim)
        p = sim.owner.plant
        failed, peer = name === :pyramid_rate ?
            (p.pyramid, p.science.graph) : (p.science.graph, p.pyramid)
        failed.state.failed = true
        err = try
            step_event!(sim)
            nothing
        catch cause
            cause
        end
        @test err isa SimulationError
        @test err.cause isa AlgorithmGraphs.ThreadedNodeError
        @test err.cause.cause.ex isa AlgorithmGraphError
        @test simulation_failure(sim).operation === name
        @test simulation_failure(sim).occurrence == 2
        @test simulation_time(sim) == ModelTimestamp(0)
        @test next_event_time(sim) == ModelTimestamp(250_000)
        @test graph_step_sequence(peer) == 2
        @test graph_step_sequence(p.rates) == 1
        @test graph_failed(p.rates) && !graph_step_pending(p.rates)
        @test_throws ArgumentError step_event!(sim)
        @test_throws ErrorException science_frame(sim)
        @test_throws ErrorException statistics(sim)
        reset_simulation!(sim)
        @test trace!(sim) == expected
    end
end

function check_branch_trace(; kwargs...)
    sim = prepare_simulation(; trace_frames=64, trace_events=512, kwargs...)
    run_until!(sim, STOP)
    observed = products(sim)
    profile = Multirate.resource_profile(sim)
    rates = profile.profiles.rates
    @test rates.activations == rates.trace.completed == 59
    @test all(f -> length(f.nodes) == 2 && all(n -> n.published > 0, f.nodes),
        rates.trace.frames)
    @test profile.profiles.pyramid.activations == profile.profiles.science.activations == 59
    @test isnothing(profile.profiles.pyramid.trace) && isnothing(profile.profiles.science.trace)
    reset_simulation!(sim)
    run_until!(sim, STOP)
    @test products(sim) == observed
end

function check_budgets()
    @test_throws ArgumentError prepare_simulation(branch_workers=3)
    @test_throws ArgumentError prepare_simulation(branch_scheduling=:ready)
    independent = [prepare_simulation(; seed=i) for i in 1:2]
    for (fft, blas) in ((2, 1), (1, 2))
        budget!(fft, blas)
        @test_throws ArgumentError run_until!(independent, STOP; workers=2)
        @test all(isnothing ∘ simulation_time, independent)
        @test (FFTW.get_num_threads(), BLAS.get_num_threads()) == (fft, blas)
    end
    budget!(1, 1)
    runs = [prepare_simulation(branch_workers=2, seed=i) for i in 1:2]
    @test_throws ArgumentError run_until!(runs, STOP; workers=2)
    @test all(isnothing ∘ simulation_time, runs)
    @test run_until!(runs, STOP) == [STOP, STOP]
    sim = first(runs)
    ticket = step_graph_async!(sim.owner.plant.rates)
    @test_throws SimulationError reset_simulation!(sim)
    wait_graph_step!(ticket)
    reset_simulation!(sim)
    @test isnothing(simulation_failure(sim))
    @test step_event!(sim) == ModelTimestamp(0)
end

function compare(result, ref, exact)
    @assert result.time == ref.time && result.counts == ref.counts
    @assert isapprox(result.command, ref.command; atol=2e-11)
    @assert isapprox(result.wfs, ref.wfs; rtol=8e-4)
    @assert isapprox(result.image, ref.image; rtol=8e-4)
    exact && @assert result == ref
end

function validate!(sim, truth, exact)
    reset_simulation!(sim)
    t = trace!(sim)
    @assert all(isapprox(a, b; rtol=8e-4) for (a, b) in zip(t.frames, truth.frames))
    @assert all(a[1] == b[1] && isapprox(a[2], b[2]; atol=2e-11)
        for (a, b) in zip(t.commands, truth.commands))
    compare(t.products, truth.products, exact)
    exact && @assert t == truth
end

function check_rate_budget(path, resolution)
    truth = trace!(prepare_simulation(; path, resolution))
    budget = AlgorithmGraphs.GraphCPUBudget
    candidates = (budget(), budget(workers=2), budget(fftw_threads=2))
    choice = Multirate.tune_rate_budget(candidates; resolution, path,
        max_cores=2, max_graph_bytes=64 * 1024^2)
    @test choice.budget in candidates
    @test FFTW.get_num_threads() == BLAS.get_num_threads() == 1
    AlgorithmGraphs.with_graph_budget(choice) do
        @test_throws ArgumentError prepare_simulation(; path, resolution,
            branch_workers=2, branch_budget=choice)
        sim = prepare_simulation(; path, resolution, branch_budget=choice)
        @test Multirate.Simulations.simulation_workers(sim.owner) == choice.budget.workers
        @test iszero(graph_step_sequence(sim.owner.plant.rates))
        exact = choice.budget.fftw_threads == 1
        run_until!(sim, STOP)
        compare(products(sim), truth.products, exact)
        validate!(sim, truth, exact)
        @test sim.owner.plant.branch_budget === choice
    end
    @test FFTW.get_num_threads() == BLAS.get_num_threads() == 1
end

function trial!(sim, truth, exact)
    reset = @timed reset_simulation!(sim)
    data = @timed run_until!(sim, STOP)
    @assert data.value == STOP
    compare(products(sim), truth.products, exact)
    return (data.time * 1e3, data.bytes, data.gctime * 1e3, reset.time * 1e3, reset.bytes)
end

function preparation_samples(resolution)
    for round in 1:5
        for workers in (isodd(round) ? (1, 2) : (2, 1))
            data = @timed prepare_simulation(; resolution, branch_workers=workers)
            println(stderr, "prepare ", (round, workers, data.time * 1e3,
                data.bytes, Base.summarysize(data.value)))
        end
    end
end

function experiment(io, resolution, reps; paired=false)
    # Rebuild each policy separately. FFTW thread counts can change the
    # concrete Pyramid workspace layout, including on the 256 grid.
    pair = ((:serial, 1, 1), (:branches, 1, 1))
    cases = paired ? pair : (pair..., (:fftw, 2, 1), (:blas, 1, 2), (:both, 2, 2))
    runs = map(cases) do (label, fft, blas)
        budget!(fft, blas)
        prepare_simulation(; resolution, seed=17, branch_workers=label === :branches ? 2 : 1)
    end
    budget!(1, 1)
    truth = trace!(first(runs))
    for (sim, (label, fft, blas)) in zip(runs, cases)
        budget!(fft, blas)
        validate!(sim, truth, label === :branches)
        trial!(sim, truth, label === :branches)
    end
    paired && preparation_samples(resolution)
    for round in 1:reps
        for i in eachindex(cases)
            j = mod1(round + (isodd(round) ? i - 1 : 1 - i), length(cases))
            label, fft, blas = cases[j]
            budget!(fft, blas)
            data = trial!(runs[j], truth, label === :branches)
            println(io, join((MODE, resolution, round, i, label, fft, blas, data...), ','))
        end
        flush(io)
    end
end

function main()
    Threads.nthreads(:default) >= 2 || error("run with --threads=2,0")
    Backends.configure_fftw_threading!(MODE)
    fft, blas = FFTW.get_num_threads(), BLAS.get_num_threads()
    try
        budget!(1, 1)
        if "--benchmark" in ARGS || "--paired" in ARGS
            println("mode,width,round,order,policy,fft,blas,ms,bytes,gc_ms,reset_ms,reset_bytes")
            if "--paired" in ARGS
                experiment(stdout, 128, 200; paired=true)
                println(stderr, "process peak RSS in bytes ", Sys.maxrss())
            else
                for (n, reps) in ((8, 50), (128, 20), (256, 15))
                    experiment(stdout, n, reps)
                end
            end
        else
            @testset "CPU optical branches" begin
                check_budgets()
                check_branch_trace(; branch_workers=2, branch_scheduling=:ranked)
                fixed = Multirate.tune_rate_budget((AlgorithmGraphs.GraphCPUBudget(),);
                    resolution=8, max_cores=1, max_graph_bytes=64 * 1024^2)
                AlgorithmGraphs.with_graph_budget(fixed) do
                    check_branch_trace(; branch_budget=fixed)
                end
                # The 256² Pyramid can change the tile owner type when
                # the FFT team changes. Replay must bind the chosen layout.
                check_rate_budget(:native, 256)
                check_rate_budget(:proper, 128)
                for schedule in (:levels, :ready, :ranked)
                    check_branches(:native, schedule)
                    check_branches(:proper, schedule)
                end
            end
        end
    finally
        budget!(fft, blas)
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && main()
