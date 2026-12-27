using Test
using AdaptiveOpticsSim.AlgorithmGraphs
using AdaptiveOpticsSim.Optics
using FFTW
using LinearAlgebra
import Proper
include("Multirate.jl")
using .Multirate
const M = Multirate
include("../filter_graph_algorithms/s4_pyramid.jl")
include("sample_times.jl")
include("rate_costs.jl")
include("cost_tests.jl")
include("decision_cache.jl")
include("decision_tests.jl")
include("campaign_costs.jl")
include("placement_costs.jl")
include("instruments/device_session.jl")
include("campaign_tests.jl")

BLAS.set_num_threads(1)
FFTW.set_num_threads(1)

struct ClockCheck end
M.Simulations.execute_event!(::ClockCheck, event) = nothing

function boundaries(t, stop; limits=Limits())
    horizon = ModelTimestamp(stop)
    M.validate(t, horizon, limits)
    sim = M.Simulations.prepare_simulation(ClockCheck(), M.operations(t);
        horizon, limits=M.schedule_limits(limits))
    times = Int64[]
    while !isnothing(next_event_time(sim))
        push!(times, model_nanoseconds(step_event!(sim)))
    end
    return times
end

@testset "Bounded model-time calendar" begin
    # Independent enumeration in microseconds, including offsets after cycle wrap.
    for stop in (0, 499, 500, 700, 10_000, 10_050, 20_000, 24_999)
        expected = [1000t for t in 0:stop if t == stop || t % 250 == 0 ||
            (t >= 550 && t % 500 in (50, 100, 150, 200))]
        @test boundaries(Timing(), 1000stop) == expected
    end
    shifted = Timing(science=PeriodicSchedule(period_ns=1_000_000, phase_ns=2_101_000),
        science_exposure=ModelDuration(800_000))
    times = boundaries(shifted, 3_150_000)
    @test 101_000 ∉ times && 1_101_000 ∉ times
    @test 2_101_000 in times && 2_901_000 in times && 3_101_000 in times
    coprime = Timing(science=PeriodicSchedule(period_ns=1_000_003, phase_ns=1),
        science_exposure=ModelDuration(77))
    @test boundaries(coprime, 300_000; limits=Limits(entries=7)) ==
        [0, 1, 78, 250_000, 300_000]
    huge = Timing(science=PeriodicSchedule(period_ns=typemax(Int64)),
        science_exposure=ModelDuration(2))
    @test boundaries(huge, 3) == [0, 2, 3]
    @test_throws ArgumentError boundaries(Timing(), 500_000; limits=Limits(bytes=1))
    @test_throws ArgumentError boundaries(Timing(), 500_000; limits=Limits(windows=1))
    @test_throws ArgumentError boundaries(Timing(processing=ModelDuration(500_000)), 1)
    @test_throws ArgumentError boundaries(Timing(science_exposure=ModelDuration(0)), 1)
    @test_throws AlgorithmGraphError boundaries(Timing(), typemax(Int64))
end

@testset "Half-open integration and a single noiseless detector read" begin
    rate = zeros(Float32, 2, 2)
    for (change, expected) in ((700_000, 11), (750_000, 10))
        exp = M.prepare_exposure(rate, ModelDuration(500_000), 0.1)
        M.start!(exp, 500_000)
        fill!(rate, 10_000)
        M.accumulate!(exp, rate, change)
        fill!(rate, 30_000)
        @test M.finish!(exp, rate, 1_000_000) ≈ fill(expected, 2, 2)
        @test graph_step_sequence(exp.detector) == 1
    end
    exp = M.prepare_exposure(rate, ModelDuration(800_000), 0.1)
    M.start!(exp, 100_000)
    M.accumulate!(exp, fill!(rate, 10_000), 400_000)
    M.accumulate!(exp, fill!(rate, 20_000), 800_000)
    @test_throws ErrorException M.finish!(exp, rate, 899_999)
    @test M.finish!(exp, fill!(rate, 40_000), 900_000) ≈ fill(15, 2, 2)
end

const STOP = ModelTimestamp(10_000_000)
frame(e) = graph_output(e.detector, Val(:frame))
allocated_run(sim) = @allocated run_until!(sim, STOP)

# Independent fixed 50 μs loop for the nominal clocks. Use the same two
# scientific operators, but compute the mirror, integration, I4Q and feedback
# directly. The previous measurement first affects subinterval 4 of each frame.
function direct_trace(calibration; adoption=:exact)
    air = M.prepare_atmosphere(Timing(), 17)
    opd = zeros(Float32, 8, 8)
    pyramid = M.prepare_pyramid(opd)
    demands = Float32[]
    command_ns = Int64[]
    frame_ns = Int64[]
    frames = Matrix{Float32}[]
    residuals = Matrix{Float32}[]
    science = zeros(8, 8)
    # Direct unitary DFT on the intersample-centred grid, independent of FFTW.
    x = collect(-3.5:3.5)
    fourier = cispi.(-2 .* (x * x') ./ 8) ./ sqrt(8)
    amplitude = sqrt(2e8 / 64) .* [i^2 + j^2 <= 16 for i in x, j in x]
    signal = zeros(Float32, 4, 2)
    applied = 0f0
    for k in 1:20
        counts = zeros(Float64, 4, 4)
        for tick in 0:9
            if tick in (0, 5)
                step_graph!(air)
            end
            if k > 1 && tick == (adoption == :exact ? 4 : 5)
                applied = last(demands)
                push!(command_ns, ((k - 1) * 10 + tick) * 50_000)
            end
            atmosphere = graph_output(air, Val(:opd))
            for j in 1:8, i in 1:8
                opd[i, j] = atmosphere[i, j] + applied * Float32((2i - 9) / 7)
            end
            step_graph!(pyramid)
            counts .+= graph_output(pyramid, Val(:rate)) .* 50e-6
            field = amplitude .* cispi.(2 .* Float64.(opd) ./ 750e-9)
            science .+= abs2.(fourier * field * fourier) .* 50e-6
        end
        push!(residuals, copy(opd))
        push!(frames, Float32.(counts))
        push!(frame_ns, k * 10 * 50_000)
        AOSFGAPyramid.direct_s4_signal!(signal, zeros(Float32, 1),
            permutedims(last(frames)), calibration.reference, ones(Float32, 4, 2))
        residual = sum(vec(calibration.matrix) .* vec(signal))
        push!(demands, applied - 0.4f0 * residual)
    end
    return (; demands, frames, residuals, science, command_ns, frame_ns)
end

@testset "Serial trajectory and independent feedback oracle" begin
    for adoption in (:exact, :next_source)
        sim = prepare_simulation(Timing(; adoption))
        ref = direct_trace(sim.owner.calibration; adoption)
        @test isnothing(simulation_time(sim))
        @test isnothing(science_frame(sim))
        @test next_event_time(sim) == ModelTimestamp(0)
        for k in 1:20
            stop = ModelTimestamp(500_000k)
            @test run_until!(sim, stop) == stop
            @test run_until!(sim, stop) == stop
            @test frame(sim.owner.plant.wfs) ≈ ref.frames[k] rtol=2e-5
            @test sim.owner.state.applied ≈ (k == 1 ? 0f0 : ref.demands[k-1]) atol=2e-13
            # At intermediate closes the next source sample is already active.
            if k < 20
                @test statistics(sim).readout_sequence == k
                run_until!(sim, ModelTimestamp(500_000k + 50_000))
                @test sim.owner.state.pending == k
                @test !sim.owner.state.released
                run_until!(sim, ModelTimestamp(500_000k + 150_000))
                @test sim.owner.state.released
                @test sim.owner.state.available_ns == 500_000k + 150_000
                effective = 500_000k + (adoption == :exact ? 200_000 : 250_000)
                run_until!(sim, ModelTimestamp(effective - 1))
                @test sim.owner.state.updates == k - 1
                run_until!(sim, ModelTimestamp(effective))
                @test sim.owner.state.effective_ns == 500_000k + 200_000
                @test sim.owner.state.applied_ns == effective
                @test sim.owner.state.updates == k
            end
        end
        @test graph_output(sim.owner.plant.composition, Val(:opd)) ≈ last(ref.residuals) atol=2e-12
        @test statistics(sim) == (; samples=40, wfs_frames=20, ready=19, updates=19,
            held=0, late=0, science_frames=1, readout_sequence=20, pending_command_sequence=0,
            partial_wfs=false, partial_science=false)
        @test isnothing(next_event_time(sim))
        @test_throws ArgumentError step_event!(sim)
        @test_throws ArgumentError run_until!(sim, ModelTimestamp(1))
        image = copy(science_frame(sim))
        @test sum(image) ≈ 1_625_000 rtol=2e-6
        @test image ≈ ref.science rtol=1e-5
        reset_simulation!(sim)
        @test allocated_run(sim) == 0
        @test science_frame(sim) == image
    end
end

@testset "Exclusive deadlines and resets" begin
    for (delay, updates, late) in ((99_999, 1, 0), (100_000, 0, 1), (100_001, 0, 1))
        s = prepare_simulation(Timing(readout=ModelDuration(delay)))
        run_until!(s, ModelTimestamp(800_000))
        @test s.owner.state.updates == updates
        @test s.owner.state.late == late
        @test s.owner.state.held == 1 - updates
    end
    missing = prepare_simulation(missing_sequence=1)
    run_until!(missing, ModelTimestamp(1_200_000))
    @test missing.owner.state.held == 1
    @test missing.owner.state.updates == 1
    @test missing.owner.state.applied_ns == 1_200_000

    sim = prepare_simulation()
    run_until!(sim, ModelTimestamp(500_000))
    @test_throws ErrorException M.deliver_frame!(sim.owner, 550_000, 2)
    @test_throws ErrorException M.deliver_frame!(sim.owner, 550_000, 3)
    fill!(sim.owner.readout_frame, NaN32)
    @test_throws SimulationError step_event!(sim)
    @test simulation_time(sim) == ModelTimestamp(500_000)
    failure = simulation_failure(sim)
    @test failure.phase == :decide && failure.operation == :measurement
    @test failure.timestamp == ModelTimestamp(550_000) && failure.occurrence == 1
    @test_throws ArgumentError step_event!(sim)
    @test_throws ArgumentError run_until!(sim, STOP)
    @test_throws ErrorException statistics(sim)
    @test_throws ErrorException science_frame(sim)
    reset_simulation!(sim)
    run_until!(sim, STOP)
    fresh = prepare_simulation()
    run_until!(fresh, STOP)
    @test sim.owner.state.applied == fresh.owner.state.applied
    @test frame(sim.owner.plant.camera) == frame(fresh.owner.plant.camera)
end

@testset "Cycle wrap, offsets and same-time delivery" begin
    sim = prepare_simulation(horizon=ModelTimestamp(10_050_000))
    run_until!(sim, STOP)
    @test sim.owner.state.opened == 21
    @test statistics(sim).readout_sequence == 20
    @test step_event!(sim) == ModelTimestamp(10_050_000)
    @test sim.owner.state.pending == 20
    @test statistics(sim).samples == 41
    @test statistics(sim).partial_wfs
    @test sim.owner.plant.wfs.cursor_ns == 10_050_000
    @test isnothing(next_event_time(sim))

    t = Timing(source=PeriodicSchedule(period_ns=125_000),
        science=PeriodicSchedule(period_ns=1_000_000, phase_ns=100_000),
        science_exposure=ModelDuration(800_000), readout=ModelDuration(0),
        processing=ModelDuration(0), application=ModelDuration(0))
    sim = prepare_simulation(t)
    run_until!(sim, ModelTimestamp(500_000))
    @test sim.owner.state.updates == 1
    @test sim.owner.state.applied_ns == 500_000
    @test sim.owner.state.opened == 2
    @test statistics(sim).samples == 5
    run_until!(sim, STOP)
    @test statistics(sim).science_frames == 10
    @test statistics(sim).samples == 80
    @test sum(frame(sim.owner.plant.camera)) ≈ 130_000 rtol=2e-6
end

@testset "Finite multi-rate resource profile" begin
    for path in (:native, :proper)
        control = prepare_simulation(; path)
        run_until!(control, STOP)
        sim = prepare_simulation(; path, trace_events=512, trace_frames=64)
        run_until!(sim, STOP)
        @test statistics(sim) == statistics(control)
        @test science_frame(sim) == science_frame(control)
        @test sim.owner.readout_frame == control.owner.readout_frame
        @test sim.owner.state.applied == control.owner.state.applied
        profile = M.resource_profile(sim)
        counts = Dict(op.name => op.count for op in profile.schedule.operations)
        @test counts[:sample] == profile.profiles.air.activations == 40
        @test counts[:close_wfs] == profile.profiles.wfs.activations == 20
        @test counts[:close_science] == profile.profiles.camera.activations == 1
        @test counts[:effective] == 19
        @test iszero(profile.schedule.dropped) && iszero(profile.host_bytes)
        @test all(g -> g.trace.completed == g.activations, profile.profiles)
        @test profile.profiles.mirror.inputs.command == sizeof(Float32)
        @test profile.profiles.wfs.outputs.frame == 16sizeof(Float32)
        reset_simulation!(sim)
        @test isempty(M.resource_profile(sim).profiles.air.trace.frames)
        # Proper initializes its scratch on the first event after reconstruction.
        reset_simulation!(control)
        fresh = allocated_run(control)
        @test allocated_run(sim) == fresh
        @test science_frame(sim) == science_frame(control)
        reset_simulation!(sim)
        step_event!(sim)
        @test allocated_run(sim) == 0
        @test science_frame(sim) == science_frame(control)
    end
end

@testset "Proper science prescription" begin
    sim = prepare_simulation(path=:proper)
    run_until!(sim, ModelTimestamp(700_000))
    science = sim.owner.plant.science
    ctx = Proper.RunContext(Matrix{ComplexF64})
    wf = Proper.prop_begin(1.0, 750e-9, 8; beam_diam_fraction=1.0, context=ctx)
    Proper.prop_multiply(wf, Float64.(pupil_amplitude(science.pupil)))
    Proper.prop_add_phase(wf, Float64.(opd_map(science.pupil)))
    Proper.prop_lens(wf, 2.0, ctx)
    Proper.prop_propagate(wf, 2.0, ctx)
    direct = first(Proper.prop_end(wf)) .* (2e8 / 64)
    @test science.rate ≈ direct rtol=1e-5
    run_until!(sim, STOP)
    @test statistics(sim).science_frames == 1
    @test sum(frame(sim.owner.plant.camera)) ≈ 1_625_000 rtol=2e-6
end

@testset "Physical metadata, retired windows and partial boundary failures" begin
    for fault in (:wrong, :stale, :corrupt, :close)
        sim = prepare_simulation()
        run_until!(sim, ModelTimestamp(500_000))
        s = sim.owner.state
        original = s.readout
        @test original.acquisition_identity == M.identity_for(1)
        if fault === :wrong
            s.readout = M.FGA.SampleMetadata(original; acquisition_identity=M.identity_for(2))
        elseif fault === :stale
            s.received = 1
        elseif fault === :corrupt
            s.readout = M.FGA.SampleMetadata(original; corrupted=true)
        else
            s.readout = M.FGA.SampleMetadata(original; timestamp_nanoseconds=499_999)
        end
        @test_throws SimulationError step_event!(sim)
        @test simulation_failure(sim).operation === :readout
        @test s.delivered == 0 && s.updates == 0
    end
    sim = prepare_simulation()
    run_until!(sim, ModelTimestamp(500_000))
    first_readout = sim.owner.state.readout
    step_event!(sim)
    @test_throws ErrorException M.deliver_frame!(sim.owner, 550_000, 1)
    run_until!(sim, ModelTimestamp(1_000_000))
    sim.owner.state.readout = first_readout
    @test_throws SimulationError step_event!(sim)
    @test simulation_failure(sim).occurrence == 2

    timing = Timing(science=PeriodicSchedule(period_ns=500_000))
    sim = prepare_simulation(timing)
    run_until!(sim, ModelTimestamp(250_000))
    fill!(sim.owner.plant.science.rate, NaN32)
    @test_throws SimulationError step_event!(sim)
    @test simulation_time(sim) == ModelTimestamp(250_000)
    @test simulation_failure(sim).operation === :close_science
    @test simulation_failure(sim).occurrence == 1
    @test_throws ErrorException statistics(sim)
    @test_throws ErrorException science_frame(sim)
    reset_simulation!(sim)
    run_until!(sim, ModelTimestamp(500_000))
    @test statistics(sim).wfs_frames == statistics(sim).science_frames == 1

    simultaneous = Timing(readout=ModelDuration(0), deadline=ModelDuration(500_000),
        processing=ModelDuration(0), application=ModelDuration(0))
    sim = prepare_simulation(simultaneous; missing_sequence=1)
    run_until!(sim, ModelTimestamp(1_000_000))
    @test statistics(sim).held == statistics(sim).updates == 1
    @test sim.owner.state.retired == 2
    @test sim.owner.state.applied_ns == 1_000_000
end

function recorded_clock(ns, port)
    return [CapturedModelTimestamp(ModelTimestamp(t), ModelDuration(2),
        (; port, sequence=i)) for (i, t) in enumerate(ns)]
end

@testset "Replay independent WFS and mirror recordings" begin
    owner = M.prepare_loop(Timing(), 17, :native, 0)
    ref = direct_trace(owner.calibration)
    clocks = (; close_wfs=recorded_clock(ref.frame_ns, 1),
        effective=recorded_clock(ref.command_ns, 2))
    operations = map(M.operations(Timing())) do op
        clock = get(clocks, op.name, op.clock)
        M.SimulationOperation(op.name, op.phase, clock; op.after, op.writes)
    end
    sim = M.Simulations.prepare_simulation(owner, operations; horizon=STOP)
    @test iszero(schedule_summary(sim).cycle_ns)
    for (k, t) in enumerate(ref.frame_ns)
        fill!(sim.owner.readout_frame, NaN32)
        @test run_until!(sim, ModelTimestamp(t)) == ModelTimestamp(t)
        @test sim.owner.readout_frame ≈ permutedims(ref.frames[k]) rtol=2e-5
        @test statistics(sim).readout_sequence == k
        if k <= length(ref.command_ns)
            run_until!(sim, ModelTimestamp(ref.command_ns[k]))
            @test sim.owner.state.applied_ns == ref.command_ns[k]
            @test sim.owner.state.applied ≈ ref.demands[k] atol=2e-13
        end
    end
    @test science_frame(sim) ≈ ref.science rtol=1e-5
    reset_simulation!(sim)
    @test allocated_run(sim) == 0
    @test science_frame(sim) ≈ ref.science rtol=1e-5
end

include("two_cameras.jl")

@testset "Two camera closes at a single boundary" begin
    sim = TwoCameras.prepare()
    for (k, fast) in enumerate((11, 8.5, 11, 20))
        run_until!(sim, ModelTimestamp(500_000k))
        @test frame(sim.owner.fast) ≈ fill(fast, 2, 2)
        @test graph_step_sequence(sim.owner.fast.detector) == k
        @test graph_step_sequence(sim.owner.slow.detector) == k ÷ 2
        if iseven(k)
            @test frame(sim.owner.slow) ≈ fill(k == 2 ? 19.5 : 31, 2, 2)
        end
    end
    reset_simulation!(sim)
    run_until!(sim, ModelTimestamp(2_000_000))
    @test frame(sim.owner.slow) ≈ fill(31, 2, 2)
    shifted = TwoCameras.prepare(first_change=210_000)
    run_until!(shifted, ModelTimestamp(500_000))
    @test !(frame(shifted.owner.fast) ≈ fill(11, 2, 2))
end

function replay_simulation(operation, records; missing=0, stop=1_200_000)
    owner = M.prepare_loop(Timing(), 17, :native, missing)
    ops = map(M.operations(Timing())) do op
        op.name === operation || return op
        return M.SimulationOperation(op.name, op.phase, records; op.after, op.writes)
    end
    return M.Simulations.prepare_simulation(owner, ops; horizon=ModelTimestamp(stop))
end

record(ns, port, sequence) = CapturedModelTimestamp(ModelTimestamp(ns),
    ModelDuration(2), (; port, sequence))

@testset "Sparse captures retain acquisition identity and boundary diagnostics" begin
    for (operation, records) in (
            (:effective, [record(700_000, 999, 1)]),
            (:effective, [record(700_000, 2, 99)]),
            (:effective, [record(700_000, 2, 1), record(701_000, 2, 1)]),
            (:effective, [record(700_000, 2, 1), record(1_200_000, 2, 1)]),
            (:close_wfs, [record(500_000, 2, 1)]),
            (:close_wfs, [record(500_000, 1, 2)]))
        sim = replay_simulation(operation, records)
        @test_throws SimulationError run_until!(sim, ModelTimestamp(1_200_000))
        failure = simulation_failure(sim)
        @test !isnothing(failure) && failure.operation === operation
    end
    for (product, operation, sequence) in ((:science, :integrate_science, 1),
            (:wfs, :integrate_wfs, 2))
        sim = prepare_simulation()
        run_until!(sim, ModelTimestamp(650_000))
        p = sim.owner.plant
        fill!(product === :science ? p.science.rate : p.wfs_rate, NaN32)
        try
            step_event!(sim)
            @test false
        catch err
            @test err isa SimulationError && err.cause isa ErrorException
            @test simulation_failure(sim) == err.failure
            @test err.failure.timestamp == ModelTimestamp(700_000)
            @test err.failure.operation === operation
            @test err.failure.occurrence == sequence
        end
        @test simulation_time(sim) == ModelTimestamp(650_000)
        @test_throws ErrorException statistics(sim)
        reset_simulation!(sim)
        @test run_until!(sim, STOP) == STOP
    end
    stop = ModelTimestamp(1_200_000)
    reference = prepare_simulation(; horizon=stop, missing_sequence=1)
    run_until!(reference, stop)
    sim = replay_simulation(:effective, [record(1_200_000, 2, 2)]; missing=1)
    for _ in 1:2
        run_until!(sim, stop)
        @test statistics(sim) == statistics(reference)
        @test sim.owner.state.applied == reference.owner.state.applied
        @test sim.owner.state.applied_ns == 1_200_000
        reset_simulation!(sim)
    end
end
