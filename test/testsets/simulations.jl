module SerialSimulationTests

using Test
using AdaptiveOpticsSim.AlgorithmGraphs
using AdaptiveOpticsSim.Simulations
import AdaptiveOpticsSim.Backends

const Entry = Tuple{Int64,Symbol,Int,UInt64}
Base.@kwdef mutable struct Recorder
    events::Vector{Entry} = Entry[]
    boundaries::Vector{Int64} = Int64[]
    fail::Symbol = :none
end

function Simulations.execute_event!(r::Recorder, event)
    event.operation === r.fail && error("injected operation failure")
    push!(r.events, (model_nanoseconds(event.timestamp), event.operation,
        event.index, event.occurrence))
end

function Simulations.finish_boundary!(r::Recorder, stamp, final)
    r.fail === :boundary && error("injected boundary failure")
    push!(r.boundaries, model_nanoseconds(stamp))
end

function Simulations.reset_simulation_state!(r::Recorder)
    r.fail === :reset && error("injected reset failure")
    empty!(r.events)
    empty!(r.boundaries)
end

clock(p, start=0) = PeriodicSchedule(period_ns=p, phase_ns=start)
op(name, p, start=0; kwargs...) = SimulationOperation(name, :finish, clock(p, start); kwargs...)
prepare(ops; stop=32, limits=ScheduleLimits()) =
    prepare_simulation(Recorder(), ops; horizon=ModelTimestamp(stop), limits)

@testset "Measured activations, boundary ordering and overflow" begin
    operations = (op(:fast, 2, 2), op(:slow, 4, 4))
    horizon = ModelTimestamp(8)
    prepare_trace(n) = prepare_simulation(Recorder(), operations; horizon, trace_events=n)
    @test_throws ArgumentError prepare_trace(-1)
    for capacity in (0, 4, 11)
        sim = prepare_trace(capacity)
        run_until!(sim, horizon)
        p = Simulations.simulation_profile(sim)
        @test map(o -> o.count, p.operations) == [4, 2]
        @test map(o -> o.hz, p.operations) == [5e8, 2.5e8]
        @test length(p.events) == capacity
        @test p.dropped == (capacity == 4 ? 7 : 0)
        @test all(e -> !e.failed && e.start <= e.finish, p.events)
        if capacity == 11
            @test map(e -> e.location.operation, p.events[end-2:end]) ==
                [:fast, :slow, :finish_boundary]
        end
        reset_simulation!(sim)
        @test isempty(Simulations.simulation_profile(sim).events)
    end
    sim = prepare_trace(12)
    sim.owner.fail = :slow
    @test_throws SimulationError run_until!(sim, horizon)
    p = Simulations.simulation_profile(sim)
    @test last(p.events).failed && last(p.events).location == simulation_failure(sim)
    @test map(o -> o.count, p.operations) == [2, 0]
    @test all(o -> isnothing(o.hz), p.operations)
end

@testset "Merged model time and independent operation ordinals" begin
    # Compare all actions, including inactive offsets in early cycles, against
    # direct enumeration. A small entry limit forces the same finite trajectory.
    for start in (0, 1, 17, 113), stop in (0, 1, 13, 32, 99)
        ops = (op(:slow, 13, start), op(:fast, 7), op(:other, 7),
            SimulationOperation(:open, :start, clock(7)))
        expected = Entry[]
        for t in 0:stop
            if t >= start && (t - start) % 13 == 0
                push!(expected, (t, :slow, 1, 1 + div(t - start, 13)))
            end
            if t % 7 == 0
                k = 1 + div(t, 7)
                push!(expected, (t, :fast, 2, k), (t, :other, 3, k))
                t < stop && push!(expected, (t, :open, 4, k))
            end
        end
        sim = prepare(ops; stop)
        @test schedule_summary(sim).cycle_ns == 91
        @test isnothing(simulation_time(sim))
        run_until!(sim, ModelTimestamp(stop ÷ 2))
        run_until!(sim, ModelTimestamp(stop ÷ 2))
        @test run_until!(sim, ModelTimestamp(stop)) == ModelTimestamp(stop)
        @test sim.owner.events == expected
        @test sim.owner.boundaries == unique([0; first.(expected); stop])
        @test isnothing(next_event_time(sim))
        @test_throws ArgumentError step_event!(sim)
        @test_throws ArgumentError run_until!(sim, ModelTimestamp(stop + 1))
        if stop <= 32
            finite = prepare(ops; stop, limits=ScheduleLimits(entries=18))
            @test iszero(schedule_summary(finite).cycle_ns)
            run_until!(finite, ModelTimestamp(stop))
            @test finite.owner.events == expected
            @test finite.owner.boundaries == sim.owner.boundaries
        end
    end
    delayed = prepare((op(:a, 1, typemax(Int64) - 1),); stop=typemax(Int64))
    @test step_event!(delayed) == ModelTimestamp(0)
    @test step_event!(delayed) == ModelTimestamp(typemax(Int64) - 1)
    @test step_event!(delayed) == ModelTimestamp(typemax(Int64))
    @test last(delayed.owner.events)[4] == 2
    @test_throws ArgumentError run_until!(delayed, ModelTimestamp(0))
    huge = prepare((op(:a, typemax(Int64)), op(:b, 2)); stop=3)
    @test iszero(schedule_summary(huge).cycle_ns)
    run_until!(huge, ModelTimestamp(3))
    @test huge.owner.boundaries == [0, 2, 3]
end

@testset "Tie ordering, declarations and bounded preparation" begin
    ops = (op(:b, 10; after=(:a,)), op(:c, 10), op(:a, 10),
        SimulationOperation(:start, :start, clock(10)),
        SimulationOperation(:deliver, :deliver, clock(10)))
    sim = prepare(ops)
    step_event!(sim)
    @test getindex.(sim.owner.events, 2) == [:c, :a, :b, :deliver, :start]
    @test_throws ArgumentError prepare(())
    @test_throws ArgumentError prepare((op(:a, 2), op(:a, 3)))
    @test_throws ArgumentError prepare((op(:a, 2; after=(:missing,)),))
    @test_throws ArgumentError prepare((op(:a, 2; after=(:b,)), op(:b, 3; after=(:a,))))
    @test_throws ArgumentError prepare((op(:a, 2; after=(:start,)), ops[4]))
    @test_throws ArgumentError prepare((op(:a, 2; writes=(:dm,)), op(:b, 3; writes=(:dm,))))
    @test_throws ArgumentError SimulationOperation(:a, :unknown, clock(2))
    @test_throws ArgumentError prepare(ops; limits=ScheduleLimits(entries=4))
    bytes = schedule_summary(sim).payload_bytes
    @test_throws ArgumentError prepare(ops; limits=ScheduleLimits(bytes=bytes - 1))
    @test schedule_summary(prepare(ops; limits=ScheduleLimits(bytes=bytes))) ==
        schedule_summary(sim)
end

mutable struct Counter
    count::Int
end
Simulations.reset_simulation_state!(r::Counter) = (r.count = 0)
function Simulations.execute_event!(r::Counter, event)
    if event.operation === :command
        @assert model_time_provenance(event.capture) == (port=2, sequence=event.occurrence)
        @assert model_time_uncertainty(event.capture) == ModelDuration(4)
    elseif event.operation === :frame
        @assert model_time_provenance(event.capture) == 10 + event.occurrence
        @assert isnothing(model_time_uncertainty(event.capture))
    else
        @assert isnothing(event.capture)
    end
    r.count += 1
end
allocated_run(sim, stop) = @allocated run_until!(sim, stop)

@testset "Private captured clocks, provenance, uncertainty and replay" begin
    frames = [CapturedModelTimestamp(ModelTimestamp(t), nothing, i + 10)
        for (i, t) in enumerate((1, 6, 9, 21))]
    commands = [CapturedModelTimestamp(ModelTimestamp(t), ModelDuration(4),
        (; port=2, sequence=i)) for (i, t) in enumerate((6, 9, 20))]
    streams = (op(:sample, 5), SimulationOperation(:command, :apply, commands),
        SimulationOperation(:frame, :finish, frames))
    horizon = ModelTimestamp(20)
    sim = prepare_simulation(Counter(0), streams; horizon)
    bytes = schedule_summary(sim).payload_bytes
    @test_throws ArgumentError prepare(streams; stop=20, limits=ScheduleLimits(bytes=bytes - 1))
    @test_throws ArgumentError prepare((SimulationOperation(:x, :finish, empty(frames)),))
    for invalid in (reverse(frames), frames[[1, 1]])
        @test_throws AlgorithmGraphError prepare((SimulationOperation(:x, :finish, invalid),))
    end
    commands[1] = commands[2]
    empty!(frames)
    @test run_until!(sim, ModelTimestamp(8)) == ModelTimestamp(6)
    @test sim.owner.count == 5
    @test next_event_time(sim) == ModelTimestamp(9)
    run_until!(sim, horizon)
    @test sim.owner.count == 11
    reset_simulation!(sim)
    @test allocated_run(sim, horizon) == 0
    @test sim.owner.count == 11
end

@testset "Failures at a tie and during recovery" begin
    sim = prepare((op(:a, 4), op(:b, 4)))
    step_event!(sim)
    sim.owner.fail = :b
    try
        step_event!(sim)
        @test false
    catch err
        @test err isa SimulationError
        @test err.cause isa ErrorException
        @test err.failure == simulation_failure(sim)
        @test occursin("occurrence 2", sprint(showerror, err))
    end
    @test simulation_failure(sim) == Simulations.SimulationFailure(
        ModelTimestamp(4), :finish, :b, 2, 2)
    @test simulation_time(sim) == ModelTimestamp(0)
    @test next_event_time(sim) == ModelTimestamp(4)
    @test_throws ArgumentError step_event!(sim)
    sim.owner.fail = :reset
    @test_throws SimulationError reset_simulation!(sim)
    @test simulation_failure(sim).phase === :reset
    @test_throws ArgumentError run_until!(sim, ModelTimestamp(32))
    sim.owner.fail = :boundary
    reset_simulation!(sim)
    @test_throws SimulationError step_event!(sim)
    @test isnothing(simulation_time(sim))
    @test simulation_failure(sim).phase === :boundary
    sim.owner.fail = :none
    reset_simulation!(sim)
    @test isnothing(simulation_failure(sim))
    run_until!(sim, ModelTimestamp(32))
    @test length(sim.owner.events) == 18
end

mutable struct EventCount
    actions::Int
    captures::Int
end

function Simulations.execute_event!(r::EventCount, event)
    r.actions += 1
    if !isnothing(event.capture)
        @assert model_time_provenance(event.capture) == event.occurrence
        r.captures += 1
    end
    return nothing
end

function Simulations.reset_simulation_state!(r::EventCount)
    r.actions = r.captures = 0
end

@testset "Large mixed schedules and eligible declarations" begin
    for (n, recorded) in ((33, (33,)), (40, ()), (40, (1,)), (40, (20,)),
            (40, (40,)), (40, (2, 39)))
        ops = ntuple(n) do i
            name = Symbol(:operation, i)
            if i in recorded
                captures = [CapturedModelTimestamp(ModelTimestamp(k), ModelDuration(1),
                    isodd(i) ? Int32(k) : Int64(k)) for k in 1:5]
                return SimulationOperation(name, :finish, captures)
            end
            return op(name, 10)
        end
        stop = ModelTimestamp(50)
        sim = prepare_simulation(EventCount(0, 0), ops; horizon=stop)
        run_until!(sim, stop)
        reset_simulation!(sim)
        @test allocated_run(sim, stop) == 0
        @test sim.owner.actions == 6n - length(recorded)
        @test sim.owner.captures == 5length(recorded)
    end

    for third in (clock(20, 30), [CapturedModelTimestamp(ModelTimestamp(30), nothing, 1)])
        ops = (op(:a, 10; after=(:c,)), op(:b, 10),
            SimulationOperation(:c, :finish, third), op(:d, 10; after=(:a,)))
        sim = prepare(ops; stop=40)
        for _ in 1:2
            run_until!(sim, ModelTimestamp(40))
            for t in 0:10:40
                actual = [e[2] for e in sim.owner.events if first(e) == t]
                @test actual == (t == 30 ? [:b, :c, :a, :d] : [:a, :b, :d])
            end
            reset_simulation!(sim)
        end
    end
end

@testset "Independent trajectories and joined failures" begin
    stop = ModelTimestamp(32)
    runs = [prepare((op(:sample, i),)) for i in 2:6]
    @test_throws ArgumentError run_until!(runs, stop; workers=0)
    @test_throws ArgumentError run_until!(runs, stop; workers=Threads.nthreads(:default) + 1)
    @test_throws ArgumentError run_until!([runs[1], runs[1]], stop)
    another = prepare_simulation(runs[1].owner, (op(:other, 2),); horizon=stop)
    @test_throws ArgumentError run_until!([runs[1], another], stop)
    short = prepare((op(:sample, 2),); stop=3)
    @test_throws ArgumentError run_until!([runs[1], short], stop)
    @test all(sim -> isnothing(simulation_time(sim)), runs)
    reference = run_until!(runs, stop)
    logs = [copy(run.owner.events) for run in runs]
    foreach(reset_simulation!, runs)
    workers = Backends._cpu_worker_limit(2)
    run_until!(runs, ModelTimestamp(13); workers)
    @test run_until!(runs, stop; workers) == reference
    @test [run.owner.events for run in runs] == logs
    foreach(reset_simulation!, runs)
    runs[1].owner.fail = :sample
    if workers > 1
        @test_throws CompositeException run_until!(runs, stop; workers)
        @test simulation_time(runs[2]) == simulation_time(runs[4]) == stop
    else
        @test_throws SimulationError run_until!(runs, stop; workers)
    end
    @test simulation_failure(runs[1]).operation === :sample
    runs[1].owner.fail = :none
    foreach(reset_simulation!, runs)
    @test run_until!(runs, stop; workers) == reference
    @test [run.owner.events for run in runs] == logs
end

end
