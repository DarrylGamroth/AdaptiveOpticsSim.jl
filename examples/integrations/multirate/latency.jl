# Linux-only diagnostic for the 128² phase 5.3 loop. Use a separate process.
include("branches.jl")

struct Interval
    start::UInt64
    stop::UInt64
    cpu::Int
    tid::Int
    migrated::Bool
end

const RECORD = !("--control" in ARGS)
const PYRAMID = Vector{Interval}(undef, 59)
const SCIENCE = similar(PYRAMID)
const EVENTS = Vector{Interval}(undef, 256)
const EVENT_FOR_RATE = zeros(Int, 59)
const EVENT_COUNT = Ref(0)

tid() = Int(ccall(:gettid, Cint, ()))

function thread_time_ns()
    t = Ref{NTuple{2,Clong}}()
    # Linux CLOCK_THREAD_CPUTIME_ID
    ccall(:clock_gettime, Cint, (Cint, Ref{NTuple{2,Clong}}), 3, t) == 0 ||
        error("thread clock failed")
    return t[][1] * 1_000_000_000 + t[][2]
end

@inline function observe!(f, intervals, i, owner)
    id = tid()
    start = time_ns()
    cpu = thread_time_ns()
    result = f(owner)
    elapsed = thread_time_ns() - cpu
    stop = time_ns()
    intervals[i] = Interval(start, stop, elapsed, id, id != tid())
    return result
end

# Specialize only the two fixture adapters defined in this executable.
function observe_rate!(owner, records)
    RECORD || return owner.advance!(owner.branch)
    i = Int(graph_step_sequence(owner.graph)) + 1
    return observe!(owner.advance!, records, i, owner.branch)
end
AlgorithmGraphs.step_graph_node!(owner::Multirate.RateBranch{typeof(step_graph!)}) =
    observe_rate!(owner, PYRAMID)
AlgorithmGraphs.step_graph_node!(
    owner::Multirate.RateBranch{typeof(Multirate.propagate_science!)}) =
    observe_rate!(owner, SCIENCE)

function observed_loop!(sim)
    RECORD || return run_until!(sim, STOP)
    i = 0
    graph = sim.owner.plant.rates
    while !isnothing(next_event_time(sim))
        i += 1
        previous = graph_step_sequence(graph)
        observe!(step_event!, EVENTS, i, sim)
        if graph_step_sequence(graph) > previous
            EVENT_FOR_RATE[previous + 1] = i
        end
    end
    EVENT_COUNT[] = i
    return simulation_time(sim)
end

measure_loop!(sim) = @timed observed_loop!(sim)

# Runnable time spent waiting for CPU, sampled outside the timed interval.
function run_wait_ns(ids)
    return sum(ids) do id
        fields = split(read("/proc/self/task/$id/schedstat", String))
        parse(Int, fields[2])
    end
end

duration(t) = Int(t.stop - t.start)
function worst_refresh()
    i = argmax(j -> duration(EVENTS[EVENT_FOR_RATE[j]]), eachindex(PYRAMID))
    event, p, s = EVENTS[EVENT_FOR_RATE[i]], PYRAMID[i], SCIENCE[i]
    @assert all(eachindex(PYRAMID)) do j
        e, a, b = EVENTS[EVENT_FOR_RATE[j]], PYRAMID[j], SCIENCE[j]
        e.start <= min(a.start, b.start) <= max(a.stop, b.stop) <= e.stop
    end
    # The two branches have no successor. The event starts before composition.
    lag = Int(s.start) - Int(p.start)
    after = Int(event.stop - max(p.stop, s.stop))
    events = view(EVENTS, 1:EVENT_COUNT[])
    return (i, duration(event), Int(min(p.start, s.start) - event.start), lag,
        duration(p), p.cpu, duration(s), s.cpu, after, Int(p.tid == s.tid),
        Int(event.migrated || p.migrated || s.migrated), maximum(duration, events),
        sum(duration, events), sum(duration, PYRAMID), sum(t -> t.cpu, PYRAMID),
        sum(duration, SCIENCE), sum(t -> t.cpu, SCIENCE))
end

function diagnose(io)
    Sys.islinux() && Threads.nthreads(:default) == 2 || error("use Linux and --threads=2,0")
    Backends.configure_fftw_threading!(:default)
    budget!(1, 1)
    ids = zeros(Int, 2)
    Threads.@threads :static for i in 1:2
        ids[i] = tid()
    end
    expected = trace!(prepare_simulation(resolution=128))
    runs = map((:levels, :ready)) do branch_scheduling
        prepare_simulation(; resolution=128, branch_workers=2, branch_scheduling)
    end
    println(io, "round,order,scheduling,ms,bytes,gc_ms,run_wait_ns,refresh,event_ns," *
        "before_ns,science_lag_ns,pyramid_ns,pyramid_cpu_ns,science_ns,science_cpu_ns," *
        "after_ns,same_thread,migrated,max_event_ns,events_ns,all_pyramid_ns," *
        "all_pyramid_cpu_ns,all_science_ns,all_science_cpu_ns")
    for round in -4:200
        for (order, j) in enumerate(isodd(round) ? (1, 2) : (2, 1))
            sim = runs[j]
            reset_simulation!(sim)
            wait0 = run_wait_ns(ids)
            data = measure_loop!(sim)
            waited = run_wait_ns(ids) - wait0
            @assert data.value == STOP
            @assert products(sim) == expected.products
            detail = RECORD ? worst_refresh() : ntuple(_ -> 0, 17)
            round <= 0 && continue
            println(io, join((round, order, j == 1 ? :levels : :ready,
                data.time * 1e3, data.bytes, data.gctime * 1e3, waited, detail...), ','))
        end
    end
end

diagnose(stdout)
