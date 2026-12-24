"""
One due operation. `index` is the declaration index, `occurrence` the one-based
ordinal within that stream. `capture` holds the original captured timestamp,
including provenance and uncertainty, or `nothing` for a periodic operation.
"""
struct SimulationEvent{C}
    timestamp::ModelTimestamp
    phase::Symbol
    operation::Symbol
    index::Int
    occurrence::UInt64
    capture::C
end

"""Location of a failed action. Hooks use index zero and may identify a scientific occurrence."""
struct SimulationFailure
    timestamp::ModelTimestamp
    phase::Symbol
    operation::Symbol
    index::Int
    occurrence::UInt64
end

"""Failed simulation action with its location and original exception."""
struct SimulationError{E} <: AbstractAdaptiveOpticsSimError
    failure::SimulationFailure
    cause::E
end

function Base.showerror(io::IO, err::SimulationError)
    f = err.failure
    print(io, "simulation failed at ", f.timestamp, " during ", f.phase,
        " in ", f.operation, " occurrence ", f.occurrence, " (")
    showerror(io, err.cause)
    print(io, ')')
end

"""
    Simulations.execute_event!(owner, event)

Implement for the bound owner. Complete the action synchronously before
returning. An exception stops the whole trajectory until reset.
"""
function execute_event! end

"""
    Simulations.finish_boundary!(owner, timestamp, final)

Optional synchronous hook after the last action and before publication,
including the origin and horizon. At the horizon `final` is true. A hook
may throw `SimulationError` with the current timestamp, phase `:boundary`,
index zero and the failing scientific operation and occurrence.
"""
finish_boundary!(owner, timestamp, final) = nothing

"""
    Simulations.reset_simulation_state!(owner)

Restore all scientific state, borrowed storage, seeds and initial inputs.
Cold reconstruction is permitted. Throw on failure to keep the run stopped.
"""
function reset_simulation_state! end

struct _EventTiming
    location::SimulationFailure
    start::UInt64
    finish::UInt64
    failed::Bool
end

mutable struct _EventTrace
    const entries::FixedSizeVectorDefault{_EventTiming}
    used::Int
    dropped::Int
end

function _event_trace(capacity)
    iszero(capacity) && return nothing
    dummy = SimulationFailure(ModelTimestamp(0), :boundary, :finish_boundary, 0, 0)
    entries = FixedSizeVectorDefault(fill(_EventTiming(dummy, 0, 0, false), capacity))
    return _EventTrace(entries, 0, 0)
end

_event_start(::Nothing) = nothing
_event_start(::_EventTrace) = time_ns()
_record_event!(::Nothing, location, start, failed) = nothing
function _record_event!(trace, location, start, failed)
    if trace.used == length(trace.entries)
        trace.dropped += trace.dropped < typemax(Int)
    else
        trace.used += 1
        trace.entries[trace.used] = _EventTiming(location, start, time_ns(), failed)
    end
    return nothing
end

"""One caller's serial trajectory. The bound scientific state is available as `sim.owner`."""
mutable struct PreparedSimulation{Owner,Boundaries,Drivers,Trace}
    const owner::Owner
    const calendar::_Calendar
    const boundaries::Boundaries
    const drivers::Drivers
    const cursor::_Cursor
    const trace::Trace
    failure::Union{Nothing,SimulationFailure}
    busy::Bool
end

"""
    prepare_simulation(owner, operations; horizon, limits=ScheduleLimits(), trace_events=0)

Bind one initialized owner and a tuple of operations through an inclusive
`ModelTimestamp` horizon. Seal a bounded repeating calendar when possible,
otherwise seal finite boundaries. Captured streams are copied into private
drivers. The caller owns physical input validation and exclusive access.
Set a positive trace capacity for [`simulation_profile`](@ref), including boundary hooks.
"""
function prepare_simulation(owner, operations::Tuple; horizon::ModelTimestamp,
        limits::ScheduleLimits=ScheduleLimits(), trace_events::Int=0)
    trace_events >= 0 || throw(ArgumentError("negative event trace capacity"))
    calendar, boundaries, drivers = _prepare_schedule(operations, horizon, limits)
    return PreparedSimulation(owner, calendar, boundaries, drivers,
        _Cursor(calendar), _event_trace(trace_events), nothing, false)
end

"""Inspect the schedule payload, excluding object headers, owner storage and cold builders."""
function schedule_summary(sim::PreparedSimulation)
    c = sim.calendar
    return (; operations=length(c.operations), entries=length(c.entries),
        cycle_ns=c.cycle_ns, horizon=c.horizon, payload_bytes=c.payload_bytes)
end

"""
    simulation_profile(sim)

Inspect successful activations per operation and the optional bounded event
trace since reset. Counts include completed actions on a partially failed
boundary. Rates divide the actual count (including due origin actions) by
published model seconds and are absent before positive time or after failure.
Each timed entry has a model location and monotonic host start
and finish in ns. Overflow drops observations only. A boundary entry times
the finish hook and calendar advance. Read the profile only between steps.
"""
function simulation_profile(sim::PreparedSimulation)
    sim.busy && throw(ArgumentError("simulation is executing"))
    t = sim.trace
    events = isnothing(t) ? _EventTiming[] : [t.entries[i] for i in 1:t.used]
    elapsed = model_nanoseconds(something(simulation_time(sim), ModelTimestamp(0)))
    operations = map(eachindex(sim.calendar.operations)) do i
        op = sim.calendar.operations[i]
        count = sim.cursor.occurrences[i]
        hz = iszero(elapsed) || !isnothing(sim.failure) ? nothing : 1e9 * count / elapsed
        return (; op.name, op.phase, count, hz)
    end
    return (; operations, events, time=simulation_time(sim), horizon=sim.calendar.horizon,
        dropped=isnothing(t) ? 0 : t.dropped, capacity=isnothing(t) ? 0 : length(t.entries))
end

"""Return the failing location until a successful reset, or `nothing`."""
simulation_failure(sim::PreparedSimulation) = sim.failure

"""Last successfully published boundary, or `nothing` before the first one."""
simulation_time(sim::PreparedSimulation) = sim.cursor.completed

"""Earliest pending boundary, including a failed boundary, or `nothing` at exhaustion."""
function next_event_time(sim::PreparedSimulation)
    return simulation_time(sim) == sim.calendar.horizon ? nothing : sim.cursor.next
end

function _check_ready(sim)
    sim.busy && throw(ArgumentError("simulation is already executing"))
    isnothing(sim.failure) || throw(ArgumentError("reset failed simulation before reuse"))
    return nothing
end

@inline function _execute!(owner, location, ::Nothing)
    execute_event!(owner, SimulationEvent(location.timestamp, location.phase,
        location.operation, location.index, location.occurrence, nothing))
    return nothing
end

@inline function _execute!(owner, location, driver)
    capture = next_model_time_capture(driver)
    model_timestamp(capture) == location.timestamp || error("capture out of sequence")
    execute_event!(owner, SimulationEvent(location.timestamp, location.phase,
        location.operation, location.index, location.occurrence, capture))
    advance_model_time!(driver)
    return nothing
end

# Generate constant tuple accesses only for recorded streams. Dynamic tuple
# indexing boxes heterogeneous captures, and walking Base.tail recursively
# loses inference for large schedules. Periodic streams share one fallback.
@generated function _dispatch!(owner, location, drivers::D, index) where {D<:Tuple}
    branches = Expr(:block)
    for i in 1:fieldcount(D)
        fieldtype(D, i) === Nothing && continue
        push!(branches.args, :(index == $i && return _execute!(owner, location, drivers[$i])))
    end
    push!(branches.args, :(return _execute!(owner, location, nothing)))
    return branches
end

_boundary_failure(cause, location) = false
function _boundary_failure(cause::SimulationError, location)
    f = cause.failure
    return location.phase === :boundary && f.phase === :boundary &&
        f.timestamp == location.timestamp && iszero(f.index)
end

"""
    step_event!(sim)

Execute all due actions at one timestamp and publish it once. At the horizon,
skip `:start` operations. Earlier owner mutations may survive a failed step.
Only a successful reset permits further execution.
"""
function step_event!(sim::PreparedSimulation)
    _check_ready(sim)
    stamp = next_event_time(sim)
    isnothing(stamp) && throw(ArgumentError("simulation exhausted"))
    cursor = sim.cursor
    calendar = sim.calendar
    final = stamp == calendar.horizon
    offset = model_nanoseconds(stamp) - cursor.base_ns
    location = SimulationFailure(stamp, :boundary, :finish_boundary, 0, 0)
    sim.busy = true
    start = _event_start(sim.trace)
    try
        isempty(calendar.dependencies) || _mark_due!(cursor, calendar, offset, model_nanoseconds(stamp))
        while true
            i = _next_due!(cursor, calendar, offset)
            iszero(i) && break
            op = calendar.operations[i]
            model_nanoseconds(stamp) < op.first_ns && continue
            final && op.phase === :start && continue
            ordinal = cursor.occurrences[i] + UInt64(1)
            location = SimulationFailure(stamp, op.phase, op.name, i, ordinal)
            start = _event_start(sim.trace)
            _dispatch!(sim.owner, location, sim.drivers, i)
            _record_event!(sim.trace, location, start, false)
            cursor.occurrences[i] = ordinal
        end
        location = SimulationFailure(stamp, :boundary, :finish_boundary, 0, 0)
        start = _event_start(sim.trace)
        finish_boundary!(sim.owner, stamp, final)
        final || _advance!(cursor, calendar, sim.boundaries)
        _record_event!(sim.trace, location, start, false)
        cursor.completed = stamp
    catch cause
        if _boundary_failure(cause, location)
            _record_event!(sim.trace, cause.failure, start, true)
            sim.failure = cause.failure
            rethrow()
        end
        _record_event!(sim.trace, location, start, true)
        sim.failure = location
        throw(SimulationError(location, cause))
    finally
        sim.busy = false
    end
    return stamp
end

function _check_stop(sim, stop)
    _check_ready(sim)
    completed = simulation_time(sim)
    (isnothing(completed) || completed <= stop) && stop <= sim.calendar.horizon ||
        throw(ArgumentError("stop outside remaining timeline"))
    return nothing
end

"""Run through `stop` inclusive. A stop between events leaves the next interval pending."""
function run_until!(sim::PreparedSimulation, stop::ModelTimestamp)
    _check_stop(sim, stop)
    while true
        next = next_event_time(sim)
        (isnothing(next) || next > stop) && return simulation_time(sim)
        step_event!(sim)
    end
end

"""
    Simulations.simulation_workers(owner)

Maximum number of Julia CPU workers used within one trajectory, including
the caller. Owners using threaded graphs must override the default of one.
Parallel batches require single-worker owners.
"""
simulation_workers(owner) = 1

"""
    run_until!(runs::AbstractVector{<:PreparedSimulation}, stop; workers=1)

Advance independently prepared CPU trajectories through the same stop. Return
their last published timestamps in input order. Each run keeps one writer.
Every owner must be distinct, with private mutable storage, RNG and graph
workspaces. The caller must exclude aliases nested inside different owners.

Allocate tasks once per batch when `workers > 1`. Use single-threaded numerical
kernels in that case. This method never changes BLAS or FFT thread settings.
All tasks join before an error escapes. Runs may have advanced by different
amounts on failure. Inspect each run before continuing or resetting it.
"""
function run_until!(runs::AbstractVector{<:PreparedSimulation{O}},
        stop::ModelTimestamp; workers::Int=1) where {O}
    1 <= workers <= Threads.nthreads(:default) ||
        throw(ArgumentError("workers must fit the default Julia thread pool"))
    count = min(workers, length(runs))
    if count > 1
        _check_cpu_workers(count)
        _check_serial_libraries()
    end
    owners = Base.IdSet{O}()
    for sim in runs
        _check_stop(sim, stop)
        count > 1 && simulation_workers(sim.owner) != 1 &&
            throw(ArgumentError("cannot nest parallel simulations and branch workers"))
        sim.owner in owners && throw(ArgumentError("trajectories share an owner"))
        push!(owners, sim.owner)
    end
    if count <= 1
        foreach(sim -> run_until!(sim, stop), runs)
    else
        @sync for lane in 1:count
            Threads.@spawn :default begin
                for i in (firstindex(runs) + lane - 1):count:lastindex(runs)
                    run_until!(runs[i], stop)
                end
            end
        end
    end
    return map(simulation_time, runs)
end

_reset_driver!(::Nothing) = nothing
_reset_driver!(driver) = reset_model_time!(driver)

"""Restore the owner and rewind all drivers. A failed reset leaves execution stopped."""
function reset_simulation!(sim::PreparedSimulation)
    sim.busy && throw(ArgumentError("simulation is already executing"))
    sim.busy = true
    try
        reset_simulation_state!(sim.owner)
        _reset_driver!(sim.boundaries)
        foreach(_reset_driver!, sim.drivers)
        cursor = sim.cursor
        cursor.base_ns = 0
        cursor.index = 1
        cursor.next = ModelTimestamp(0)
        cursor.completed = nothing
        fill!(cursor.occurrences, 0)
        fill!(cursor.due, false)
        if !isnothing(sim.trace)
            sim.trace.used = sim.trace.dropped = 0
        end
        sim.failure = nothing
    catch cause
        location = SimulationFailure(something(simulation_time(sim), ModelTimestamp(0)),
            :reset, :reset_simulation_state, 0, 0)
        sim.failure = location
        throw(SimulationError(location, cause))
    finally
        sim.busy = false
    end
    return sim
end
