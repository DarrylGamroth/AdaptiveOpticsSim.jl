const _PHASES = (:finish, :deliver, :decide, :apply, :start)

"""
    SimulationOperation(name, phase, clock; after=(), writes=())

Declare one named operation on a `PeriodicSchedule` or a nonempty collection of
strictly increasing `CapturedModelTimestamp` values. At a tie, phases run in
order `:finish`, `:deliver`, `:decide`, `:apply`, `:start`. Within each phase use
the first eligible declaration among operations due at that timestamp.
`after` constrains simultaneous actions and never triggers extra occurrences. Each resource
named in `writes` must have a single writer across the definition.
"""
struct SimulationOperation{Clock,Dependencies,Resources}
    name::Symbol
    phase::Symbol
    clock::Clock
    after::Dependencies
    writes::Resources

    function SimulationOperation(name::Symbol, phase::Symbol, clock::C;
            after::Tuple{Vararg{Symbol}}=(), writes::Tuple{Vararg{Symbol}}=()) where {C}
        phase in _PHASES || throw(ArgumentError("unknown simulation phase $phase"))
        return new{C,typeof(after),typeof(writes)}(name, phase, clock, after, writes)
    end
end

"""Limits on retained action entries and schedule payload bytes, including captures."""
Base.@kwdef struct ScheduleLimits
    entries::Int = 100_000
    bytes::Int = 4_000_000
end

struct _Operation
    name::Symbol
    phase::Symbol
    first_ns::Int64
end

struct _Entry
    offset::Int64
    index::Int
end

struct _Calendar
    operations::FixedSizeVectorDefault{_Operation}
    entries::FixedSizeVectorDefault{_Entry}
    dependencies::FixedSizeVectorDefault{Pair{Int,Int}}
    cycle_ns::Int64  # zero selects the finite boundary driver
    horizon::ModelTimestamp
    payload_bytes::Int
end

function _dependencies(ops)
    names = map(op -> op.name, ops)
    allunique(names) || throw(ArgumentError("duplicate operation name"))
    resources = Set{Symbol}()
    for op in ops
        all(in(names), op.after) || throw(ArgumentError("unknown dependency for $(op.name)"))
        for resource in op.writes
            resource in resources && throw(ArgumentError("multiple writers for $resource"))
            push!(resources, resource)
        end
    end
    # Reject cycles even if a short horizon never exercises the whole cycle.
    dependencies = Pair{Int,Int}[]
    assigned = Set{Symbol}()
    for phase in _PHASES
        remaining = findall(i -> ops[i].phase === phase, eachindex(ops))
        while !isempty(remaining)
            pos = findfirst(i -> all(in(assigned), ops[i].after), remaining)
            isnothing(pos) && throw(ArgumentError("cyclic or backward dependency in $phase"))
            i = popat!(remaining, pos)
            push!(assigned, names[i])
            for name in ops[i].after
                j = findfirst(==(name), names)
                ops[j].phase === phase && push!(dependencies, i => j)
            end
        end
    end
    # When declaration order already satisfies every edge it also satisfies
    # every subset at startup, at a tie and during finite replay.
    all(edge -> edge.first > edge.second, dependencies) && empty!(dependencies)
    return dependencies
end

_period(clock::PeriodicSchedule) = model_nanoseconds(schedule_period(clock))
_first(clock::PeriodicSchedule) = model_nanoseconds(schedule_phase(clock))
_first(clock) = model_nanoseconds(model_timestamp(first(clock)))
_capture_driver(::PeriodicSchedule) = nothing
_capture_driver(clock) = prepare_captured_model_time_driver(clock)
_capture_bytes(::PeriodicSchedule) = Int128(0)
function _capture_bytes(clock::Union{Tuple,AbstractVector})
    isempty(clock) && throw(ArgumentError("empty captured stream"))
    return Int128(length(clock)) * sizeof(first(clock))
end

function _cycle(ops, capacity)
    cycle = Int64(1)
    for op in ops
        period = _period(op.clock)
        candidate = Int128(div(cycle, gcd(cycle, period))) * period
        candidate > typemax(Int64) && return Int64(0)
        cycle = Int64(candidate)
    end
    count = sum(div(Int128(cycle), _period(op.clock)) for op in ops)
    return count <= capacity ? cycle : Int64(0)
end

function _append_entries!(entries, index, clock::PeriodicSchedule, cycle, stop, capacity)
    period = _period(clock)
    offset = iszero(cycle) ? _first(clock) : mod(_first(clock), period)
    last = iszero(cycle) ? stop : cycle - 1
    while offset <= last
        length(entries) < capacity || throw(ArgumentError("schedule exceeds event budget"))
        push!(entries, _Entry(offset, index))
        period > last - offset && break
        offset += period
    end
end

function _append_entries!(entries, index, captures, cycle, stop, capacity)
    for capture in captures
        offset = model_nanoseconds(model_timestamp(capture))
        offset > stop && break
        length(entries) < capacity || throw(ArgumentError("schedule exceeds event budget"))
        push!(entries, _Entry(offset, index))
    end
end

function _prepare_schedule(ops::Tuple{Vararg{SimulationOperation}},
        horizon::ModelTimestamp, limits::ScheduleLimits)
    isempty(ops) && throw(ArgumentError("at least one operation required"))
    dependencies = _dependencies(ops)
    captures = sum(op -> _capture_bytes(op.clock), ops)
    fixed = captures + length(ops) * (sizeof(_Operation) + sizeof(UInt64))
    fixed += sizeof(dependencies)
    isempty(dependencies) || (fixed += length(ops) * sizeof(Bool))
    fixed <= limits.bytes || throw(ArgumentError("schedule exceeds byte budget"))
    capacity = min(limits.entries, div(limits.bytes - fixed, sizeof(_Entry)))
    capacity >= 0 || throw(ArgumentError("negative entry limit"))
    cycle = iszero(captures) ? _cycle(ops, capacity) : Int64(0)
    stop = model_nanoseconds(horizon)
    entries = _Entry[]
    operations = _Operation[]
    drivers = map(op -> _capture_driver(op.clock), ops)
    for (index, op) in pairs(ops)
        push!(operations, _Operation(op.name, op.phase, _first(op.clock)))
        _append_entries!(entries, index, op.clock, cycle, stop, capacity)
    end
    phases = map(op -> findfirst(==(op.phase), _PHASES), operations)
    sort!(entries; by=e -> (e.offset, phases[e.index], e.index))
    bytes = fixed + sizeof(entries)
    boundaries = nothing
    if iszero(cycle)
        times = ModelTimestamp[ModelTimestamp(0)]
        for entry in entries
            stamp = ModelTimestamp(entry.offset)
            stamp == last(times) || push!(times, stamp)
        end
        last(times) == horizon || push!(times, horizon)
        bytes += sizeof(times)
        bytes <= limits.bytes || throw(ArgumentError("boundaries exceed byte budget"))
        boundaries = prepare_boundary_model_time_driver(times)
    end
    calendar = _Calendar(FixedSizeVectorDefault{_Operation}(operations),
        FixedSizeVectorDefault{_Entry}(entries), FixedSizeVectorDefault{Pair{Int,Int}}(dependencies),
        cycle, horizon, Int(bytes))
    return calendar, boundaries, drivers
end

mutable struct _Cursor
    base_ns::Int64
    index::Int
    next::ModelTimestamp
    completed::Union{Nothing,ModelTimestamp}
    occurrences::FixedSizeVectorDefault{UInt64}
    due::FixedSizeVectorDefault{Bool}
end

function _Cursor(calendar)
    counts = FixedSizeVectorDefault{UInt64}(zeros(UInt64, length(calendar.operations)))
    n = isempty(calendar.dependencies) ? 0 : length(calendar.operations)
    due = FixedSizeVectorDefault{Bool}(fill(false, n))
    return _Cursor(0, 1, ModelTimestamp(0), nothing, counts, due)
end

function _advance!(cursor, calendar, boundaries)
    advance_model_time!(boundaries)
    if !model_time_exhausted(boundaries)
        cursor.next = next_model_timestamp(boundaries)
    end
    return nothing
end

# Guard delayed starts even when their phase exceeds a whole repeating cycle.
function _advance!(cursor, calendar, ::Nothing)
    stop = model_nanoseconds(calendar.horizon)
    cursor.next = calendar.horizon
    cycle = calendar.cycle_ns
    while true
        if cursor.index > length(calendar.entries)
            cycle > stop - cursor.base_ns && return
            if iszero(cursor.base_ns)
                first_ns = minimum(op -> op.first_ns, calendar.operations)
                cursor.base_ns = max(cycle, first_ns - mod(first_ns, cycle))
                cursor.base_ns > stop && return
            else
                cursor.base_ns += cycle
            end
            cursor.index = 1
        end
        entry = calendar.entries[cursor.index]
        entry.offset > stop - cursor.base_ns && return
        now = cursor.base_ns + entry.offset
        if now >= calendar.operations[entry.index].first_ns
            cursor.next = ModelTimestamp(now)
            return
        end
        cursor.index += 1
    end
end

# The calendar is sorted by offset, phase and declaration. Only definitions
# with a forward reference need the additional ready-set scan.
function _mark_due!(cursor, calendar, offset, now)
    for k in cursor.index:length(calendar.entries)
        entry = calendar.entries[k]
        entry.offset == offset || break
        cursor.due[entry.index] = now >= calendar.operations[entry.index].first_ns
    end
end

function _blocked(i, dependencies, due)
    for (operation, predecessor) in dependencies
        operation == i && due[predecessor] && return true
    end
    return false
end

function _next_due!(cursor, calendar, offset)
    k = cursor.index
    while k <= length(calendar.entries)
        entry = calendar.entries[k]
        entry.offset == offset || break
        i = entry.index
        if isempty(calendar.dependencies)
            cursor.index = k + 1
            return i
        end
        if cursor.due[i] && !_blocked(i, calendar.dependencies, cursor.due)
            cursor.due[i] = false
            return i
        end
        k += 1
    end
    cursor.index = k
    return 0
end
