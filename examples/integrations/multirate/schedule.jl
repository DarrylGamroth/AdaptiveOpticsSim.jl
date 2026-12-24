"""Timing of the two global shutters and the single delayed command path."""
Base.@kwdef struct Timing
    source::PeriodicSchedule = PeriodicSchedule(period_ns=250_000)
    wfs::PeriodicSchedule = PeriodicSchedule(period_ns=500_000)
    science::PeriodicSchedule = PeriodicSchedule(period_ns=10_000_000)
    science_exposure::ModelDuration = schedule_period(science)
    readout::ModelDuration = ModelDuration(50_000)
    deadline::ModelDuration = ModelDuration(100_000)
    processing::ModelDuration = ModelDuration(100_000)
    application::ModelDuration = ModelDuration(50_000)
    adoption::Symbol = :exact
end

Base.@kwdef struct Limits
    entries::Int = 100_000
    bytes::Int = 4_000_000
    windows::Int = 2
end

period_ns(clock) = model_nanoseconds(schedule_period(clock))

function validate(t::Timing, horizon, limits)
    iszero(schedule_phase(t.source)) || throw(ArgumentError("source must start at zero"))
    t.adoption in (:exact, :next_source) || throw(ArgumentError("unknown adoption policy"))
    zero(ModelDuration) < t.science_exposure <= schedule_period(t.science) ||
        throw(ArgumentError("science exposure must fit its period"))
    wfs_period = schedule_period(t.wfs)
    zero(ModelDuration) < t.deadline <= wfs_period ||
        throw(ArgumentError("deadline must be within one period after close"))
    t.readout < wfs_period || throw(ArgumentError("only one readout slot available"))
    delay = t.processing + t.application
    if t.adoption == :next_source
        delay += schedule_period(t.source) - ModelDuration(1)
    end
    delay < wfs_period || throw(ArgumentError("pending commands could overlap"))
    limits.windows >= 2 || throw(ArgumentError("two scheduled windows required"))
    # Even the final partial exposure needs a representable registration.
    horizon + wfs_period + t.deadline
    return nothing
end

function operations(t::Timing)
    close = schedule_phase(t.wfs) + schedule_period(t.wfs)
    ready = close + t.readout
    released = ready + t.processing
    wfs_at(phase) = PeriodicSchedule(schedule_period(t.wfs); phase)
    end_science = PeriodicSchedule(schedule_period(t.science);
        phase=schedule_phase(t.science) + t.science_exposure)
    return (
        SimulationOperation(:close_wfs, :finish, wfs_at(close); writes=(:wfs_frame,)),
        SimulationOperation(:close_science, :finish, end_science; writes=(:science_frame,)),
        SimulationOperation(:readout, :deliver, wfs_at(ready)),
        SimulationOperation(:deadline, :decide, wfs_at(close + t.deadline)),
        SimulationOperation(:measurement, :decide, wfs_at(ready); after=(:deadline,)),
        SimulationOperation(:release, :apply, wfs_at(released)),
        SimulationOperation(:effective, :apply, wfs_at(released + t.application);
            after=(:release,)),
        SimulationOperation(:source_boundary, :apply, t.source; after=(:effective,)),
        SimulationOperation(:open_wfs, :start, t.wfs),
        SimulationOperation(:open_science, :start, t.science),
        SimulationOperation(:sample, :start, t.source; writes=(:atmosphere,)),
    )
end

schedule_limits(limits) = ScheduleLimits(; entries=limits.entries, bytes=limits.bytes)
