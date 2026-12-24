module TwoCameras

using ..Multirate: prepare_exposure, start!, accumulate!, finish!
using AdaptiveOpticsSim.AlgorithmGraphs
using AdaptiveOpticsSim.Simulations

mutable struct PairOfCameras{E}
    fast::E
    slow::E
    rate::Matrix{Float32}
end

function prepare(; first_change=200_000)
    rate = zeros(Float32, 2, 2)
    owner = PairOfCameras(prepare_exposure(rate, ModelDuration(500_000), 0.1),
        prepare_exposure(rate, ModelDuration(1_000_000), 0.1), rate)
    # Irregular recorded illumination changes in photons per cell per second.
    trace = ((0, 10_000), (first_change, 30_000), (500_000, 20_000),
        (850_000, 10_000), (1_300_000, 40_000))
    captures = [CapturedModelTimestamp(ModelTimestamp(t), ModelDuration(1),
        (; sample=i, rate=Float32(value))) for (i, (t, value)) in enumerate(trace)]
    fast = PeriodicSchedule(period_ns=500_000)
    slow = PeriodicSchedule(period_ns=1_000_000)
    operations = (
        SimulationOperation(:fast_close, :finish, PeriodicSchedule(period_ns=500_000,
            phase_ns=500_000); writes=(:fast_frame,)),
        SimulationOperation(:slow_close, :finish, PeriodicSchedule(period_ns=1_000_000,
            phase_ns=1_000_000); writes=(:slow_frame,)),
        SimulationOperation(:light, :apply, captures; writes=(:rate,)),
        SimulationOperation(:fast_open, :start, fast),
        SimulationOperation(:slow_open, :start, slow),
    )
    return prepare_simulation(owner, operations; horizon=ModelTimestamp(2_000_000))
end

function Simulations.execute_event!(owner::PairOfCameras, event)
    now = model_nanoseconds(event.timestamp)
    if event.operation === :light
        accumulate!(owner.fast, owner.rate, now)
        accumulate!(owner.slow, owner.rate, now)
        fill!(owner.rate, model_time_provenance(event.capture).rate)
    elseif event.operation === :fast_close
        finish!(owner.fast, owner.rate, now)
    elseif event.operation === :slow_close
        finish!(owner.slow, owner.rate, now)
    elseif event.operation === :fast_open
        start!(owner.fast, now)
    elseif event.operation === :slow_open
        start!(owner.slow, now)
    end
    return nothing
end

function Simulations.reset_simulation_state!(owner::PairOfCameras)
    fill!(owner.rate, 0)
    owner.fast = prepare_exposure(owner.rate, ModelDuration(500_000), 0.1)
    owner.slow = prepare_exposure(owner.rate, ModelDuration(1_000_000), 0.1)
    return nothing
end

end
