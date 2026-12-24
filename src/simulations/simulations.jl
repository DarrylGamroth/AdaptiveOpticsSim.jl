"""
Serial orchestration of synchronous owners on a bounded model timeline.
Use the timestamp, duration, periodic schedule and capture types in `AlgorithmGraphs`.
"""
module Simulations

using ..AlgorithmGraphs: ModelTimestamp, PeriodicSchedule, CapturedModelTimestamp,
    schedule_phase, schedule_period, model_nanoseconds, model_timestamp,
    prepare_boundary_model_time_driver, prepare_captured_model_time_driver,
    next_model_timestamp, next_model_time_capture, advance_model_time!, reset_model_time!,
    model_time_exhausted
import ..AdaptiveOpticsSim: AbstractAdaptiveOpticsSimError
import ..Backends: _check_cpu_workers, _check_serial_libraries
using FixedSizeArrays: FixedSizeVectorDefault

export SimulationOperation, ScheduleLimits, prepare_simulation, next_event_time,
    simulation_time, step_event!, run_until!, reset_simulation!, simulation_failure,
    schedule_summary, SimulationError
public PreparedSimulation, SimulationEvent, SimulationFailure
public execute_event!, finish_boundary!, reset_simulation_state!
public simulation_workers, simulation_profile

include("calendar.jl")
include("execution.jl")

end
