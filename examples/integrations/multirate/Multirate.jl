module Multirate

using AdaptiveOpticsSim.AlgorithmGraphs
using AdaptiveOpticsSim.Optics
using AdaptiveOpticsSim.Backends
import KernelAbstractions as KA
using KernelAbstractions: @kernel, @index, @Const
import AdaptiveOpticsSim.Simulations
using AdaptiveOpticsSim.Simulations: SimulationOperation, ScheduleLimits,
    next_event_time, simulation_time, step_event!, run_until!, reset_simulation!,
    simulation_failure, schedule_summary, SimulationError
using FixedSizeArrays: FixedSizeVectorDefault
import Proper
import FilterGraphs as FG
import FilterGraphAlgorithms as FGA
import AdaptiveOpticsCalibration as AOC
using AdaptiveOpticsCalibration.Reconstructors
import FFTW
using LinearAlgebra: I, BLAS

export Timing, Limits, prepare_simulation, next_event_time, simulation_time,
    step_event!, run_until!, reset_simulation!, statistics, science_frame,
    simulation_failure, schedule_summary, SimulationError

include("join.jl")
include("schedule.jl")
include("plant.jl")
include("controller.jl")

Base.@kwdef mutable struct State
    refresh::Bool = false
    opened::Int = 0
    readout::Union{Nothing,FGA.SampleMetadata} = nothing
    received::Int = 0
    retired::Int = 0
    delivered::Int = 0
    late::Int = 0
    held::Int = 0
    pending::Int = 0
    demand::Float32 = 0
    released::Bool = false
    available_ns::Int64 = 0
    effective_ns::Int64 = 0
    effective::Bool = false
    updates::Int = 0
    applied::Float32 = 0
    applied_ns::Int64 = 0
end

mutable struct Loop{P,C,K}
    const timing::Timing
    const seed::UInt64
    const path::Symbol
    const missing_sequence::Int
    const calibration::K
    state::State
    plant::P
    rtc::C
    const readout_frame::Matrix{Float32}
end

function prepare_loop(timing, seed, path, missing_sequence,
        target=Backends.HostComputeDevice(), resolution=DEFAULT_RESOLUTION,
        branch_workers=1, branch_scheduling=:levels, branch_budget=nothing;
        trace_frames=0, placement=RatePlacement(), calibration=nothing)
    plant = prepare_plant(timing, seed, path, target, resolution, branch_workers,
        branch_scheduling, nothing, branch_budget; trace_frames, placement)
    isnothing(calibration) && (calibration = calibrate(timing, resolution))
    rtc = prepare_controller(calibration)
    return Loop(timing, UInt64(seed), path, missing_sequence,
        calibration, State(), plant, rtc, zeros(Float32, 4, 4))
end

"""
    prepare_simulation(timing=Timing(); horizon=ModelTimestamp(10_000_000),
                       limits=Limits(), seed=17, path=:native, missing_sequence=0,
                       trace_events=0, trace_frames=0,
                       target=Backends.HostComputeDevice(), resolution=8,
                       branch_workers=1, branch_scheduling=:levels, branch_budget=nothing,
                       placement=Multirate.RatePlacement())

Prepare one trajectory on the selected plant device. Calibration and
control run on the CPU. The WFS integrates throughout each period.
The pupil and science grid use the selected resolution. The controller
receives a 4 × 4 image and is calibrated again for each grid.
Use `path=:proper` for the optional science prescription. A positive
`missing_sequence` drops that WFS delivery to exercise the controller deadline.
On CPU, `branch_workers=2` runs the two rate graphs concurrently. Use one
FFTW and BLAS thread before preparation and throughout the run and reset.
Choose `branch_scheduling=:ready` for FIFO or `:ranked` for measured path
priority. The latter profiles a disposable pair of optical graphs and
reuses its profile on reset. Here both branches meet at one required join.
Alternatively, pass the result of `Multirate.tune_rate_budget` as `branch_budget`
and keep preparation, runs and resets inside `AlgorithmGraphs.with_graph_budget`.
On an accelerator, `RatePlacement(overlap=true)` defers the Pyramid wait until
the independent science work finishes. `host_science=true` moves the complete
science branch and its shutter to the CPU. Supply `max_cut_bytes` for one
Float32 pupil in that case. For native device science with overlap,
`field_event=true` enqueues field formation ahead of the Pyramid on its
private stream and orders the science graph with a reusable device event.
No submission survives a model-time boundary.
"""
function prepare_simulation(timing=Timing(); horizon=ModelTimestamp(10_000_000),
        limits=Limits(), trace_events::Int=0, trace_frames::Int=0,
        seed::Integer=17, path=:native, missing_sequence::Int=0,
        target=Backends.HostComputeDevice(), resolution::Int=DEFAULT_RESOLUTION,
        branch_workers::Int=1, branch_scheduling::Symbol=:levels, branch_budget=nothing,
        placement::RatePlacement=RatePlacement())
    path in (:native, :proper) || throw(ArgumentError("unknown science path"))
    missing_sequence >= 0 || throw(ArgumentError("negative missing sequence"))
    validate(timing, horizon, limits)
    owner = prepare_loop(timing, seed, path, missing_sequence, target, resolution,
        branch_workers, branch_scheduling, branch_budget; trace_frames, placement)
    return Simulations.prepare_simulation(owner, operations(timing);
        horizon, limits=schedule_limits(limits), trace_events)
end

plant_graphs(p) = (p.air, p.mirror, p.composition, p.pyramid, p.science.graph,
    p.wfs.detector, p.camera.detector)

"""
    Multirate.resource_profile(sim)

Inspect the completed trajectory at a published boundary. A positive
`trace_frames` reserves that many slots per top-level graph. A rate graph
times each optical child at its own node, so the nested graphs have counts
and no duplicate trace. Activation counts
and logical external port payloads include the whole run. The trace describes
its retained prefix. WFS pixels are staged to the host once per successful
device read. A CPU science branch also stages one complete pupil per refresh.
Use `pupil_copies` and `pupil_bytes` for this separate cut. Counts describe
logical payloads and exclude native scratch, status traffic and driver pools.
"""
function resource_profile(sim)
    schedule = Simulations.simulation_profile(sim)
    isnothing(simulation_failure(sim)) || error("resource profile needs a published boundary")
    p = sim.owner.plant
    graphs = (; p.air, p.mirror, p.composition, p.pyramid, science=p.science.graph,
        wfs=p.wfs.detector, camera=p.camera.detector)
    all_graphs = isnothing(p.rates) ? graphs : (; graphs..., p.rates)
    profiles = map(all_graphs) do graph
        report = AlgorithmGraphs.graph_execution_report(graph)
        child = !isnothing(p.rates) && (graph === p.pyramid || graph === p.science.graph)
        trace = iszero(p.trace_frames) || child ? nothing : AlgorithmGraphs.graph_trace(graph)
        activations = graph_step_sequence(graph)
        inputs = map(binding -> sizeof(binding.values), graph.inputs)
        outputs = map(sizeof, graph.outputs)
        return (; report, trace, activations, inputs, outputs)
    end
    host_copies = isnothing(p.staging) ? UInt64(0) : profiles.wfs.activations
    pupil_copies = p.placement.host_science ? profiles.science.activations : UInt64(0)
    pupil_bytes = pupil_copies * sizeof(opd_map(p.science.pupil))
    return (; schedule, profiles, pupil_copies, pupil_bytes, host_copies,
        host_bytes=host_copies * sizeof(sim.owner.readout_frame))
end

function Simulations.simulation_workers(owner::Loop)
    plant = owner.plant
    isnothing(plant.rates) && return 1
    return isnothing(plant.branch_budget) ? 2 : plant.branch_budget.budget.workers
end

function Simulations.reset_simulation_state!(owner::Loop)
    old = owner.plant
    graphs = plant_graphs(old)
    any(graph_step_pending, graphs) && error("retire pending graph tickets before reset")
    if !isnothing(old.rates)
        graph_step_pending(old.rates) && error("retire pending rate ticket before reset")
        graph_failed(old.rates) && reset_graph!(old.rates)
    end
    # An unsuccessful cleanup can clear a ticket while leaving an error on
    # its private stream. Confirm recovery before releasing the old storage.
    synchronize_product!(old.wfs_rate)
    for graph in graphs
        graph_failed(graph) && reset_graph!(graph)
    end
    policy = isnothing(old.rates) || !isnothing(old.branch_budget) ? nothing :
        graph_execution_policy(old.rates)
    scheduling = isnothing(policy) ? :levels : policy.scheduling
    cached = isnothing(policy) ? nothing : policy.profile
    plant = prepare_plant(owner.timing, owner.seed, owner.path, old.target, old.resolution,
        isnothing(policy) ? 1 : policy.workers, scheduling, cached, old.branch_budget;
        trace_frames=old.trace_frames, placement=old.placement)
    rtc = prepare_controller(owner.calibration)
    owner.plant = plant
    owner.rtc = rtc
    fill!(owner.readout_frame, 0)
    owner.state = State()
    return nothing
end

function statistics(sim)
    isnothing(simulation_failure(sim)) || error("statistics unavailable after failure")
    s = sim.owner.state
    p = sim.owner.plant
    readout = isnothing(s.readout) ? 0 : Int(s.readout.sequence)
    return (; samples=graph_step_sequence(p.air), wfs_frames=graph_step_sequence(p.wfs.detector),
        ready=s.delivered, updates=s.updates, held=s.held, late=s.late,
        science_frames=graph_step_sequence(p.camera.detector),
        readout_sequence=readout, pending_command_sequence=s.pending,
        partial_wfs=p.wfs.open, partial_science=p.camera.open)
end

"""Borrow the latest complete image in electrons until the next read or reset."""
function science_frame(sim)
    isnothing(simulation_failure(sim)) || error("science frame unavailable after failure")
    detector = sim.owner.plant.camera.detector
    iszero(graph_step_sequence(detector)) && return nothing
    return graph_output(detector, Val(:frame))
end

function close_wfs!(owner, now, sequence)
    p = owner.plant
    s = owner.state
    isnothing(s.readout) || error("readout slot still occupied")
    s.opened == sequence || error("wrong WFS shutter")
    frame = finish!(p.wfs, p.wfs_rate, now)
    # Retain the detector's own publication and physical acquisition identity
    # alongside the transposed payload until the independent delivery event.
    publication = graph_step_sequence(p.wfs.detector)
    permutedims!(owner.readout_frame, host_frame!(p.staging, frame), (2, 1))
    s.readout = FGA.SampleMetadata(publication; acquisition_identity=identity_for(s.opened),
        timestamp_nanoseconds=now, terminal=true)
    return nothing
end

# In this recording format port 1 identifies a WFS close and port 2 an
# effective command. A missing update leaves a gap in physical sequences.
acquisition_sequence(event, ::Nothing) = Int(event.occurrence)
function acquisition_sequence(event, capture::CapturedModelTimestamp)
    expected = event.operation === :close_wfs ? 1 :
        event.operation === :effective ? 2 : error("unsupported recorded operation")
    record = model_time_provenance(capture)
    record.port == expected || error("wrong recorded port")
    sequence = record.sequence
    sequence isa Integer && !(sequence isa Bool) && 0 < sequence <= typemax(Int) ||
        error("invalid recorded acquisition")
    return Int(sequence)
end

function Simulations.execute_event!(owner::Loop, event)
    now = model_nanoseconds(event.timestamp)
    sequence = acquisition_sequence(event, event.capture)
    op = event.operation
    p = owner.plant
    s = owner.state
    if op === :close_wfs
        close_wfs!(owner, now, sequence)
    elseif op === :close_science
        finish!(p.camera, p.science.rate, now)
    elseif op === :readout
        deliver_frame!(owner, now, sequence)
    elseif op === :deadline || op === :measurement
        decide!(owner, now, sequence)
    elseif op === :release || op === :effective
        if iszero(s.pending)
            isnothing(event.capture) || error("recorded command has no pending demand")
            return
        end
        s.pending == sequence || error("wrong pending command identity")
        if op === :release
            s.released = true
            s.available_ns = now
        else
            s.released || error("command became effective before release")
            s.effective && error("duplicate effective command")
            s.effective = true
            s.effective_ns = now
            owner.timing.adoption === :exact && adopt!(owner, now)
        end
    elseif op === :source_boundary
        iszero(now) && apply_command!(p, 0.0f0)
        s.effective && adopt!(owner, now)
    elseif op === :open_wfs
        s.opened = sequence
        register!(owner.rtc, owner.timing, now, sequence)
        start!(p.wfs, now)
    elseif op === :open_science
        start!(p.camera, now)
    elseif op === :sample
        step_graph!(p.air)
        s.refresh = true
    else
        error("unknown loop operation $op")
    end
    return nothing
end

function Simulations.finish_boundary!(owner::Loop, stamp, final)
    p = owner.plant
    owner.state.refresh || final || return
    # Flush each old rate exactly once, even when DM and source change together.
    now = model_nanoseconds(stamp)
    action = :integrate_wfs
    occurrence = graph_step_sequence(p.wfs.detector) + UInt64(1)
    try
        accumulate!(p.wfs, p.wfs_rate, now)
        action = :integrate_science
        occurrence = graph_step_sequence(p.camera.detector) + UInt64(1)
        accumulate!(p.camera, p.science.rate, now)
        if !final
            action = :compose_pupil
            occurrence = graph_step_sequence(p.composition) + UInt64(1)
            step_graph!(p.composition)
            if isnothing(p.rates)
                action = :pyramid_rate
                occurrence = graph_step_sequence(p.pyramid) + UInt64(1)
                if p.placement.overlap
                    # Composition is complete. Both branches borrow the frozen
                    # pupil until the two private rate products have retired.
                    prefix = field_prefix!(p.field_submit, stamp)
                    with_pending_step!(p.pyramid, prefix) do
                        science_id = graph_step_sequence(p.science.graph) + UInt64(1)
                        try
                            advance_science!(p)
                        catch cause
                            throw(science_failure(stamp, science_id, cause))
                        end
                    end
                else
                    step_graph!(p.pyramid)
                    action = :science_rate
                    occurrence = graph_step_sequence(p.science.graph) + UInt64(1)
                    advance_science!(p)
                end
            else
                action = :optical_rates
                occurrence = graph_step_sequence(p.rates) + UInt64(1)
                step_graph!(p.rates)
            end
        end
        owner.state.refresh = false
    catch cause
        cause isa SimulationError && rethrow()
        if cause isa AlgorithmGraphs.ThreadedNodeError
            action = cause.node
        end
        failure = Simulations.SimulationFailure(stamp, :boundary, action, 0, occurrence)
        throw(SimulationError(failure, cause))
    end
    return nothing
end

end
