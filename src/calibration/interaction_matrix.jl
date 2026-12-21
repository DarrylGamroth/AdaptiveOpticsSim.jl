#
# Interaction-matrix calibration
#
# The interaction matrix records the local linear response of a declared WFS
# measurement to DM command perturbations.
#
# Each column is built by:
# 1. applying one actuator or command-basis perturbation to the DM
# 2. invoking the composed optical, detector, and estimator callback
# 3. recording the declared measurement vector
#
# This provides the linear operator used by control matrices, modal
# reconstructors, and interaction-matrix tomography.
#
"""
    InteractionMatrix(matrix, amplitude)

Raw WFS responses in measurement rows and applied command columns. The
amplitude is the multiplier applied to each command column. Acquisition
does not divide by it or remove a reference. Use `push_pull_observations`
for a signed cycle and `interaction_matrix(observations)` for its derivative.
"""
struct InteractionMatrix{T<:AbstractFloat,M<:AbstractMatrix{T}}
    matrix::M
    amplitude::T
end

@inline forward_operator(imat::InteractionMatrix) = imat.matrix
@inline calibration_amplitude(imat::InteractionMatrix) = imat.amplitude

@inline function _calibration_measurement_storage(measurement::WFSMeasurement,
    pupil::PupilFunction)
    WavefrontSensors.validate_wfs_measurement(measurement)
    values = measurement_storage(measurement)
    values isa AbstractVector || throw(InvalidConfiguration(
        "interaction matrix requires an explicitly ordered vector WFS measurement"))
    typeof(backend(values)) === typeof(backend(pupil.opd)) &&
        compute_device(values) == compute_device(pupil.opd) ||
        throw(InvalidConfiguration(
            "WFS measurement and calibration pupil must share a backend and device"))
    return values
end

@inline function _interaction_measurement_length(measurement::WFSMeasurement,
    pupil::PupilFunction)
    values = _calibration_measurement_storage(measurement, pupil)
    n_rows = length(values)
    n_rows > 0 || throw(InvalidConfiguration(
        "interaction matrix requires a non-empty WFS measurement"))
    return n_rows
end

"""
    AbstractCalibrationCommandPlan

Internal run-immutable interface for interaction-matrix command sequences.
Implementations define `calibration_command_count` and
`stage_calibration_command!`. Staging overwrites and returns caller-owned
coefficient storage; it must not retain that destination. A plan may be reused
concurrently only when its command data are not mutated and every invocation
has distinct DM, measurement, pupil, and destination owners. Validation rejects shape,
command-count, and output numeric-type incompatibilities before calibration
mutation. Command storage must not alias the destination coefficients, and the
two storage backends must support the staged copy and scaling operations.
"""
abstract type AbstractCalibrationCommandPlan end

struct ActuatorCalibrationCommands <: AbstractCalibrationCommandPlan
    count::Int
end

struct MatrixCalibrationCommands{M<:AbstractMatrix} <: AbstractCalibrationCommandPlan
    commands::M
end

@inline calibration_command_count(plan::ActuatorCalibrationCommands) = plan.count
@inline calibration_command_count(plan::MatrixCalibrationCommands) =
    size(plan.commands, 2)
@inline calibration_command_storage(::ActuatorCalibrationCommands) = nothing
@inline calibration_command_storage(plan::MatrixCalibrationCommands) =
    plan.commands

@inline function stage_calibration_command!(coefs::AbstractVector{T},
    ::ActuatorCalibrationCommands, k::Int, amplitude::T) where {T}
    fill!(coefs, zero(T))
    @views coefs[k:k] .= amplitude
    return coefs
end

@inline function stage_calibration_command!(coefs::AbstractVector{T},
    plan::MatrixCalibrationCommands, k::Int, amplitude::T) where {T}
    copyto!(coefs, @view(plan.commands[:, k]))
    coefs .*= amplitude
    return coefs
end

_command_scratch(::AbstractCalibrationCommandPlan, coefs) = nothing
stage_calibration_command!(coefs, plan::AbstractCalibrationCommandPlan, k, amplitude,
    ::Nothing) = stage_calibration_command!(coefs, plan, k, amplitude)

_output_alias(::Nothing, other) = false
_output_alias(out, other) = Base.mightalias(out, other)

_actuator_alias(storage, model::Optics.AbstractDMActuatorModel) = false
_actuator_alias(storage, model::Optics.ActuatorHealthMap) =
    _output_alias(storage, model.gains)
_actuator_alias(storage, model::Optics.CompositeDMActuatorModel) =
    any(stage -> _actuator_alias(storage, stage), model.stages)

function validate_interaction_matrix_output(out::Union{Nothing,AbstractMatrix},
    dm::DeformableMirror, measurement::WFSMeasurement,
    pupil::PupilFunction, plan::AbstractCalibrationCommandPlan)
    values = measurement_storage(measurement)
    if !isnothing(out)
        size(out, 1) == length(values) ||
            throw(DimensionMismatchError("interaction-matrix output row count must match WFS measurement"))
        size(out, 2) == calibration_command_count(plan) ||
            throw(DimensionMismatchError("interaction-matrix output column count must match calibration commands"))
        eltype(out) == eltype(dm.state.coefs) ||
            throw(InvalidConfiguration("interaction-matrix output element type must match DM coefficients"))
    end
    typeof(backend(dm.state.coefs)) === typeof(backend(values)) &&
        compute_device(dm.state.coefs) == compute_device(values) ||
        throw(InvalidConfiguration(
            "DM coefficients and WFS measurement must share a backend and device"))
    _output_alias(out, values) && throw(InvalidConfiguration(
        "interaction-matrix output must not alias WFS measurement storage"))
    commands = calibration_command_storage(plan)
    if commands !== nothing
        (_output_alias(out, commands) ||
         Base.mightalias(values, commands)) && throw(InvalidConfiguration(
            "interaction-matrix output or WFS measurement must not alias calibration commands"))
    end
    state = dm.state
    for buffer in (out, values, commands)
        isnothing(buffer) && continue
        _actuator_alias(buffer, dm.params.actuator_model) && throw(InvalidConfiguration(
            "calibration storage must not overlap actuator gains"))
        for storage in (state.coefs, state.actuator_coefs, state.opd, state.opd_vec,
                state.modes, state.separable_x, state.separable_y_t, state.separable_tmp,
                pupil.opd, pupil.amplitude, pupil.support)
            isnothing(storage) && continue
            Base.mightalias(buffer, storage) && throw(InvalidConfiguration(
                "calibration storage must not overlap mirror or pupil storage"))
        end
    end
    return out
end

function validate_calibration_commands(dm::DeformableMirror, ::Nothing)
    count = length(dm.state.coefs)
    count > 0 || throw(InvalidConfiguration("interaction matrix requires at least one actuator"))
    return ActuatorCalibrationCommands(count)
end

function validate_calibration_commands(dm::DeformableMirror,
    commands::AbstractMatrix)
    size(commands, 1) == length(dm.state.coefs) ||
        throw(DimensionMismatchError("command matrix row count must match DM coefficients"))
    size(commands, 2) > 0 ||
        throw(InvalidConfiguration("interaction matrix requires at least one command mode"))
    Base.mightalias(commands, dm.state.coefs) && throw(
        InvalidConfiguration(
            "calibration commands must not alias DM coefficient storage"))
    return MatrixCalibrationCommands(commands)
end

function _fill_interaction_matrix!(measure!, out::AbstractMatrix, dm::DeformableMirror,
        measurement::WFSMeasurement, pupil::PupilFunction, plan::AbstractCalibrationCommandPlan,
        amplitude; restore_measurement=false)
    validate_interaction_matrix_output(out, dm, measurement, pupil, plan)
    _acquisition_cycle(measure!, dm, measurement, pupil, plan, amplitude, restore_measurement) do read!
        for k in axes(out, 2)
            read!(view(out, :, k), k)
        end
    end
    return InteractionMatrix(out, amplitude)
end

function _acquisition_cycle(consume, measure!, dm, measurement, pupil, plan, amplitude, restore_measurement)
    values = measurement_storage(measurement)
    saved_values = restore_measurement ? copy(values) : nothing
    coefs = dm.state.coefs
    scratch = _command_scratch(plan, coefs)
    opd_base = copy(pupil.opd)
    coefs_base = copy(coefs)
    surface_base = copy(dm.state.opd)
    actuator_coefs_base = copy(dm.state.actuator_coefs)
    try
        return consume() do dest, k
            stage_calibration_command!(coefs, plan, k, amplitude, scratch)
            update_surface!(dm)
            apply_surface!(pupil, dm, DMReplace())
            measure!(measurement, pupil)
            WavefrontSensors.validate_wfs_measurement(measurement)
            copyto!(dest, values)
        end
    finally
        copyto!(coefs, coefs_base)
        copyto!(dm.state.actuator_coefs, actuator_coefs_base)
        copyto!(dm.state.opd, surface_base)
        copyto!(pupil.opd, opd_base)
        isnothing(saved_values) || copyto!(values, saved_values)
    end
end

"""
    interaction_matrix!(measure!, out, dm, measurement, pupil[, commands]; amplitude=1)

Fill `out` with one measured vector per perturbation and return an
`InteractionMatrix` backed by it. The callback `measure!(measurement, pupil)`
writes the supplied measurement vector. On success it holds the last column.
If a callback fails, both output buffers may contain partial results.

Commands, output, measurement, mirror storage and pupil OPD must be disjoint.
The mirror and pupil OPD are restored even on failure.
"""
function interaction_matrix!(measure!, out::AbstractMatrix{T}, dm::DeformableMirror,
        measurement::WFSMeasurement, pupil::PupilFunction,
        commands::Union{Nothing,AbstractMatrix}=nothing; amplitude::Real=1.0) where {T<:AbstractFloat}
    plan = validate_calibration_commands(dm, commands)
    _interaction_measurement_length(measurement, pupil)
    return _fill_interaction_matrix!(measure!, out, dm, measurement, pupil, plan, T(amplitude))
end

"""
    interaction_matrix(measure!, dm, measurement, pupil[, commands]; amplitude=1)

Allocate an interaction matrix for individual actuator pushes or the columns
of `commands`. For each perturbation, `measure!(measurement, pupil)` writes the
same caller-supplied measurement vector. Its contents, the mirror and pupil
OPD are restored on return or failure. The callback owns its other state.

Use [`interaction_matrix!`](@ref) to supply output storage and keep the last
measurement.
"""
function interaction_matrix(measure!, dm::DeformableMirror, measurement::WFSMeasurement,
        pupil::PupilFunction, commands::Union{Nothing,AbstractMatrix}=nothing;
        amplitude::Real=1.0)
    plan = validate_calibration_commands(dm, commands)
    rows = _interaction_measurement_length(measurement, pupil)
    out = similar(pupil.opd, rows, calibration_command_count(plan))
    return _fill_interaction_matrix!(measure!, out, dm, measurement, pupil, plan,
        eltype(dm.state.coefs)(amplitude); restore_measurement=true)
end
