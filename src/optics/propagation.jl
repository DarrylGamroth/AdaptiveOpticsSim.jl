# Prepared dense optical projections retain their device and unit scalars.
# The public operation completes on the caller's stream.
_with_optical_device(f, storage) = _with_compute_device(f, compute_device(storage))
_with_optical_device(f, storage::Adjoint) = _with_optical_device(f, parent(storage))
_prepare_optical_mul(storage) = _prepare_mul_coefficients(storage)

"""Nominal interface for a prepared propagation plan/workspace owner."""
abstract type AbstractPropagationModel end

"""
    AbstractPropagationPlan

Nominal interface for a run-immutable optical-propagation contract. Concrete
plans provide `propagation_input_metadata` and `propagation_output_metadata`.
They may own immutable backend-resident coefficients, but never FFT scratch or
a scratch-owning, stream-bound, or otherwise non-reentrant FFT handle.
"""
abstract type AbstractPropagationPlan end

"""Return the run-immutable plan held by a prepared propagation owner."""
@inline propagation_plan(model::AbstractPropagationModel) = model.plan

"""Return the single-writer workspace held by a prepared propagation owner."""
@inline propagation_workspace(model::AbstractPropagationModel) =
    model.workspace

"""Return the required input-plane metadata for a propagation plan or owner."""
@inline propagation_input_metadata(plan::AbstractPropagationPlan) =
    plan.input_metadata

"""Return the produced output-plane metadata for a propagation plan or owner."""
@inline propagation_output_metadata(plan::AbstractPropagationPlan) =
    plan.output_metadata
@inline propagation_input_metadata(model::AbstractPropagationModel) =
    propagation_input_metadata(propagation_plan(model))
@inline propagation_output_metadata(model::AbstractPropagationModel) =
    propagation_output_metadata(propagation_plan(model))

function _require_propagation_array_contract(
    storage::AbstractArray,
    metadata::OpticalPlaneMetadata,
    label::AbstractString;
    dimensions=metadata.dimensions,
)
    size(storage) == dimensions || throw(DimensionMismatchError(
        "$label dimensions do not match the propagation plan"))
    eltype(storage) === metadata.numeric_type || throw(InvalidConfiguration(
        "$label numeric type does not match the propagation plan"))
    typeof(backend(storage)) === typeof(metadata.backend) || throw(
        InvalidConfiguration(
            "$label backend does not match the propagation plan"))
    compute_device(storage) == metadata.device || throw(
        InvalidConfiguration(
            "$label device does not match the propagation plan"))
    return storage
end

function _propagation_size_error(resolution::Int)
    throw(DimensionMismatchError("propagated field size must match propagation resolution $resolution"))
end

function _require_propagation_grid(metadata::OpticalPlaneMetadata, label)
    metadata.numeric_type <: Complex{<:AbstractFloat} || throw(InvalidConfiguration(
        "$label requires complex floating-point field samples"))
    typeof(metadata.backend) === typeof(compute_device_backend(metadata.device)) ||
        throw(InvalidConfiguration("$label backend and device must match"))
    n, m = metadata.dimensions
    n > 0 || throw(DimensionMismatchError("$label requires a nonempty grid"))
    n == m || throw(DimensionMismatchError("$label requires a square ElectricField"))
    require_metric_coordinates(metadata; label)
    metadata.sampling[1] == metadata.sampling[2] || throw(InvalidConfiguration(
        "$label requires equal axis sampling"))
    # A padded odd pupil can put the optical axis on a sample of an even grid.
    # Both axes must use the same convention.
    centering = metadata.centering[1] == SampleCentered ? SampleCentered : axis_centering(n)
    require_centered_plane_geometry(metadata; centering=(centering, centering), label)
    return nothing
end

function _require_plan_match(field::ElectricField, plan::AbstractPropagationPlan)
    return _require_plan_match(field.metadata, plan)
end

function _require_plan_match(input::OpticalPlaneMetadata, plan::AbstractPropagationPlan)
    input == propagation_input_metadata(plan) || throw(InvalidConfiguration(
        "ElectricField metadata does not match the prepared propagation input"))
    return plan
end

@inline _require_model_match(field::ElectricField,
    model::AbstractPropagationModel) =
    (_require_plan_match(field, propagation_plan(model)); model)

"""
    ElectricField(field::ElectricField, model::AbstractPropagationModel)

Allocate a zeroed complex destination on the input backend with the output
grid and element type of `model`. Call [`propagate!`](@ref) to populate it.
"""
function ElectricField(field::ElectricField,
    model::AbstractPropagationModel)
    _require_model_match(field, model)
    return _allocate_propagation_output(field, propagation_output_metadata(model); initialize=true)
end

# Train junctions are private and fully overwritten before their first read.
function _allocate_propagation_output(field, output; initialize=false)
    values = _with_compute_device(output.device) do
        buffer = similar(field.values, output.numeric_type, output.dimensions)
        initialize && fill!(buffer, zero(eltype(buffer)))
        return buffer
    end
    return ElectricField(output, values)
end

"""
    propagate!(out, field::ElectricField, model)

Propagate `field` with a prepared optical model and return `out`.
`FraunhoferPropagation` and `FresnelPropagation` write the complex output
field to an `ElectricField` or complex matrix. `FraunhoferPropagation` also
writes focal-plane intensity directly to an `IntensityMap` or real matrix.
Optical products carry the destination plane metadata.

Use [`intensity!`](@ref) to measure a field in its current plane.
"""
function propagate! end

@inline propagate!(out::AbstractMatrix{Complex{T}}, field::ElectricField,
    model::AbstractPropagationModel) where {T<:AbstractFloat} =
    propagate!(out, field, propagation_plan(model), propagation_workspace(model))

@inline function _require_propagation_output(out::ElectricField, model)
    out.metadata == propagation_output_metadata(model) || throw(InvalidConfiguration(
        "destination ElectricField metadata does not match the prepared propagation output"))
    return nothing
end

function propagate!(out::ElectricField, field::ElectricField, model::AbstractPropagationModel)
    _require_propagation_output(out, model)
    propagate!(out.values, field, model)
    return out
end
