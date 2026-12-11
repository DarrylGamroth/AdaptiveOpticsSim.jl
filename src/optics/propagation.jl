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

struct FraunhoferPropagationParams{T<:AbstractFloat}
    padded_resolution::Int
    wavelength::T
    input_sampling_m::T
    output_sampling_rad::T
end

"""Run-immutable Fraunhofer sampling and optical-plane contract."""
struct FraunhoferPropagationPlan{
    P<:FraunhoferPropagationParams,
    I<:OpticalPlaneMetadata,
    O<:OpticalPlaneMetadata,
} <: AbstractPropagationPlan
    params::P
    input_metadata::I
    output_metadata::O
end

"""Replaceable single-writer scratch and FFT resource for Fraunhofer propagation."""
struct FraunhoferPropagationWorkspace{C<:AbstractMatrix,P}
    scratch::C
    fft_plan::P
end

"""Prepared Fraunhofer propagation plan/workspace pair."""
struct FraunhoferPropagation{
    P<:FraunhoferPropagationPlan,
    W<:FraunhoferPropagationWorkspace,
} <: AbstractPropagationModel
    plan::P
    workspace::W

    function FraunhoferPropagation(plan::P, workspace::W) where {
        P<:FraunhoferPropagationPlan,
        W<:FraunhoferPropagationWorkspace,
    }
        _require_propagation_plan_workspace(plan, workspace)
        return new{P,W}(plan, workspace)
    end
end

struct FresnelPropagationParams{T<:AbstractFloat}
    padded_resolution::Int
    wavelength::T
    input_sampling_m::T
    output_sampling_m::T
    distance_m::T
end

"""Run-immutable Fresnel contract and backend-resident transfer operator."""
struct FresnelPropagationPlan{
    P<:FresnelPropagationParams,
    I<:OpticalPlaneMetadata,
    O<:OpticalPlaneMetadata,
    M<:AbstractMatrix,
} <: AbstractPropagationPlan
    params::P
    input_metadata::I
    output_metadata::O
    transfer::M
end

struct _NativeFresnelFFT{F,I}
    forward::F
    inverse::I
end

"""Replaceable single-writer scratch and FFT resources for Fresnel propagation."""
struct FresnelPropagationWorkspace{C<:AbstractMatrix,F}
    scratch::C
    fft::F
end

"""Prepared Fresnel propagation plan/workspace pair."""
struct FresnelPropagation{
    P<:FresnelPropagationPlan,
    W<:FresnelPropagationWorkspace,
} <: AbstractPropagationModel
    plan::P
    workspace::W

    function FresnelPropagation(plan::P, workspace::W) where {
        P<:FresnelPropagationPlan,
        W<:FresnelPropagationWorkspace,
    }
        _require_propagation_plan_workspace(plan, workspace)
        return new{P,W}(plan, workspace)
    end
end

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

@kernel function complex_scale_copy_kernel!(out, input, scale, n::Int)
    i, j = @index(Global, NTuple)
    if i <= n && j <= n
        @inbounds out[i, j] = input[i, j] * scale
    end
end

@kernel function complex_hadamard_kernel!(out, weights, n::Int)
    i, j = @index(Global, NTuple)
    if i <= n && j <= n
        @inbounds out[i, j] *= weights[i, j]
    end
end

@kernel function fresnel_transfer_kernel!(transfer, freqs, coeff, n::Int)
    i, j = @index(Global, NTuple)
    if i <= n && j <= n
        @inbounds begin
            fx = freqs[i]
            fy = freqs[j]
            transfer[i, j] = cis(coeff * (fx * fx + fy * fy))
        end
    end
end

@inline function _fraunhofer_output_sampling(field::ElectricField)
    T = real(eltype(field.values))
    n = field.metadata.dimensions[1]
    input_sampling = field.metadata.sampling[1]
    return T(electric_field_wavelength(field) / (n * input_sampling))
end

function _fraunhofer_output_metadata(
    field::ElectricField,
    storage::AbstractMatrix,
    output_sampling,
    coherence::AbstractCombinationPolicy,
)
    return OpticalPlaneMetadata(
        FocalPlane(),
        storage;
        coordinate_domain=AngularCoordinates(),
        sampling=(output_sampling, output_sampling),
        orientation=field.metadata.orientation,
        spectral=field.metadata.spectral,
        normalization=field.metadata.normalization,
        spatial_measure=field.metadata.spatial_measure,
        coherence=coherence,
    )
end

function _require_propagation_array_contract(
    storage::AbstractMatrix,
    metadata::OpticalPlaneMetadata,
    label::AbstractString,
)
    size(storage) == metadata.dimensions || throw(DimensionMismatchError(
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

function _require_propagation_plan_workspace(
    plan::FraunhoferPropagationPlan,
    workspace::FraunhoferPropagationWorkspace,
)
    _require_propagation_array_contract(
        workspace.scratch,
        plan.output_metadata,
        "Fraunhofer workspace scratch",
    )
    return workspace
end

_require_fresnel_spectrum(::_NativeFresnelFFT, scratch, plan) = nothing

function _require_fresnel_spectrum(fft::_TransposedFFT, scratch, plan)
    _require_propagation_array_contract(fft.spectrum, plan.input_metadata,
        "Fresnel transposed spectrum")
    (Base.mightalias(fft.spectrum, scratch) || Base.mightalias(fft.spectrum, plan.transfer)) &&
        throw(InvalidConfiguration("Fresnel transposed spectrum must have separate storage"))
    return nothing
end

function _require_propagation_plan_workspace(
    plan::FresnelPropagationPlan,
    workspace::FresnelPropagationWorkspace,
)
    _require_propagation_array_contract(
        plan.transfer,
        plan.output_metadata,
        "Fresnel transfer coefficients",
    )
    _require_propagation_array_contract(
        workspace.scratch,
        plan.input_metadata,
        "Fresnel input scratch",
    )
    _require_propagation_array_contract(
        workspace.scratch,
        plan.output_metadata,
        "Fresnel output scratch",
    )
    Base.mightalias(workspace.scratch, plan.transfer) && throw(
        InvalidConfiguration(
            "Fresnel scratch and transfer coefficients must not alias"))
    _require_fresnel_spectrum(workspace.fft, workspace.scratch, plan)
    return workspace
end

function FraunhoferPropagation(field::ElectricField)
    require_centered_plane_geometry(field.metadata;
        label="Fraunhofer input ElectricField")
    require_metric_coordinates(field.metadata;
        label="Fraunhofer input ElectricField")
    T = real(eltype(field.values))
    n = field.metadata.dimensions[1]
    n == field.metadata.dimensions[2] || throw(DimensionMismatchError(
        "Fraunhofer propagation requires a square ElectricField"))
    input_sampling = field.metadata.sampling[1]
    field.metadata.sampling[2] == input_sampling ||
        throw(InvalidConfiguration(
            "Fraunhofer propagation currently requires equal axis sampling"))
    scratch = similar(field.values)
    fft_plan = plan_fft_backend!(scratch)
    wavelength_m = electric_field_wavelength(field)
    output_sampling = _fraunhofer_output_sampling(field)
    params = FraunhoferPropagationParams{T}(
        n,
        wavelength_m,
        input_sampling,
        output_sampling,
    )
    output_metadata = _fraunhofer_output_metadata(
        field,
        scratch,
        output_sampling,
        field.metadata.coherence,
    )
    plan = FraunhoferPropagationPlan(params, field.metadata, output_metadata)
    workspace = FraunhoferPropagationWorkspace(scratch, fft_plan)
    return FraunhoferPropagation(plan, workspace)
end

function FresnelPropagation(field::ElectricField; distance_m::Real,
    output_kind::AbstractOpticalPlaneKind=IntermediatePlane())
    plan = _fresnel_plan(field, distance_m, output_kind)
    return FresnelPropagation(plan, FresnelPropagationWorkspace(plan, field.values))
end

function _fresnel_plan(field::ElectricField, distance_m, output_kind)
    require_centered_plane_geometry(field.metadata;
        label="Fresnel input ElectricField")
    require_metric_coordinates(field.metadata;
        label="Fresnel input ElectricField")
    T = real(eltype(field.values))
    n = field.metadata.dimensions[1]
    n == field.metadata.dimensions[2] || throw(DimensionMismatchError(
        "Fresnel propagation requires a square ElectricField"))
    input_sampling = field.metadata.sampling[1]
    field.metadata.sampling[2] == input_sampling ||
        throw(InvalidConfiguration(
            "Fresnel propagation currently requires equal axis sampling"))
    freqs = similar(field.values, T, n)
    transfer = similar(field.values)
    params = FresnelPropagationParams{T}(
        n,
        electric_field_wavelength(field),
        input_sampling,
        input_sampling,
        T(distance_m),
    )
    output_metadata = OpticalPlaneMetadata(output_kind, transfer;
        coordinate_domain=MetricCoordinates(),
        sampling=field.metadata.sampling,
        orientation=field.metadata.orientation,
        spectral=field.metadata.spectral,
        normalization=field.metadata.normalization,
        spatial_measure=field.metadata.spatial_measure,
        coherence=field.metadata.coherence)
    coeff = -T(pi) * params.wavelength * params.distance_m
    fftfreq!(freqs, params.padded_resolution; d=params.input_sampling_m)
    build_fresnel_transfer!(execution_style(transfer), transfer, freqs,
        coeff)
    return FresnelPropagationPlan(params, field.metadata, output_metadata, transfer)
end

function FraunhoferPropagationWorkspace(
    plan::FraunhoferPropagationPlan,
    prototype::AbstractMatrix,
)
    _require_propagation_array_contract(
        prototype, plan.input_metadata, "Fraunhofer workspace prototype")
    scratch = similar(prototype)
    workspace = FraunhoferPropagationWorkspace(
        scratch, plan_fft_backend!(scratch))
    return _require_propagation_plan_workspace(plan, workspace)
end

# The backward axis transforms are unscaled. Apply the complete 1/(nx*ny)
# once, after the final axis, just as in a native two-dimensional IFFT.
function _fresnel_backward_axis!(values, dims)
    scale = one(real(eltype(values))) / length(values)
    return scale * plan_bfft_backend!(values, dims)
end

function _prepare_fresnel_fft(values)
    _prefer_transposed_fft(values) && return _plan_transposed_fft(values, _fresnel_backward_axis!)
    return _NativeFresnelFFT(plan_fft_backend!(values), plan_ifft_backend!(values))
end

function FresnelPropagationWorkspace(
    plan::FresnelPropagationPlan,
    prototype::AbstractMatrix,
)
    _require_propagation_array_contract(
        prototype, plan.input_metadata, "Fresnel workspace prototype")
    scratch = similar(prototype)
    workspace = FresnelPropagationWorkspace(scratch, _prepare_fresnel_fft(scratch))
    return _require_propagation_plan_workspace(plan, workspace)
end

function _propagation_size_error(resolution::Int)
    throw(DimensionMismatchError("propagated field size must match propagation resolution $resolution"))
end

function _require_plan_match(field::ElectricField, plan::AbstractPropagationPlan)
    field.metadata == propagation_input_metadata(plan) || throw(InvalidConfiguration(
        "ElectricField metadata does not match the prepared propagation input"))
    return plan
end

@inline _require_model_match(field::ElectricField,
    model::AbstractPropagationModel) =
    (_require_plan_match(field, propagation_plan(model)); model)

function _complex_scale_copy!(::ScalarCPUStyle, out::AbstractMatrix{Complex{T}}, input::AbstractMatrix{Complex{T}}, scale::T) where {T<:AbstractFloat}
    n, m = size(out)
    @inbounds for j in 1:m, i in 1:n
        out[i, j] = input[i, j] * scale
    end
    return out
end

function _complex_scale_copy!(style::AcceleratorStyle, out::AbstractMatrix{Complex{T}}, input::AbstractMatrix{Complex{T}}, scale::T) where {T<:AbstractFloat}
    launch_kernel!(style, complex_scale_copy_kernel!, out, input, scale, size(out, 1); ndrange=size(out))
    return out
end

function _complex_hadamard_async!(::ScalarCPUStyle, out::AbstractMatrix{Complex{T}}, weights::AbstractMatrix{Complex{T}}) where {T<:AbstractFloat}
    n, m = size(out)
    @inbounds for j in 1:m, i in 1:n
        out[i, j] *= weights[i, j]
    end
    return out
end

function _complex_hadamard_async!(style::AcceleratorStyle, out::AbstractMatrix{Complex{T}}, weights::AbstractMatrix{Complex{T}}) where {T<:AbstractFloat}
    launch_kernel_async!(style, complex_hadamard_kernel!, out, weights, size(out, 1); ndrange=size(out))
    return out
end

function _complex_hadamard!(style, out, weights)
    _complex_hadamard_async!(style, out, weights)
    synchronize_backend!(style)
    return out
end

function build_fresnel_transfer!(::ScalarCPUStyle, transfer::AbstractMatrix{Complex{T}}, freqs::AbstractVector{T}, coeff::T) where {T<:AbstractFloat}
    n = length(freqs)
    @inbounds for j in 1:n, i in 1:n
        fx = freqs[i]
        fy = freqs[j]
        transfer[i, j] = cis(coeff * (fx * fx + fy * fy))
    end
    return transfer
end

function build_fresnel_transfer!(style::AcceleratorStyle, transfer::AbstractMatrix{Complex{T}}, freqs::AbstractVector{T}, coeff::T) where {T<:AbstractFloat}
    launch_kernel!(style, fresnel_transfer_kernel!, transfer, freqs, coeff, length(freqs); ndrange=size(transfer))
    return transfer
end

function _fraunhofer_fft!(scratch::AbstractMatrix{Complex{T}},
    input::AbstractMatrix{Complex{T}}, fft_plan) where {T<:AbstractFloat}
    size(scratch) == size(input) || _propagation_size_error(size(input, 1))
    copyto!(scratch, input)
    execute_fft_plan!(scratch, fft_plan)
    return scratch
end

function propagate_fraunhofer_field!(out::AbstractMatrix{Complex{T}}, input::AbstractMatrix{Complex{T}}, scratch::AbstractMatrix{Complex{T}}, fft_plan) where {T<:AbstractFloat}
    size(out) == size(input) || _propagation_size_error(size(input, 1))
    _fraunhofer_fft!(scratch, input, fft_plan)
    _complex_scale_copy!(execution_style(out), out, scratch, inv(T(size(input, 1))))
    return out
end

# Consecutive drifts update the same field and reuse the prepared FFT resources
# on the current stream. The caller owns completion.
function _enqueue_fresnel!(values, transfer, fft::_NativeFresnelFFT)
    enqueue_fft_plan!(values, fft.forward)
    _complex_hadamard_async!(execution_style(values), values, transfer)
    enqueue_fft_plan!(values, fft.inverse)
    return values
end

function _enqueue_fresnel!(values, transfer, fft::_TransposedFFT)
    style = execution_style(values)
    _transform_transposed!(fft.spectrum, values, fft.forward, style,
        launch_kernel_async!, enqueue_fft_plan!)
    # The spectrum is in (fy, fx) order. Transpose H without conjugating it.
    _complex_hadamard_async!(style, fft.spectrum, transpose(transfer))
    _transform_transposed!(values, fft.spectrum, fft.backward, style,
        launch_kernel_async!, enqueue_fft_plan!)
    return values
end

function propagate_fresnel_field!(out::AbstractMatrix{Complex{T}}, input::AbstractMatrix{Complex{T}},
    scratch::AbstractMatrix{Complex{T}}, transfer::AbstractMatrix{Complex{T}},
    fft) where {T<:AbstractFloat}
    size(out) == size(input) == size(scratch) == size(transfer) ||
        _propagation_size_error(size(input, 1))
    copyto!(scratch, input)
    _enqueue_fresnel!(scratch, transfer, fft)
    copyto!(out, scratch)
    synchronize_backend!(execution_style(out))
    return out
end

function propagate_field!(out::AbstractMatrix{Complex{T}},
    field::ElectricField, plan::FraunhoferPropagationPlan,
    workspace::FraunhoferPropagationWorkspace) where {T<:AbstractFloat}
    _require_plan_match(field, plan)
    size(out) == size(field.values) ||
        _propagation_size_error(plan.params.padded_resolution)
    require_same_backend(out, field)
    _require_propagation_plan_workspace(plan, workspace)
    return propagate_fraunhofer_field!(out, field.values,
        workspace.scratch, workspace.fft_plan)
end

@inline propagate_field!(out::AbstractMatrix{Complex{T}},
    field::ElectricField, model::FraunhoferPropagation) where {
    T<:AbstractFloat,
} = propagate_field!(out, field, model.plan, model.workspace)

function propagate_field!(out::ElectricField, field::ElectricField,
    model::FraunhoferPropagation)
    out.metadata == model.plan.output_metadata || throw(InvalidConfiguration(
        "destination ElectricField metadata does not match the prepared Fraunhofer output"))
    propagate_field!(out.values, field, model)
    return out
end

function propagate_field!(out::AbstractMatrix{Complex{T}},
    field::ElectricField, plan::FresnelPropagationPlan,
    workspace::FresnelPropagationWorkspace) where {T<:AbstractFloat}
    _require_plan_match(field, plan)
    size(out) == size(field.values) ||
        _propagation_size_error(plan.params.padded_resolution)
    require_same_backend(out, field)
    _require_propagation_plan_workspace(plan, workspace)
    return propagate_fresnel_field!(out, field.values,
        workspace.scratch, plan.transfer, workspace.fft)
end

@inline propagate_field!(out::AbstractMatrix{Complex{T}},
    field::ElectricField, model::FresnelPropagation) where {
    T<:AbstractFloat,
} = propagate_field!(out, field, model.plan, model.workspace)

function propagate_field!(out::ElectricField, field::ElectricField,
    model::FresnelPropagation)
    out.metadata == model.plan.output_metadata || throw(InvalidConfiguration(
        "destination ElectricField metadata does not match the prepared Fresnel output"))
    propagate_field!(out.values, field, model)
    return out
end

function propagation_output(field::ElectricField,
    model::AbstractPropagationModel)
    _require_model_match(field, model)
    values = similar(field.values)
    return ElectricField(propagation_output_metadata(model), values)
end

function IntensityMap(field::ElectricField,
    model::FraunhoferPropagation)
    _require_model_match(field, model)
    _require_coherent_field(field.metadata.coherence)
    T = real(eltype(field.values))
    output_metadata = propagation_output_metadata(model)
    values = similar(field.values, T, output_metadata.dimensions...)
    fill!(values, zero(T))
    metadata = OpticalPlaneMetadata(output_metadata.kind, values;
        coordinate_domain=output_metadata.coordinate_domain,
        sampling=output_metadata.sampling,
        origin=output_metadata.origin,
        centering=output_metadata.centering,
        orientation=output_metadata.orientation,
        spectral=output_metadata.spectral,
        normalization=output_metadata.normalization,
        spatial_measure=output_metadata.spatial_measure,
        coherence=IncoherentIntensityAddition(),
        device=output_metadata.device)
    return IntensityMap(metadata, values)
end

# The raw FFT magnitude can overflow when squared even if the intensity is finite.
@inline _scaled_abs2(z, amplitude_scale) = abs2(z * amplitude_scale)

function fraunhofer_intensity_from_field!(out::AbstractMatrix{T},
    field::ElectricField, plan::FraunhoferPropagationPlan,
    workspace::FraunhoferPropagationWorkspace) where {T<:AbstractFloat}
    _require_plan_match(field, plan)
    size(out) == size(field.values) ||
        throw(DimensionMismatchError("Fraunhofer intensity output must match ElectricField size"))
    require_same_backend(out, field)
    _require_propagation_plan_workspace(plan, workspace)
    spectrum = _fraunhofer_fft!(workspace.scratch, field.values, workspace.fft_plan)
    scale = inv(T(size(spectrum, 1)))
    _intensity!(execution_style(out), out, spectrum, z -> _scaled_abs2(z, scale))
    return out
end

@inline fraunhofer_intensity_from_field!(out::AbstractMatrix{T},
    field::ElectricField, model::FraunhoferPropagation) where {
    T<:AbstractFloat,
} = fraunhofer_intensity_from_field!(out, field, model.plan,
    model.workspace)

function fraunhofer_intensity_from_field!(out::IntensityMap,
    field::ElectricField, model::FraunhoferPropagation)
    output_metadata = propagation_output_metadata(model)
    require_same_plane_grid(out.metadata, output_metadata;
        label="Fraunhofer intensity destination",
        require_numeric_type=false)
    require_compatible_radiometry(out.metadata, output_metadata;
        label="Fraunhofer intensity destination")
    _require_incoherent_policy(out.metadata.coherence,
        "Fraunhofer intensity destination")
    fraunhofer_intensity_from_field!(out.values, field, model)
    return out
end

function fraunhofer_intensity_stack!(intensity_stack::AbstractArray{T,3}, field_stack::AbstractArray{Complex{T},3}, fft_stack_plan) where {T<:AbstractFloat}
    execute_fft_plan!(field_stack, fft_stack_plan)
    amplitude_scale = inv(sqrt(T(size(field_stack, 1)) * T(size(field_stack, 2))))
    @. intensity_stack = _scaled_abs2(field_stack, amplitude_scale)
    return intensity_stack
end
