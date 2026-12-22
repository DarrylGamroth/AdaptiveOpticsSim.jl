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

# Backends may unwrap a transposed matrix and pass its orientation at
# launch. Otherwise retain the original indexing and specialize it away.
_hadamard_layout(weights) = (weights, nothing)

@kernel function complex_hadamard_kernel!(out, weights, n::Int, transposed)
    i, j = @index(Global, NTuple)
    if i <= n && j <= n
        x, y = ifelse(transposed === true, (j, i), (i, j))
        @inbounds out[i, j] *= weights[x, y]
    end
end

@inline function _fresnel_axis_phase(k, n, scale::T, last_bin) where {T}
    # The rectangular passband is separable along the same axes as the phase.
    bin = min(k, n - k)
    bin > last_bin && return zero(Complex{T})
    return cispi(scale * T(bin)^2)
end

_fresnel_axis_type(::ScalarCPUStyle, scale) = typeof(scale)
_fresnel_axis_type(style::AcceleratorStyle, scale) =
    KernelAbstractions.supports_float64(style.backend) ? Float64 : Float32

function _warn_fresnel_sampling(params::FresnelPropagationParams, band_limit_factor)
    (; padded_resolution, wavelength, input_sampling_m, distance_m) = params
    band_limit_factor * padded_resolution < 2 && return nothing  # Only DC survives.
    # At f = β/(2Δx), the slope of −πλzf² over one bin 1/(NΔx)
    # reaches π radians when |z| = N Δx² / (λ β).
    sampling_limit_m = padded_resolution * input_sampling_m^2 / wavelength / band_limit_factor
    if abs(distance_m) > sampling_limit_m
        @warn("Fresnel transfer phase may be undersampled at the band edge. " *
              "Check convergence on a wider grid at fixed pitch.",
              distance_m, sampling_limit_m, padded_resolution, input_sampling_m,
              wavelength_m=wavelength, band_limit_factor)
    end
    return nothing
end

function _fresnel_axis(prototype, params::FresnelPropagationParams, band_limit_factor)
    # H(k,l) = h(k) h(l), h(k) = exp(-iπ λ z k² / (N Δx)²).
    # Form the scale in physical parameter precision before converting it
    # to the backend's axis precision. The product is stored in field precision.
    n = params.padded_resolution
    scale = -params.wavelength * params.distance_m / (n * params.input_sampling_m)^2
    style = execution_style(prototype)
    W = _fresnel_axis_type(style, scale)
    axis = similar(prototype, Complex{W}, n)
    T = real(eltype(prototype))
    last_bin = band_limit_factor == 1 ? n ÷ 2 : floor(Int, band_limit_factor * T(n) / 2)
    axis .= _fresnel_axis_phase.(0:(n - 1), n, W(scale), last_bin)
    return axis
end

# For repeated atmospheric drifts, a backend can retain h instead of H.
# Round only the product, at the same point as the dense coefficient write.
struct _SeparableFresnel{T,V} <: AbstractMatrix{T}
    axis::V
end

Base.size(h::_SeparableFresnel) = (length(h.axis), length(h.axis))
Base.@propagate_inbounds Base.getindex(h::_SeparableFresnel{T}, i::Int, j::Int) where {T} =
    T(h.axis[i] * h.axis[j])

function Adapt.adapt_structure(to, h::_SeparableFresnel{T}) where {T}
    axis = Adapt.adapt(to, h.axis)
    return _SeparableFresnel{T,typeof(axis)}(axis)
end

_prefer_separable_fresnel(values) = false

_require_fresnel_spectrum(::_NativeFresnelFFT, scratch, plan) = nothing

function _require_fresnel_spectrum(fft::_TransposedFFT, scratch, plan)
    _require_propagation_array_contract(fft.spectrum, plan.input_metadata,
        "Fresnel transposed spectrum")
    (Base.mightalias(fft.spectrum, scratch) || Base.mightalias(fft.spectrum, plan.transfer)) &&
        throw(InvalidConfiguration("Fresnel transposed spectrum must have separate storage"))
    return nothing
end

function _require_fresnel_buffers(plan, buffer)
    _require_propagation_array_contract(
        plan.transfer,
        plan.output_metadata,
        "Fresnel transfer coefficients",
    )
    _require_propagation_array_contract(
        buffer,
        plan.input_metadata,
        "Fresnel FFT input",
    )
    _require_propagation_array_contract(
        buffer,
        plan.output_metadata,
        "Fresnel FFT output",
    )
    Base.mightalias(buffer, plan.transfer) && throw(
        InvalidConfiguration("Fresnel FFT storage and transfer coefficients must not alias"))
    return nothing
end

function _require_propagation_plan_workspace(
    plan::FresnelPropagationPlan,
    workspace::FresnelPropagationWorkspace,
)
    _require_fresnel_buffers(plan, workspace.scratch)
    _require_fresnel_spectrum(workspace.fft, workspace.scratch, plan)
    return workspace
end

function FresnelPropagation(field::ElectricField; kwargs...)
    plan = FresnelPropagationPlan(field; kwargs...)
    return FresnelPropagation(plan, FresnelPropagationWorkspace(plan, field.values))
end

FresnelPropagationPlan(field::ElectricField; kwargs...) =
    FresnelPropagationPlan(field.metadata; kwargs...)

function _prepare_fresnel_transfer(input::OpticalPlaneMetadata, distance_m::Real;
    band_limit_factor=1, prototype=nothing)
    _require_propagation_grid(input, "Fresnel propagation")
    n = input.dimensions[1]
    wavelength = electric_field_wavelength(input.spectral)
    input_sampling = input.sampling[1]
    T = promote_type(Float64, typeof(wavelength), typeof(input_sampling), typeof(distance_m))
    params = FresnelPropagationParams{T}(
        n,
        wavelength,
        input_sampling,
        input_sampling,
        distance_m,
    )
    _warn_fresnel_sampling(params, band_limit_factor)
    transfer = _with_compute_device(input.device) do
        if _prefer_separable_fresnel(prototype)
            axis = _fresnel_axis(prototype, params, band_limit_factor)
            synchronize_backend!(execution_style(prototype))
            return _SeparableFresnel{eltype(prototype),typeof(axis)}(axis)
        end
        values = allocate_array(input.backend, input.numeric_type, n, n)
        axis = _fresnel_axis(values, params, band_limit_factor)
        values .= axis .* transpose(axis)
        synchronize_backend!(execution_style(values))
        return values
    end
    return params, transfer
end

"""
Build Fresnel transfer coefficients from an input plane without preparing an FFT.
Wavelength, pitch and distance share a promoted type of at least Float64.
The input field determines the storage precision of the transfer plane.

Preparation warns when |z| > N Δx² / λ on the supplied grid. This conservative
full-band check leaves the periodic transfer and the grid unchanged.
"""
function FresnelPropagationPlan(input::OpticalPlaneMetadata; distance_m::Real,
    output_kind::AbstractOpticalPlaneKind=IntermediatePlane())
    params, transfer = _prepare_fresnel_transfer(input, distance_m)
    output_metadata = OpticalPlaneMetadata(output_kind, transfer;
        coordinate_domain=MetricCoordinates(),
        input.sampling, input.origin, input.centering, input.orientation, input.spectral,
        input.normalization, input.spatial_measure, input.coherence)
    return FresnelPropagationPlan(params, input, output_metadata, transfer)
end

# The backward axis transforms are unscaled. Apply the complete 1/(nx*ny)
# once, after the final axis, just as in a native two-dimensional IFFT.
function _fresnel_backward_axis!(values, dims)
    scale = one(real(eltype(values))) / length(values)
    return scale * plan_bfft_backend!(values, dims)
end

function _prepare_fresnel_fft(values)
    _prefer_transposed_fft(values) && return _prepare_inplace_fft(
        _plan_transposed_fft(values, _fresnel_backward_axis!))
    return _native_fresnel_fft(values)
end

function _native_fresnel_fft(values)
    return _NativeFresnelFFT(_prepare_inplace_fft(plan_fft_backend!(values)),
        _prepare_inplace_fft(plan_ifft_backend!(values)))
end

function FresnelPropagationWorkspace(
    plan::FresnelPropagationPlan,
    prototype::AbstractMatrix,
)
    _require_propagation_array_contract(
        prototype, plan.input_metadata, "Fresnel workspace prototype")
    workspace = _with_compute_device(plan.input_metadata.device) do
        scratch = similar(prototype)
        FresnelPropagationWorkspace(scratch, _prepare_fresnel_fft(scratch))
    end
    return _require_propagation_plan_workspace(plan, workspace)
end

function _complex_hadamard_async!(::ScalarCPUStyle, out::AbstractMatrix{Complex{T}}, weights::AbstractMatrix{Complex{T}}) where {T<:AbstractFloat}
    n, m = size(out)
    @inbounds for j in 1:m, i in 1:n
        out[i, j] *= weights[i, j]
    end
    return out
end

function _complex_hadamard_async!(style::AcceleratorStyle, out::AbstractMatrix{Complex{T}}, weights::AbstractMatrix{Complex{T}}) where {T<:AbstractFloat}
    matrix, transposed = _hadamard_layout(weights)
    launch_kernel_async!(style, complex_hadamard_kernel!, out, matrix, size(out, 1),
        transposed; ndrange=size(out))
    return out
end

function _complex_hadamard!(style, out, weights)
    _complex_hadamard_async!(style, out, weights)
    synchronize_backend!(style)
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

# A graph owns a fixed, packed destination for each drift. Match its
# destination alignment. Device capture also requires the exact address.
struct _BoundFresnel{P<:FresnelPropagationPlan,D<:AbstractMatrix,F} <: AbstractPropagationModel
    plan::P
    destination::D
    workspace::F
end

function _bind_fresnel(field, plan, out::ElectricField)
    _require_plan_match(field, plan)
    _require_propagation_output(out, plan)
    _require_fresnel_buffers(plan, out.values)
    Base.mightalias(out.values, field.values) && throw(
        InvalidConfiguration("a graph Fresnel destination must preserve its input"))
    fft = _with_compute_device(plan.input_metadata.device) do
        _prepare_fresnel_fft(out.values)
    end
    _require_fresnel_spectrum(fft, out.values, plan)
    return _BoundFresnel(plan, out.values, fft)
end

function _enqueue_bound_fresnel!(out, field, model::_BoundFresnel)
    out === model.destination || throw(InvalidConfiguration("Fresnel graph destination changed"))
    copyto_backend_async!(out, field.values)
    return _enqueue_fresnel!(out, model.plan.transfer, model.workspace)
end

# A train containing a synchronous custom stage uses ordinary propagation.
function propagate!(out::AbstractMatrix{Complex{T}}, field::ElectricField,
        model::_BoundFresnel) where {T<:AbstractFloat}
    _require_model_match(field, model)
    _enqueue_bound_fresnel!(out, field, model)
    synchronize_backend!(execution_style(out))
    return out
end

_copy_fresnel_samples!(out, input) = copyto!(out, input)

function propagate_fresnel_field!(out::AbstractMatrix{Complex{T}}, input::AbstractMatrix{Complex{T}},
        scratch::AbstractMatrix{Complex{T}}, transfer::AbstractMatrix{Complex{T}}, fft) where {T<:AbstractFloat}
    size(out) == size(input) == size(scratch) == size(transfer) ||
        _propagation_size_error(size(input, 1))
    _copy_fresnel_samples!(scratch, input)
    _enqueue_fresnel!(scratch, transfer, fft)
    _copy_fresnel_samples!(out, scratch)
    synchronize_backend!(execution_style(out))
    return out
end

function propagate!(out::AbstractMatrix{Complex{T}},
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
