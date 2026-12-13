"""
    SampledTransmissionPlan(input, amplitude_or_transmission; opd_m=nothing)

Plan pointwise multiplication by a sampled field transmission on the
`ElectricField` or `OpticalPlaneMetadata` grid `input`. Real samples in [0, 1]
are field amplitudes. Complex samples include phase and have magnitude at most
one, up to rounding. Optionally pair real amplitudes with an OPD map in
metres, which supplies phase `2π opd_m / λ` at the input wavelength.

Provide one-based host matrices already sampled on the declared grid, in
storage axis order. Preparation converts and snapshots the data, with one
explicit host-to-device copy for an accelerator input. Field metadata and
sampling are preserved. Use `prepare_optical_train` with the plan.
"""
struct SampledTransmissionPlan{M<:OpticalPlaneMetadata,C<:AbstractMatrix} <:
        AbstractPropagationPlan
    input_metadata::M
    transmission::C

    function SampledTransmissionPlan(input::OpticalPlaneMetadata,
        samples::AbstractMatrix{<:Number}; opd_m=nothing)
        _require_transmission_plane(input)
        _require_host_samples(samples, input, "sampled transmission")
        opd_to_phase = _transmission_opd_scale(input, samples, opd_m)
        T = real(input.numeric_type)
        transmission = Matrix{Complex{T}}(undef, input.dimensions)
        for i in eachindex(transmission, samples)
            value = _passive_transmission(T, samples[i])
            transmission[i] = isnothing(opd_m) ? value :
                value * _transmission_opd_phase(T, opd_to_phase, opd_m[i])
        end
        storage = _optical_coefficients(input.device, transmission)
        return new{typeof(input),typeof(storage)}(input, storage)
    end
end

SampledTransmissionPlan(field::ElectricField, samples::AbstractMatrix; kwargs...) =
    SampledTransmissionPlan(field.metadata, samples; kwargs...)

function _require_transmission_plane(metadata)
    metadata.numeric_type <: Union{ComplexF32,ComplexF64} || throw(
        InvalidConfiguration("scalar transmission requires ComplexF32 or ComplexF64 samples"))
    all(>(0), metadata.dimensions) || throw(
        DimensionMismatchError("scalar transmission requires a nonempty grid"))
    _require_coherent_field(metadata.coherence)
    return nothing
end

_require_coronagraph_pupil(::PupilPlane) = nothing
_require_coronagraph_pupil(::AbstractOpticalPlaneKind) =
    throw(InvalidConfiguration("coronagraph input must be a pupil-plane field"))

function _require_host_samples(samples, metadata, label)
    compute_device(samples) isa HostComputeDevice || throw(
        InvalidConfiguration("$label must be prepared in host storage"))
    Base.require_one_based_indexing(samples)
    size(samples) == metadata.dimensions || throw(
        DimensionMismatchError("$label must match the declared optical grid"))
    return nothing
end

function _passive_transmission(::Type{T}, sample::Real) where {T}
    0 <= sample <= 1 ||
        throw(InvalidConfiguration("field transmission amplitudes must be in [0, 1]"))
    return Complex{T}(sample)
end

function _passive_transmission(::Type{T}, sample::Complex) where {T}
    value = Complex{T}(sample)
    isfinite(value) && abs(value) <= 1 + 4eps(T) || throw(
        InvalidConfiguration("complex field transmission must be finite and passive"))
    return value
end

_transmission_opd_scale(input, samples, ::Nothing) = nothing
function _transmission_opd_scale(input, samples, opd_m::AbstractMatrix{<:Real})
    eltype(samples) <: Real || throw(
        InvalidConfiguration("an OPD map requires real field transmission amplitudes"))
    _require_host_samples(opd_m, input, "transmission OPD")
    return 2 / electric_field_wavelength(input.spectral)
end

function _transmission_opd_phase(::Type{T}, opd_to_phase, opd) where {T}
    half_cycles = opd_to_phase * opd
    isfinite(half_cycles) || throw(InvalidConfiguration("OPD phase must be finite"))
    return Complex{T}(cispi(half_cycles))
end

_optical_coefficients(::HostComputeDevice, values::Matrix{T}) where {T} =
    FixedSizeMatrixDefault{T}(values)

function _optical_coefficients(device, values::Matrix{T}) where {T}
    return _with_compute_device(device) do
        storage = allocate_array(compute_device_backend(device), T, size(values)...)
        copyto!(storage, values)
        storage
    end
end

propagation_output_metadata(plan::SampledTransmissionPlan) = plan.input_metadata

struct _PreparedTransmission{P<:SampledTransmissionPlan} <: AbstractPropagationModel
    plan::P
end

propagation_workspace(::_PreparedTransmission) = nothing

_prepare_optical_stage(field, plan::SampledTransmissionPlan) = _PreparedTransmission(plan)

@kernel function _transmit_kernel!(out, input, transmission)
    i, j = @index(Global, NTuple)
    @inbounds out[i, j] = input[i, j] * transmission[i, j]
end

function _enqueue_transmission!(::ScalarCPUStyle, out, input, transmission)
    @inbounds for j in axes(out, 2), i in axes(out, 1)
        out[i, j] = input[i, j] * transmission[i, j]
    end
    return out
end

function _enqueue_transmission!(style::AcceleratorStyle, out, input, transmission)
    launch_kernel_async!(style, _transmit_kernel!, out, input, transmission;
        ndrange=size(out))
    return out
end

function _require_local_propagation(out, field, plan)
    _require_plan_match(field, plan)
    _require_propagation_array_contract(out, propagation_output_metadata(plan),
        "coronagraph destination")
    Base.require_one_based_indexing(out, field.values)
    out !== field.values && Base.mightalias(out, field.values) && throw(
        InvalidConfiguration("coronagraph fields may be identical or disjoint"))
    return nothing
end

function propagate!(out::AbstractMatrix{<:Complex}, field::ElectricField,
    plan::SampledTransmissionPlan, ::Nothing)
    _require_local_propagation(out, field, plan)
    Base.mightalias(out, plan.transmission) && throw(
        InvalidConfiguration("destination must not alias prepared transmission"))
    return _with_compute_device(plan.input_metadata.device) do
        style = execution_style(out)
        _enqueue_transmission!(style, out, field.values, plan.transmission)
        synchronize_backend!(style)
        out
    end
end

"""
    PerfectCoronagraphPlan(input, reference)

Plan the ideal rank-one projection `U - b (bᴴU)/(bᴴb)` for a coherent field
`U` on a uniform pupil grid and a nonzero reference field `b`. The uniform
sample measure cancels from the projection ratio. The reference can be
complex and is supplied as a one-based host matrix already on the declared
grid. Preparation snapshots it. For an accelerator, coefficients and the
projected amplitude remain on the execution device during propagation.

Use `prepare_optical_train` with the plan. No focal-plane mask, pupil stop or
image propagation is implicit in this analytical reference model.
"""
struct PerfectCoronagraphPlan{M<:OpticalPlaneMetadata,B<:AbstractMatrix,R} <:
        AbstractPropagationPlan
    input_metadata::M
    basis::B
    projector::R

    function PerfectCoronagraphPlan(input::OpticalPlaneMetadata,
        reference::AbstractMatrix{<:Number})
        _require_transmission_plane(input)
        _require_coronagraph_pupil(input.kind)
        _require_host_samples(reference, input, "perfect coronagraph reference")
        E = input.numeric_type
        basis = Matrix{E}(reference)
        scale = maximum(abs, basis)
        isfinite(scale) && scale > 0 || throw(
            InvalidConfiguration("perfect coronagraph reference must be finite and nonzero"))
        basis ./= scale
        power = sum(abs2, basis)
        storage = _optical_coefficients(input.device, basis)
        projector = _perfect_projection_coefficients(input.device, basis, power)
        return new{typeof(input),typeof(storage),typeof(projector)}(input, storage, projector)
    end
end

PerfectCoronagraphPlan(field::ElectricField, reference::AbstractMatrix) =
    PerfectCoronagraphPlan(field.metadata, reference)

_perfect_projection_coefficients(::HostComputeDevice, basis, power) = inv(power)
function _perfect_projection_coefficients(device, basis, power)
    weights = reshape(conj.(basis) ./ power, 1, length(basis))
    return _optical_coefficients(device, weights)
end

propagation_output_metadata(plan::PerfectCoronagraphPlan) = plan.input_metadata

struct _PreparedPerfectCoronagraph{P<:PerfectCoronagraphPlan,W} <: AbstractPropagationModel
    plan::P
    workspace::W
end

function _prepare_optical_stage(field, plan::PerfectCoronagraphPlan)
    workspace = _perfect_workspace(plan.input_metadata.device, field.values)
    return _PreparedPerfectCoronagraph(plan, workspace)
end

_perfect_workspace(::HostComputeDevice, prototype) = nothing
function _perfect_workspace(device, prototype)
    return _with_compute_device(device) do
        similar(prototype, 1, 1)
    end
end

@kernel function _reject_reference_kernel!(out, input, basis, coefficient)
    i, j = @index(Global, NTuple)
    @inbounds out[i, j] = input[i, j] - basis[i, j] * coefficient[1, 1]
end

function _reject_reference!(::ScalarCPUStyle, out, input, plan, workspace)
    coefficient = plan.projector * dot(plan.basis, input)
    @inbounds for j in axes(out, 2), i in axes(out, 1)
        out[i, j] = input[i, j] - plan.basis[i, j] * coefficient
    end
    return out
end

function _reject_reference!(style::AcceleratorStyle, out, input, plan, workspace)
    mul!(workspace, plan.projector, reshape(input, length(input), 1))
    launch_kernel_async!(style, _reject_reference_kernel!, out, input,
        plan.basis, workspace; ndrange=size(out))
    return out
end

function propagate!(out::AbstractMatrix{<:Complex}, field::ElectricField,
    plan::PerfectCoronagraphPlan, workspace)
    _require_local_propagation(out, field, plan)
    Base.mightalias(out, plan.basis) && throw(
        InvalidConfiguration("destination must not alias the perfect coronagraph reference"))
    return _with_compute_device(plan.input_metadata.device) do
        style = execution_style(out)
        _reject_reference!(style, out, field.values, plan, workspace)
        synchronize_backend!(style)
        out
    end
end
