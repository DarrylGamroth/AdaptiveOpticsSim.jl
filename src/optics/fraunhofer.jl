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
    V<:AbstractVector,
} <: AbstractPropagationPlan
    params::P
    input_metadata::I
    output_metadata::O
    pre_fft_phases::V
    post_fft_phases::V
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

# With zero-based indices, pupil center a and focal center b=(N-1)/2,
# F[p,q] = P(a,p+q-2b) FFT(U[i,j] P(b,i+j))[p,q] / N, P(c,s)=exp(2πi c s/N).
function _fraunhofer_centering_phases(prototype::AbstractArray{Complex{T}}, n::Int,
    centering::PlaneCentering=axis_centering(n)) where {T}
    return _fraunhofer_centering_phases(compute_device(prototype), T, n, centering)
end

function _fraunhofer_centering_phases(device, ::Type{T}, n::Int, centering::PlaneCentering) where {T}
    phases = FixedSizeVectorDefault{Complex{T}}(undef, 2n - 1)
    # P(c,s) = (-1)^s cispi(-(N-2c)s/N). Keep the angle small before rounding to T.
    gap = n - _twice_axis_center(n, centering)
    for s in 0:(2n - 2)
        phase = cispi(-gap * s / n)
        phases[s + 1] = isodd(s) ? -phase : phase
    end
    return _store_fraunhofer_phases(device, phases)
end

_store_fraunhofer_phases(::HostComputeDevice, phases) = phases
function _store_fraunhofer_phases(device, phases)
    return _with_compute_device(device) do
        values = allocate_array(compute_device_backend(device), eltype(phases), length(phases))
        copyto!(values, collect(phases))
    end
end

# P(b, i+j) is constant on each anti-diagonal. Expose the sampled plane
# to broadcasts and kernels while keeping only 2n-1 complex coefficients.
struct _CenteringPhasor{T,V<:AbstractVector{T}} <: AbstractMatrix{T}
    phases::V
end

Adapt.@adapt_structure _CenteringPhasor
Base.size(p::_CenteringPhasor) = ntuple(_ -> cld(length(p.phases), 2), 2)
Base.@propagate_inbounds function Base.getindex(p::_CenteringPhasor, i::Int, j::Int)
    @boundscheck checkbounds(p, i, j)
    return @inbounds p.phases[i + j - 1]
end

@inline function _fraunhofer_phase_sample(value, phases, s, scale)
    phase = @inbounds phases[abs(s) + 1]
    return (value * scale) * (s < 0 ? conj(phase) : phase)
end

@kernel function fraunhofer_phase_copy_kernel!(out, input, phases, offset, scale)
    i, j = @index(Global, NTuple)
    @inbounds out[i, j] = _fraunhofer_phase_sample(input[i, j], phases, i + j - 2 - offset, scale)
end

function FraunhoferPropagationParams(input::OpticalPlaneMetadata)
    n = input.dimensions[1]
    λ = electric_field_wavelength(input.spectral)
    dx = input.sampling[1]
    # Δθ = λ / (N Δx). Promote before forming the physical width of the grid.
    P = promote_type(Float64, typeof(λ), typeof(dx))
    return FraunhoferPropagationParams(n, P(λ), P(dx), P(λ) / (n * P(dx)))
end

function _fraunhofer_output_metadata(
    input::OpticalPlaneMetadata,
    output_type::Type,
    output_sampling,
    coherence::AbstractCombinationPolicy,
)
    return _plane_metadata(
        FocalPlane(), input.dimensions, output_type, input.backend, input.device;
        coordinate_domain=AngularCoordinates(),
        sampling=(output_sampling, output_sampling),
        input.orientation, input.spectral, input.normalization, input.spatial_measure, coherence,
    )
end

function _require_propagation_plan_workspace(
    plan::FraunhoferPropagationPlan,
    workspace::FraunhoferPropagationWorkspace,
)
    n = plan.params.padded_resolution
    plan.input_metadata.dimensions == (n, n) == plan.output_metadata.dimensions ||
        _propagation_size_error(n)
    Base.require_one_based_indexing(workspace.scratch)
    _require_propagation_array_contract(
        workspace.scratch,
        plan.output_metadata,
        "Fraunhofer workspace scratch",
    )
    for phases in (plan.pre_fft_phases, plan.post_fft_phases)
        Base.require_one_based_indexing(phases)
        _require_propagation_array_contract(phases, plan.input_metadata,
            "Fraunhofer centering phases"; dimensions=(2n - 1,))
        Base.mightalias(workspace.scratch, phases) && throw(
            InvalidConfiguration("Fraunhofer scratch and centering phases must have separate storage"))
    end
    return workspace
end

function FraunhoferPropagation(field::ElectricField)
    plan = FraunhoferPropagationPlan(field)
    return FraunhoferPropagation(plan, FraunhoferPropagationWorkspace(plan, field.values))
end

FraunhoferPropagationPlan(field::ElectricField) = FraunhoferPropagationPlan(field.metadata)

"""
Plan the focal grid and centering phases without allocating a field or preparing an FFT.
Wavelength, pupil pitch and angular sampling share a promoted type of at least
Float64. Centering phases and the propagated field retain the sample precision.
"""
function FraunhoferPropagationPlan(input::OpticalPlaneMetadata)
    _require_propagation_grid(input, "Fraunhofer propagation")
    T = real(input.numeric_type)
    n = input.dimensions[1]
    params = FraunhoferPropagationParams(input)
    output = _fraunhofer_output_metadata(input, input.numeric_type,
        params.output_sampling_rad, input.coherence)
    pre_fft_phases = _fraunhofer_centering_phases(input.device, T, n, output.centering[1])
    post_fft_phases = input.centering == output.centering ? pre_fft_phases :
        _fraunhofer_centering_phases(input.device, T, n, input.centering[1])
    return FraunhoferPropagationPlan(params, input, output, pre_fft_phases, post_fft_phases)
end

function FraunhoferPropagationWorkspace(
    plan::FraunhoferPropagationPlan,
    prototype::AbstractMatrix,
)
    _require_propagation_array_contract(
        prototype, plan.input_metadata, "Fraunhofer workspace prototype")
    workspace = _with_compute_device(plan.input_metadata.device) do
        scratch = similar(prototype)
        fft = _plan_workspace_fft!(plan_fft_backend!, scratch)
        FraunhoferPropagationWorkspace(scratch, _prepare_inplace_fft(fft))
    end
    return _require_propagation_plan_workspace(plan, workspace)
end

function _enqueue_fraunhofer_phase_copy!(::ScalarCPUStyle, out, input, phases, offset, scale)
    @inbounds for j in axes(out, 2), i in axes(out, 1)
        out[i, j] = _fraunhofer_phase_sample(input[i, j], phases, i + j - 2 - offset, scale)
    end
    return out
end

function _enqueue_fraunhofer_phase_copy!(style::AcceleratorStyle, out, input, phases, offset, scale)
    launch_kernel_async!(style, fraunhofer_phase_copy_kernel!, out, input, phases, offset, scale;
        ndrange=size(out))
    return out
end

function _enqueue_fraunhofer_fft!(workspace::FraunhoferPropagationWorkspace, input, phases)
    scratch = workspace.scratch
    _enqueue_fraunhofer_phase_copy!(execution_style(scratch), scratch, input,
        phases, 0, one(real(eltype(input))))
    enqueue_fft_plan!(scratch, workspace.fft_plan)
    return scratch
end

function _enqueue_fraunhofer_output!(out::AbstractMatrix{Complex{T}}, spectrum, plan) where {T<:AbstractFloat}
    n = plan.params.padded_resolution
    return _enqueue_fraunhofer_phase_copy!(execution_style(out), out, spectrum,
        plan.post_fft_phases, n - 1, inv(T(n)))
end

function IntensityMap(field::ElectricField,
    model::FraunhoferPropagation)
    _require_model_match(field, model)
    _require_coherent_field(field.metadata.coherence)
    T = real(eltype(field.values))
    output_metadata = propagation_output_metadata(model)
    values = _with_compute_device(output_metadata.device) do
        fill!(similar(field.values, T, output_metadata.dimensions...), zero(T))
    end
    return _fraunhofer_intensity_map(output_metadata, values)
end

function _fraunhofer_intensity_map(output_metadata, values)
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

function _enqueue_fraunhofer_output!(out::AbstractMatrix{T}, spectrum, plan) where {T<:AbstractFloat}
    # The post-FFT phase from the pupil origin drops out of intensity.
    scale = inv(T(plan.params.padded_resolution))
    return _intensity_async!(execution_style(out), out, spectrum, scale)
end

function _enqueue_propagation!(out, field, plan::FraunhoferPropagationPlan, workspace)
    spectrum = _enqueue_fraunhofer_fft!(workspace, field.values, plan.pre_fft_phases)
    return _enqueue_fraunhofer_output!(out, spectrum, plan)
end

function propagate!(out::AbstractMatrix{T},
    field::ElectricField, plan::FraunhoferPropagationPlan,
    workspace::FraunhoferPropagationWorkspace) where {T<:Union{AbstractFloat,Complex{<:AbstractFloat}}}
    _require_plan_match(field, plan)
    Base.require_one_based_indexing(out, field.values)
    if size(out) != size(field.values)
        T <: Complex && _propagation_size_error(plan.params.padded_resolution)
        throw(DimensionMismatchError("Fraunhofer intensity output must match ElectricField size"))
    end
    require_same_backend(out, field)
    _require_propagation_plan_workspace(plan, workspace)
    _enqueue_propagation!(out, field, plan, workspace)
    synchronize_backend!(execution_style(out))
    return out
end

@inline propagate!(out::AbstractMatrix{T},
    field::ElectricField, model::FraunhoferPropagation) where {
    T<:AbstractFloat,
} = propagate!(out, field, propagation_plan(model), propagation_workspace(model))

function propagate!(out::IntensityMap,
    field::ElectricField, model::FraunhoferPropagation)
    output_metadata = propagation_output_metadata(model)
    require_same_plane_grid(out.metadata, output_metadata;
        label="Fraunhofer intensity destination",
        require_numeric_type=false)
    require_compatible_radiometry(out.metadata, output_metadata;
        label="Fraunhofer intensity destination")
    _require_incoherent_policy(out.metadata.coherence,
        "Fraunhofer intensity destination")
    propagate!(out.values, field, model)
    return out
end

function fraunhofer_intensity_stack!(intensity_stack::AbstractArray{T,3}, field_stack::AbstractArray{Complex{T},3}, fft_stack_plan) where {T<:AbstractFloat}
    execute_fft_plan!(field_stack, fft_stack_plan)
    amplitude_scale = inv(sqrt(T(size(field_stack, 1)) * T(size(field_stack, 2))))
    @. intensity_stack = _scaled_abs2(field_stack, amplitude_scale)
    return intensity_stack
end
