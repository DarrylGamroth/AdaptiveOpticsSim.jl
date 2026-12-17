#
# Pyramid wavefront sensing
#
# The diffractive pyramid model follows the standard optical sequence:
#
# 1. propagate the pupil field to the focal plane
# 2. apply the pyramid phase mask
# 3. propagate back to the re-imaged pupil plane
# 4. publish the four-pupil detector-plane photon-rate map
#
# Modulation is represented explicitly by averaging across a discrete set of
# focal-plane phase tilts. GPU/runtime optimizations keep the same optical model
# but batch modulation points and compatible asterism sources where possible.
#
@kernel function pyramid_pupil_phase_kernel!(phase, opd, opd_to_cycles,
    resolution::Int)
    i, j = @index(Global, NTuple)
    if i <= resolution && j <= resolution
        @inbounds phase[i, j] = cispi(opd_to_cycles * opd[i, j])
    end
end

# A sampled field already carries its amplitude and phase. For an OPD
# pupil, evaluate the phase just once per pixel and reuse it for every tilt.
@inline function _pyramid_modulated_sample(pupil::NamedTuple, i, j, weight, tilt)
    @inbounds return pupil.scale * weight * pupil.amplitude[i, j] * tilt * pupil.phase[i, j]
end

@inline function _pyramid_modulated_sample(field::AbstractMatrix, i, j, weight, tilt)
    @inbounds return weight * field[i, j] * tilt
end

@kernel function pyramid_modulation_batch_kernel!(stack, input, phases, weights,
    phasor, offset::Int, resolution::Int, first_point::Int)
    i, j, k = @index(Global, NTuple)
    column = j + div(size(phasor, 2) - size(stack, 2), 2)
    x, y = i - offset, column - offset
    value = zero(eltype(stack))
    if 1 <= x <= resolution && 1 <= y <= resolution
        point = first_point + k - 1
        tilt = Optics._modulation_phase(phases, x, y, point)
        @inbounds value = _pyramid_modulated_sample(input, x, y, weights[point], tilt) *
            phasor[i, column]
    end
    @inbounds stack[i, j, k] = value
end

@kernel function pyramid_modulation_batch_mask_kernel!(stack, mask,
    pad::Int, batch_size::Int)
    i, j = @index(Global, NTuple)
    if i <= pad && j <= pad
        mask_value = @inbounds mask[i, j]
        @inbounds for batch_index in 1:batch_size
            stack[i, j, batch_index] *= mask_value
        end
    end
end

@inline _pyramid_point_intensity(field::Complex, scale) = Optics._scaled_abs2(field, scale)
@inline _pyramid_point_intensity(intensity::Real, scale) = intensity

@kernel function pyramid_modulation_batch_intensity_kernel!(out, stack,
    amplitude_scale, first_point::Int)
    i, j = @index(Global, NTuple)
    # Sum weighted intensities, never fields. The first batch owns the
    # initial write, so a previous frame cannot contribute to this one.
    batch_intensity = zero(eltype(out))
    @inbounds for k in axes(stack, 3)
        batch_intensity += _pyramid_point_intensity(stack[i, j, k], amplitude_scale)
    end
    @inbounds begin
        previous = first_point == 1 ? zero(eltype(out)) : out[i, j]
        out[i, j] = previous + batch_intensity
    end
end

"""Dispatch family for prepared Pyramid modulation propagation."""
abstract type AbstractPyramidModulationPropagationStrategy end

"""Reference modulation propagation using one pupil tilt per point."""
struct PyramidPupilTiltStrategy <:
       AbstractPyramidModulationPropagationStrategy end

@inline _pyramid_modulation_resolution(modulation::PreparedFocalPlaneModulation) =
    size(modulation.phases, 1)
@inline _pyramid_modulation_resolution(
    modulation::Optics.PreparedSeparableFocalPlaneModulation) =
    size(modulation.axis_1_factors, 1)

@inline function _prepare_pyramid_modulation(::PyramidPupilTiltStrategy,
    policy, resolution, field, ::Type{T}) where {T}
    return _prepare_pyramid_modulation(execution_style(field), policy,
        resolution, field, T)
end

@inline _prepare_pyramid_modulation(::ScalarCPUStyle, policy, resolution,
    field, ::Type{T}) where {T} =
    prepare_focal_plane_modulation(policy, resolution, field, T)

@inline _prepare_pyramid_modulation(::AcceleratorStyle, policy, resolution,
    field, ::Type{T}) where {T} =
    Optics.prepare_separable_focal_plane_modulation(policy, resolution, field, T)

"""Run-immutable numerical contract for pyramid-mask propagation."""
struct PyramidPropagationPlan{M<:PyramidPhaseMask,T<:AbstractFloat,
    S<:AbstractPyramidModulationPropagationStrategy}
    phase_mask::M
    pupil_samples::Int
    binning::Int
    numeric_type::Type{T}
    modulation_propagation_strategy::S
end

"""Marker for scalar or uncentered propagation without modulation batching."""
struct NoPyramidModulationBatchWorkspace end

"""Native two-dimensional transforms need no additional FFT scratch."""
struct NoPyramidModulationFFTWorkspace end

"""Owned transposed modulation planes and their one-dimensional FFT handles."""
struct PyramidTransposeFFTWorkspace{C,Pf,Pb,A,S}
    field_stack::C
    fft_plan::Pf
    bfft_plan::Pb
    forward_input::A
    padding::S
end

"""Accelerator scratch and plans for one bounded modulation-point tile."""
struct PyramidModulationBatchWorkspace{C,P,V,Pf,Pb,F}
    field_stack::C
    pupil_phase::P
    operating_weights::V
    fft_plan::Pf
    bfft_plan::Pb
    batch_size::Int
    fft_workspace::F
end

# Only the illuminated columns need a first-axis FFT. The second axis and
# the inverse still cover the full grid. Keep the 2-D plan for LGS convolution.
_pyramid_column_fft(field, width) = nothing
function _pyramid_column_fft(field::Matrix{<:Union{ComplexF32,ComplexF64}}, width)
    active = div(size(field, 2) - width, 2) .+ (1:width)
    first_axis = plan_repeated_fft_backend!(view(field, :, active), (1,))
    second_axis = plan_repeated_fft_backend!(field, (2,))
    return (; active, first_axis, second_axis)
end

# Keep the logical (fx, fy) axes even when an FFT backend stores (fy, fx).
_pyramid_mask_storage(batch::PyramidModulationBatchWorkspace, field) =
    _pyramid_mask_storage(batch.fft_workspace, field)
_pyramid_mask_storage(_, field) = similar(field)

"""
Backend-bound FFT handles, caches, and replaceable single-writer scratch for
pyramid-mask propagation. No field is a caller-visible optical product.
"""
mutable struct PyramidPropagationWorkspace{T<:AbstractFloat,
    C<:AbstractMatrix{Complex{T}},
    R<:AbstractMatrix{T},
    RS<:AbstractArray{T,3},
    Pf,
    Pi,
    K<:AbstractVector{T},
    Kf<:AbstractMatrix{Complex{T}},
    MB,
    FC,
    V<:AbstractVector{Complex{T}},
    M<:AbstractMatrix{Complex{T}}}
    field::C
    focal_field::C
    pupil_field::C
    pyramid_mask::M
    phasor::V
    intensity::R
    temp::R
    scratch::R
    asterism_stack::RS
    fft_plan::Pf
    ifft_plan::Pi
    column_fft::FC
    elongation_kernel::K
    lgs_kernel_fft::Kf
    lgs_kernel_tag::UInt
    effective_resolution::Int
    asterism_capacity::Int
    revision::UInt
    modulation_batch::MB
end

"""Exact plan/workspace owner for one pyramid propagation execution."""
struct PreparedPyramidPropagation{
    P<:PyramidPropagationPlan,W<:PyramidPropagationWorkspace}
    plan::P
    workspace::W
end

# Larger batches amortize FFT submission and intermediate kernels, while this
# field-stack budget prevents the prepared stack from scaling without bound
# on larger propagation grids. The largest divisor within both limits is fixed
# during preparation; the repeated path performs no device query or tuning.
# A transposed FFT workspace owns another stack outside this main-stack bound.
const _PYRAMID_ACCELERATOR_MODULATION_BATCH_LIMIT = 32
const _PYRAMID_ACCELERATOR_MODULATION_BATCH_BUDGET_BYTES = 256 * 1024 * 1024

function _pyramid_modulation_batch_size(
    point_count::Int,
    plane_bytes::Int,
    batch_limit::Int=_PYRAMID_ACCELERATOR_MODULATION_BATCH_LIMIT,
    budget_bytes::Int=_PYRAMID_ACCELERATOR_MODULATION_BATCH_BUDGET_BYTES,
)
    point_count >= 1 || throw(InvalidConfiguration(
        "Pyramid modulation requires at least one point",
    ))
    plane_bytes >= 1 || throw(InvalidConfiguration(
        "Pyramid modulation field planes must occupy at least one byte",
    ))
    batch_limit >= 1 || throw(InvalidConfiguration(
        "Pyramid modulation batch limit must be positive",
    ))
    budget_bytes >= 1 || throw(InvalidConfiguration(
        "Pyramid modulation batch scratch budget must be positive",
    ))
    memory_limit = max(1, div(budget_bytes, plane_bytes))
    candidate_limit = min(
        point_count,
        batch_limit,
        memory_limit,
    )
    for candidate in candidate_limit:-1:1
        point_count % candidate == 0 && return candidate
    end
    return 1
end

@inline _pyramid_modulation_batch_limit(::AbstractExecutionStyle, field,
    point_count::Int, plane_bytes::Int, resolution::Int) =
    _PYRAMID_ACCELERATOR_MODULATION_BATCH_LIMIT

@inline _pyramid_modulation_batch_budget_bytes(::AbstractExecutionStyle, field,
    point_count::Int, plane_bytes::Int) =
    _PYRAMID_ACCELERATOR_MODULATION_BATCH_BUDGET_BYTES

@inline function _pyramid_modulation_batch_size(field::AbstractMatrix, point_count::Int,
        resolution::Int=size(field, 1))
    plane_bytes = Base.checked_mul(sizeof(eltype(field)), length(field))
    style = execution_style(field)
    limit = _pyramid_modulation_batch_limit(style, field, point_count, plane_bytes, resolution)
    budget_bytes = _pyramid_modulation_batch_budget_bytes(style, field,
        point_count, plane_bytes)
    return _pyramid_modulation_batch_size(point_count, plane_bytes, limit, budget_bytes)
end

@inline function _prepare_pyramid_modulation_batch(
    ::ScalarCPUStyle, field, phase_mask, modulation,
    ::PyramidPupilTiltStrategy)
    return NoPyramidModulationBatchWorkspace()
end

@inline function _prepare_pyramid_native_fft(field_stack)
    return (plan_repeated_fft_backend!(field_stack, (1, 2)),
        plan_repeated_bfft_backend!(field_stack, (1, 2)),
        NoPyramidModulationFFTWorkspace())
end

function _prepare_pyramid_transpose_fft(field_stack, columns=nothing)
    n, pad, batch = size(field_stack)
    isnothing(columns) || 0 < columns <= pad ||
        throw(DimensionMismatch("invalid Pyramid pupil width"))
    # Pack the active columns into the start of the inverse transform's buffer.
    # The forward transpose consumes them before the inverse writes that buffer.
    # Keep the packed layout even when resizing temporarily removes all padding.
    padding = isnothing(columns) ? nothing : div(pad - columns, 2)
    forward_input = isnothing(columns) ? field_stack :
        reshape(view(field_stack, 1:(n * columns * batch)), n, columns, batch)
    pair = _plan_transposed_fft(field_stack; forward_input)
    workspace = PyramidTransposeFFTWorkspace(pair.spectrum, last(pair.forward),
        first(pair.backward), forward_input, padding)
    return first(pair.forward), last(pair.backward), workspace
end

@inline _prepare_pyramid_modulation_fft(::AbstractExecutionStyle, field_stack,
    point_count::Int, resolution::Int) = _prepare_pyramid_native_fft(field_stack)

# A resized propagation owner preserves its concrete FFT workspace family,
# just as it preserves its prepared modulation batch size. Fresh preparation
# selects the qualified backend policy again.
@inline _resize_pyramid_modulation_fft(::NoPyramidModulationFFTWorkspace,
    field_stack) = _prepare_pyramid_native_fft(field_stack)
@inline function _resize_pyramid_modulation_fft(workspace::PyramidTransposeFFTWorkspace,
        field_stack)
    columns = isnothing(workspace.padding) ? nothing : size(workspace.forward_input, 2)
    return _prepare_pyramid_transpose_fft(field_stack, columns)
end

function _prepare_pyramid_modulation_batch(
    style::AcceleratorStyle, field, phase_mask, modulation,
    ::PyramidPupilTiltStrategy)
    phase_mask.psf_centering ||
        return NoPyramidModulationBatchWorkspace()
    point_count = modulation_point_count(modulation)
    pad = size(field, 1)
    resolution = _pyramid_modulation_resolution(modulation)
    batch_size = _pyramid_modulation_batch_size(field, point_count, resolution)
    field_stack = similar(field, eltype(field), pad, pad, batch_size)
    pupil_phase = similar(field, eltype(field), resolution, resolution)
    operating_weights = similar(field, real(eltype(field)), point_count)
    copyto!(operating_weights, collect(modulation.amplitude_weights))
    fft_plan, bfft_plan, fft_workspace = _prepare_pyramid_modulation_fft(
        style, field_stack, point_count, resolution)
    return PyramidModulationBatchWorkspace(
        field_stack,
        pupil_phase,
        operating_weights,
        fft_plan,
        bfft_plan,
        batch_size,
        fft_workspace,
    )
end


@inline function _resize_pyramid_modulation_batch(
    batch::NoPyramidModulationBatchWorkspace, field)
    return batch
end

function _resize_pyramid_modulation_batch(
    batch::PyramidModulationBatchWorkspace, field)
    pad = size(field, 1)
    field_stack = similar(
        batch.field_stack,
        eltype(batch.field_stack),
        pad,
        pad,
        batch.batch_size,
    )
    fft_plan, bfft_plan, fft_workspace = _resize_pyramid_modulation_fft(
        batch.fft_workspace, field_stack)
    return PyramidModulationBatchWorkspace(
        field_stack,
        batch.pupil_phase,
        batch.operating_weights,
        fft_plan,
        bfft_plan,
        batch.batch_size,
        fft_workspace,
    )
end


@inline pyramid_propagation_plan(
    propagation::PreparedPyramidPropagation) = propagation.plan
@inline pyramid_propagation_workspace(
    propagation::PreparedPyramidPropagation) = propagation.workspace

"""A physically distinct pyramid front end with prepared modulation."""
struct PyramidOpticalFrontEnd{O<:PyramidPhaseMask,M,P,S}
    phase_mask::O
    modulation::M
    propagation::P
    pupil_samples::Int
    binning::Int
    source::S
end

"""Run-immutable family acquisition contract."""
struct PyramidAcquisitionPlan
    binning::Int
end

"""Derived native sampling metadata for convenience-frame acquisition."""
mutable struct PyramidAcquisitionWorkspace
    nominal_detector_resolution::Int
end

"""Caller-visible convenience-frame product."""
mutable struct PyramidAcquisitionProducts{T<:AbstractFloat,
    R<:AbstractMatrix{T}}
    frame::R
end

struct PyramidDetectorAcquisition{P,W,PR}
    plan::P
    workspace::W
    products::PR
end

struct PyramidWFS{F,A,B<:AbstractArrayBackend} <: AbstractWFS
    front_end::F
    acquisition::A
end

@inline backend(::PyramidWFS{<:Any,<:Any,B}) where {B} = B()

@inline pyramid_acquisition_plan(wfs::PyramidWFS) =
    wfs.acquisition.plan
@inline pyramid_acquisition_workspace(wfs::PyramidWFS) =
    wfs.acquisition.workspace
@inline pyramid_acquisition_products(wfs::PyramidWFS) =
    wfs.acquisition.products
@inline pyramid_propagation(wfs::PyramidWFS) =
    wfs.front_end.propagation
@inline pyramid_propagation_plan(wfs::PyramidWFS) =
    pyramid_propagation_plan(pyramid_propagation(wfs))
@inline pyramid_propagation_workspace(wfs::PyramidWFS) =
    pyramid_propagation_workspace(pyramid_propagation(wfs))
@inline pyramid_propagation_workspace(
    front_end::PyramidOpticalFrontEnd) =
    pyramid_propagation_workspace(front_end.propagation)
@inline four_pupil_propagation_workspace(
    front_end::PyramidOpticalFrontEnd) =
    pyramid_propagation_workspace(front_end)
@inline pyramid_phase_mask(wfs::PyramidWFS) =
    wfs.front_end.phase_mask
"""
    pyramid_focal_mask(wfs::PyramidWFS)

Borrow the prepared sampled complex focal-plane transmission used by this
Pyramid sensor. The returned array is plant-owned storage; copy or prepare a
calibration plan from it before changing the sensor's sampling geometry.
"""
@inline pyramid_focal_mask(wfs::PyramidWFS) =
    pyramid_propagation_workspace(wfs).pyramid_mask
@inline pyramid_operating_modulation(wfs::PyramidWFS) =
    wfs.front_end.modulation

@inline function pyramid_sampled_geometry(pupil_samples::Int,
    n_pix_separation::Union{Int,Nothing}, n_pix_edge::Union{Int,Nothing},
    sampling::Int)
    sampling >= 1 || throw(InvalidConfiguration(
        "pyramid geometry sampling must be >= 1"))
    pupil_samples % sampling == 0 || throw(InvalidConfiguration(
        "pyramid sampling must preserve an integer pupil image"))
    n_pixels = div(pupil_samples, sampling)
    if n_pix_separation === nothing
        n_pix_edge === nothing || throw(InvalidConfiguration(
            "pyramid pupil-image edge padding requires an explicit separation"))
        return n_pixels, 0, 0
    end

    n_pix_separation >= 0 || throw(InvalidConfiguration(
        "pyramid pupil-image separation must be nonnegative"))
    edge = n_pix_edge === nothing ? div(n_pix_separation, 2) : n_pix_edge
    edge >= 0 || throw(InvalidConfiguration(
        "pyramid pupil-image edge padding must be nonnegative"))
    n_pix_separation % (2 * sampling) == 0 || throw(InvalidConfiguration(
        "pyramid pupil-image separation must remain an even integer after sampling"))
    edge % sampling == 0 || throw(InvalidConfiguration(
        "pyramid pupil-image edge padding must remain an integer after sampling"))
    return n_pixels, div(n_pix_separation, 2 * sampling), div(edge, sampling)
end

@inline function pyramid_native_frame_size(pupil_samples::Int,
    n_pix_separation::Int, n_pix_edge::Union{Int,Nothing})
    edge = n_pix_edge === nothing ? div(n_pix_separation, 2) : n_pix_edge
    return 2 * pupil_samples + n_pix_separation + 2 * edge
end

@inline function _pyramid_shift_pixels(::Type{T}, value) where {T<:AbstractFloat}
    value isa Real && isfinite(value) || throw(InvalidConfiguration(
        "pyramid pupil shifts must be finite real values"))
    typed_value = try
        T(value)
    catch error
        error isa InexactError || error isa OverflowError || rethrow()
        throw(InvalidConfiguration(
            "pyramid pupil shifts must be representable in $(T)"))
    end
    isfinite(typed_value) || throw(InvalidConfiguration(
        "pyramid pupil shifts must be finite in $(T)"))
    return typed_value
end

@inline _pyramid_face_shifts_pixels(::Type{T}, value::Real) where {T<:AbstractFloat} =
    ntuple(_ -> _pyramid_shift_pixels(T, value), 4)

function _pyramid_face_shifts_pixels(::Type{T}, values) where {T<:AbstractFloat}
    (values isa Tuple || values isa AbstractVector) || throw(
        InvalidConfiguration(
            "pyramid per-face pupil shifts must be a scalar or four-element tuple/vector"))
    length(values) == 4 || throw(InvalidConfiguration(
        "pyramid per-face pupil shifts must have four elements"))
    return ntuple(index -> _pyramid_shift_pixels(T, values[index]), 4)
end

"""
    PyramidWFS(tel; ...)

Construct a pyramid wavefront sensor.

The diffractive model forms four re-imaged pupil intensities through a
focal-plane pyramid mask. It publishes the physical four-pupil photon-rate
map; detector acquisition and RTC signal estimation are separate owners.
`phase_mask_rotation_rad` sets the rotation angle applied to the physical
mask-coordinate transform, while
`modulation_phase_offset_rad` selects the circular modulation quadrature
origin. Both values are in radians. `modulation_propagation_strategy` uses
the physical pupil-tilt formulation for prepared modulation. `pupil_shift_x_pixels` and
`pupil_shift_y_pixels` specify immutable real-valued per-face q1–q4 shifts; a
scalar value applies to all four faces. Shifts use native, unbinned detector
pixels (the `pupil_samples` scale), and final binning divides the displacement
by `binning`.
"""
function PyramidWFS(tel::Telescope; pupil_samples::Int, modulation::Real=2.0,
    modulation_points::Union{Int,Nothing}=nothing, extra_modulation_factor::Int=0,
    rooftop::Real=0.0,
    phase_mask_rotation_rad::Real=0.0,
    modulation_phase_offset_rad::Real=0.0,
    pupil_shift_x_pixels=0,
    pupil_shift_y_pixels=0,
    user_modulation_path=nothing, mask_scale::Real=1.0, diffraction_padding::Int=2,
    psf_centering::Bool=true, n_pix_separation=nothing, n_pix_edge=nothing, binning::Int=1,
    modulation_propagation_strategy::AbstractPyramidModulationPropagationStrategy=
        PyramidPupilTiltStrategy(),
    T::Type{<:AbstractFloat}=Float64, backend::AbstractArrayBackend=backend(tel))

    selector = require_same_backend(tel, _resolve_backend_selector(backend))
    backend = _resolve_array_backend(selector)
    pupil_samples >= 1 || throw(InvalidConfiguration(
        "pupil_samples must be >= 1"))
    if tel.params.resolution % pupil_samples != 0
        throw(InvalidConfiguration("telescope resolution must be divisible by pupil_samples"))
    end
    if binning < 1
        throw(InvalidConfiguration("binning must be >= 1"))
    end
    if pupil_samples % binning != 0
        throw(InvalidConfiguration(
            "pyramid binning must evenly divide pupil_samples"))
    end
    typed_mask_scale = T(mask_scale)
    isfinite(typed_mask_scale) && typed_mask_scale > zero(T) ||
        throw(InvalidConfiguration(
            "pyramid mask_scale must be finite and > 0"))
    typed_phase_mask_rotation_rad = T(phase_mask_rotation_rad)
    isfinite(typed_phase_mask_rotation_rad) || throw(InvalidConfiguration(
        "pyramid phase_mask_rotation_rad must be finite"))
    typed_modulation_phase_offset_rad = T(modulation_phase_offset_rad)
    isfinite(typed_modulation_phase_offset_rad) || throw(
        InvalidConfiguration(
            "pyramid modulation_phase_offset_rad must be finite"))
    pyramid_sampled_geometry(pupil_samples, n_pix_separation, n_pix_edge,
        binning)
    shift_x = _pyramid_face_shifts_pixels(T, pupil_shift_x_pixels)
    shift_y = _pyramid_face_shifts_pixels(T, pupil_shift_y_pixels)
    phase_mask = PyramidPhaseMask{T}(
        T(rooftop),
        typed_phase_mask_rotation_rad,
        typed_mask_scale,
        diffraction_padding, psf_centering, n_pix_separation, n_pix_edge,
        shift_x, shift_y)
    operating_policy = legacy_modulation_policy(T(modulation),
        modulation_points, extra_modulation_factor,
        typed_modulation_phase_offset_rad,
        user_modulation_path)
    front_end, acquisition = _prepare_pyramid_diffractive_storage(
        backend, T, tel, phase_mask, operating_policy, pupil_samples,
        binning, modulation_propagation_strategy)
    wfs = PyramidWFS{typeof(front_end),typeof(acquisition),typeof(selector)}(
        front_end, acquisition)
    prepare_pyramid_front_end!(wfs, tel)
    return wfs
end

function _prepare_pyramid_diffractive_storage(backend, ::Type{T}, tel,
    phase_mask, operating_policy, pupil_samples,
    binning, modulation_propagation_strategy) where {
    T<:AbstractFloat,
}
    pad = tel.params.resolution * phase_mask.diffraction_padding
    if phase_mask.n_pix_separation !== nothing
        edge = phase_mask.n_pix_edge === nothing ?
            div(phase_mask.n_pix_separation, 2) : phase_mask.n_pix_edge
        pad = Int(round((2 * pupil_samples + phase_mask.n_pix_separation +
            2 * edge) * tel.params.resolution / pupil_samples))
    end
    field = backend{Complex{T}}(undef, pad, pad)
    focal_field = similar(field)
    pupil_field = similar(field)
    phasor = Optics._fraunhofer_centering_phases(field, pad)
    intensity = backend{T}(undef, pad, pad)
    temp = similar(intensity)
    scratch = similar(intensity)
    asterism_stack = backend{T}(undef, pad, pad, 1)
    style = execution_style(field)
    fft_plan = plan_repeated_fft_backend!(focal_field)
    ifft_plan = plan_repeated_ifft_backend!(pupil_field)
    column_fft = phase_mask.psf_centering && tel.params.resolution < pad ?
        _pyramid_column_fft(focal_field, tel.params.resolution) : nothing
    modulation = _prepare_pyramid_modulation(modulation_propagation_strategy,
        operating_policy, tel.params.resolution, field, T)
    modulation_batch = _prepare_pyramid_modulation_batch(
        style, field, phase_mask, modulation,
        modulation_propagation_strategy)
    mask = _pyramid_mask_storage(modulation_batch, field)
    elongation_kernel = backend{T}(undef, 1)
    lgs_kernel_fft = backend{Complex{T}}(undef, 0, 0)
    propagation_plan = PyramidPropagationPlan(
        phase_mask, pupil_samples, binning, T,
        modulation_propagation_strategy)
    propagation_workspace = PyramidPropagationWorkspace(
        field, focal_field, pupil_field, mask, phasor, intensity, temp,
        scratch, asterism_stack, fft_plan, ifft_plan, column_fft, elongation_kernel,
        lgs_kernel_fft, UInt(0), pad, 1, UInt(0), modulation_batch)
    propagation = PreparedPyramidPropagation(
        propagation_plan, propagation_workspace)
    front_end = PyramidOpticalFrontEnd(phase_mask, modulation, propagation,
        pupil_samples, binning, nothing)
    subaperture_pixels = div(tel.params.resolution, pupil_samples)
    nominal = div(pad, subaperture_pixels)
    camera_frame = backend{T}(undef, nominal, nominal)
    acquisition = PyramidDetectorAcquisition(PyramidAcquisitionPlan(binning),
        PyramidAcquisitionWorkspace(nominal),
        PyramidAcquisitionProducts(camera_frame))
    return front_end, acquisition
end

function prepare_pyramid_front_end!(wfs::PyramidWFS, tel::Telescope)
    pupil = PupilFunction(tel)
    build_pyramid_mask!(wfs, pupil)
    return nothing
end

function PyramidOpticalFrontEnd(sensor::PyramidWFS,
    source=nothing)
    front_end = sensor.front_end
    return PyramidOpticalFrontEnd(front_end.phase_mask, front_end.modulation,
        front_end.propagation,
        front_end.pupil_samples, front_end.binning, source)
end

@inline function pyramid_front_end_with_source(
    front_end::PyramidOpticalFrontEnd, source)
    return PyramidOpticalFrontEnd(front_end.phase_mask,
        front_end.modulation, front_end.propagation,
        front_end.pupil_samples, front_end.binning,
        source)
end

function ensure_pyramid_buffers!(wfs::PyramidWFS, pad::Int, pupil::PupilFunction)
    propagation = pyramid_propagation_workspace(wfs)
    acquisition = pyramid_acquisition_products(wfs)
    if size(propagation.field) != (pad, pad)
        propagation.revision += UInt(1)
        propagation.field = similar(propagation.field, pad, pad)
        propagation.focal_field = similar(propagation.focal_field, pad, pad)
        propagation.pupil_field = similar(propagation.pupil_field, pad, pad)
        propagation.pyramid_mask = _pyramid_mask_storage(
            propagation.modulation_batch, propagation.field)
        propagation.phasor = Optics._fraunhofer_centering_phases(propagation.field, pad)
        propagation.intensity = similar(propagation.intensity, pad, pad)
        propagation.temp = similar(propagation.temp, pad, pad)
        propagation.scratch = similar(propagation.scratch, pad, pad)
        propagation.asterism_stack = similar(propagation.asterism_stack,
            pad, pad, propagation.asterism_capacity)
        propagation.fft_plan = plan_repeated_fft_backend!(
            propagation.focal_field)
        propagation.ifft_plan = plan_repeated_ifft_backend!(
            propagation.pupil_field)
        if !isnothing(propagation.column_fft)
            propagation.column_fft = _pyramid_column_fft(
                propagation.focal_field, _pupil_resolution(pupil))
        end
        propagation.modulation_batch = _resize_pyramid_modulation_batch(
            propagation.modulation_batch, propagation.field)
        propagation.lgs_kernel_fft = similar(propagation.focal_field,
            eltype(propagation.focal_field), 0, 0)
        propagation.lgs_kernel_tag = UInt(0)
        propagation.effective_resolution = pad
        build_pyramid_mask!(wfs, pupil)
    end
    return wfs
end

function ensure_pyramid_asterism_stack!(wfs::PyramidWFS, n_src::Int)
    n_src >= 1 || throw(InvalidConfiguration("asterism source count must be >= 1"))
    propagation = pyramid_propagation_workspace(wfs)
    pad = size(propagation.intensity, 1)
    if size(propagation.asterism_stack, 1) != pad ||
            size(propagation.asterism_stack, 2) != pad ||
            size(propagation.asterism_stack, 3) < n_src
        capacity = max(n_src, propagation.asterism_capacity)
        propagation.asterism_stack = similar(propagation.asterism_stack,
            pad, pad, capacity)
        propagation.asterism_capacity = capacity
    end
    return propagation.asterism_stack
end

@inline grouped_staging_buffer(wfs::PyramidWFS, out::AbstractMatrix) = pyramid_propagation_workspace(wfs).intensity

function accumulate_pyramid_asterism_intensity!(::ScalarCPUStyle, wfs::PyramidWFS, pupil::PupilFunction, ast::Asterism)
    count = length(ast.sources)
    stack = grouped_stack_view(ensure_pyramid_asterism_stack!(wfs, count), count)
    intensity = pyramid_propagation_workspace(wfs).intensity
    return accumulate_grouped_sources!(ScalarCPUStyle(), wfs, intensity,
        stack, ast.sources, pyramid_intensity!, wfs, pupil)
end

function accumulate_pyramid_asterism_intensity!(style::AcceleratorStyle, wfs::PyramidWFS, pupil::PupilFunction, ast::Asterism)
    count = length(ast.sources)
    stack = grouped_stack_view(ensure_pyramid_asterism_stack!(wfs, count), count)
    intensity = pyramid_propagation_workspace(wfs).intensity
    return accumulate_grouped_sources!(style, wfs, intensity, stack,
        ast.sources, pyramid_intensity!, wfs, pupil)
end

@inline pyramid_spectral_component_qe(::Nothing, sample,
    ::Type{T}) where {T<:AbstractFloat} = one(T)

@inline pyramid_spectral_component_qe(model::AbstractQuantumEfficiencyModel,
    sample, ::Type{T}) where {T<:AbstractFloat} =
    T(qe_at(model, sample.wavelength))

function accumulate_pyramid_spectral_intensity!(style::AbstractExecutionStyle,
    wfs::PyramidWFS, pupil::PupilFunction, src::SpectralSource,
    qe_model::Union{Nothing,AbstractQuantumEfficiencyModel},
    modulation=pyramid_operating_modulation(wfs))
    count = length(src.bundle.samples)
    stack = grouped_stack_view(ensure_pyramid_asterism_stack!(wfs, count), count)
    total_irradiance = photon_irradiance(src)
    T = eltype(pyramid_propagation_workspace(wfs).intensity)
    @inbounds for (sample_idx, sample) in pairs(src.bundle.samples)
        channel_qe = pyramid_spectral_component_qe(qe_model, sample, T)
        variant = source_with_wavelength_and_radiometric_value(src, sample.wavelength,
            T(total_irradiance * sample.weight * channel_qe))
        pyramid_intensity_core!(@view(stack[:, :, sample_idx]), wfs, pupil,
            variant, modulation)
    end
    return reduce_grouped_stack!(style, pyramid_propagation_workspace(wfs).intensity, stack, count)
end

accumulate_pyramid_spectral_intensity!(style::AbstractExecutionStyle,
    wfs::PyramidWFS, pupil::PupilFunction, src::SpectralSource) =
    accumulate_pyramid_spectral_intensity!(style, wfs, pupil, src, nothing)

function accumulate_pyramid_extended_intensity!(::ScalarCPUStyle, out::AbstractMatrix, wfs::PyramidWFS,
    pupil::PupilFunction, src::ExtendedSource)
    ast = extended_source_asterism(src)
    if length(ast.sources) == 1
        return pyramid_intensity!(out, wfs, pupil, ast.sources[1])
    end
    count = length(ast.sources)
    stack = grouped_stack_view(ensure_pyramid_asterism_stack!(wfs, count), count)
    return accumulate_grouped_sources!(ScalarCPUStyle(), wfs, out, stack, ast.sources, pyramid_intensity!, wfs, pupil)
end

function accumulate_pyramid_extended_intensity!(style::AcceleratorStyle, out::AbstractMatrix, wfs::PyramidWFS,
    pupil::PupilFunction, src::ExtendedSource)
    ast = extended_source_asterism(src)
    if length(ast.sources) == 1
        return pyramid_intensity!(out, wfs, pupil, ast.sources[1])
    end
    count = length(ast.sources)
    stack = grouped_stack_view(ensure_pyramid_asterism_stack!(wfs, count), count)
    return accumulate_grouped_sources!(style, wfs, out, stack, ast.sources, pyramid_intensity!, wfs, pupil)
end

function prepare_pyramid_sampling!(wfs::PyramidWFS, pupil::PupilFunction)
    pupil_samples = wfs.front_end.pupil_samples
    pad = _pupil_resolution(pupil) * wfs.front_end.phase_mask.diffraction_padding
    if wfs.front_end.phase_mask.n_pix_separation !== nothing
        pixels_per_pupil_sample = div(_pupil_resolution(pupil), pupil_samples)
        pad = pyramid_native_frame_size(pupil_samples,
            wfs.front_end.phase_mask.n_pix_separation,
            wfs.front_end.phase_mask.n_pix_edge) * pixels_per_pupil_sample
    end
    pad >= _pupil_resolution(pupil) || throw(InvalidConfiguration(
        "pyramid padding must be >= telescope resolution"))
    pad % pyramid_acquisition_plan(wfs).binning == 0 || throw(
        InvalidConfiguration("pyramid binning must evenly divide padded resolution"))
    _pupil_resolution(pupil) % pyramid_acquisition_plan(wfs).binning == 0 ||
        throw(InvalidConfiguration(
            "pyramid binning must evenly divide telescope resolution"))
    ensure_pyramid_buffers!(wfs, pad, pupil)
    return wfs
end

function sample_pyramid_intensity!(wfs::PyramidWFS, pupil::PupilFunction, intensity::AbstractMatrix{T}) where {T<:AbstractFloat}
    acquisition_workspace = pyramid_acquisition_workspace(wfs)
    acquisition_products = pyramid_acquisition_products(wfs)
    binning = pyramid_acquisition_plan(wfs).binning
    sub = div(_pupil_resolution(pupil), wfs.front_end.pupil_samples)
    if size(intensity, 1) % sub != 0
        throw(InvalidConfiguration("pyramid intensity size must be divisible by telescope pixels per subaperture"))
    end
    n_camera = div(size(intensity, 1), sub)
    acquisition_workspace.nominal_detector_resolution = n_camera
    frame = acquisition_products.frame
    if binning != 1
        if n_camera % binning != 0
            throw(InvalidConfiguration("pyramid binning must evenly divide detector resolution"))
        end
        n_binned = div(n_camera, binning)
        if size(frame) != (n_binned, n_binned)
            acquisition_products.frame = similar(frame, n_binned, n_binned)
            frame = acquisition_products.frame
        end
        bin2d!(frame, intensity, sub * binning)
    else
        if size(frame) != (n_camera, n_camera)
            acquisition_products.frame = similar(frame, n_camera, n_camera)
            frame = acquisition_products.frame
        end
        bin2d!(frame, intensity, sub)
    end
    return frame
end
