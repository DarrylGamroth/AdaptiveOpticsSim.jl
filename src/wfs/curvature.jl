#
# Curvature wavefront sensing
#
# This sensor is modeled as a twin-defocus propagated pupil measurement:
#
# 1. embed the complex pupil field on a padded FFT grid
# 2. apply equal-and-opposite defocus masks to form two branches
# 3. propagate both branches with a batched centered FFT
# 4. crop back to the pupil support and bin to the exported readout
# 5. apply branch response terms and export the paired photon-rate products
#    to detector acquisition or an external RTC estimator
#

@kernel function curvature_phasor_kernel!(phasor, scale, n::Int)
    i, j = @index(Global, NTuple)
    if i <= n && j <= n
        @inbounds phasor[i, j] = cis(scale * (i + j - 2))
    end
end

@kernel function curvature_branch_field_stack_kernel!(field_stack, amplitude, opd, defocus_stack, phasor,
    amp_scale, opd_to_cycles, ox::Int, oy::Int, n::Int, pad::Int)
    x, y, branch = @index(Global, NTuple)
    if x <= pad && y <= pad && branch <= size(field_stack, 3)
        xi = x - ox
        yi = y - oy
        val = zero(eltype(field_stack))
        if 1 <= xi <= n && 1 <= yi <= n
            @inbounds val = Optics._pupil_field_sample(amplitude[xi, yi], opd[xi, yi],
                amp_scale, opd_to_cycles)
        end
        @inbounds field_stack[x, y, branch] = val * defocus_stack[x, y, branch] * phasor[x, y]
    end
end

@kernel function curvature_branch_field_from_input_kernel!(field_stack, input_field, defocus_stack, phasor, pad::Int, n_branches::Int)
    x, y, branch = @index(Global, NTuple)
    if x <= pad && y <= pad && branch <= n_branches
        @inbounds field_stack[x, y, branch] = input_field[x, y] * defocus_stack[x, y, branch] * phasor[x, y]
    end
end

@kernel function curvature_abs2_stack_kernel!(intensity_stack, field_stack, pad::Int, n_branches::Int)
    x, y, branch = @index(Global, NTuple)
    if x <= pad && y <= pad && branch <= n_branches
        @inbounds intensity_stack[x, y, branch] = abs2(field_stack[x, y, branch])
    end
end

@kernel function curvature_sample_branch_kernel!(out, intensity_stack, ox::Int, oy::Int, binning::Int,
    branch::Int, throughput, background, n_out::Int, m_out::Int)
    i, j = @index(Global, NTuple)
    if i <= n_out && j <= m_out
        acc = zero(eltype(out))
        base_i = ox + (i - 1) * binning
        base_j = oy + (j - 1) * binning
        @inbounds for ii in 1:binning, jj in 1:binning
            acc += intensity_stack[base_i + ii, base_j + jj, branch]
        end
        @inbounds out[i, j] = throughput * acc + background
    end
end

@kernel function curvature_frame_pack_kernel!(camera_frame, frame_plus, frame_minus, side::Int)
    i, j = @index(Global, NTuple)
    if i <= side && j <= side
        @inbounds begin
            camera_frame[i, j] = frame_plus[i, j]
            camera_frame[i + side, j] = frame_minus[i, j]
        end
    end
end

@kernel function curvature_channel_pack_kernel!(camera_frame, frame_plus, frame_minus, n_sub::Int)
    i, j = @index(Global, NTuple)
    if i <= n_sub && j <= n_sub
        idx = (i - 1) * n_sub + j
        @inbounds begin
            camera_frame[1, idx] = frame_plus[i, j]
            camera_frame[2, idx] = frame_minus[i, j]
        end
    end
end

"""
    CurvatureWFS

Curvature wavefront sensor using propagated intra-/extra-focal detector planes.

The sensor generates two defocused propagated photon-rate maps and exports them
as a configurable detector-facing readout. Signal estimation belongs to the RTC.
"""
abstract type AbstractCurvatureReadoutModel end
"""Read the two defocused Curvature images as a single packed frame."""
struct CurvatureFrameReadout <: AbstractCurvatureReadoutModel end

"""
    CurvatureChannelReadout()

Map the positive- and negative-defocus Curvature WFS branches to two values per
pupil sample for a compatible channel or counting detector.
"""
struct CurvatureChannelReadout <: AbstractCurvatureReadoutModel end

"""
    CurvatureBranchResponse(; plus_throughput=1, minus_throughput=1, plus_background=0, minus_background=0, T=Float64)

Per-branch optical relay rate adjustment for `CurvatureWFS`.

The throughputs scale the intra-/extra-focal branch photon-rate planes. The
backgrounds are added after optical sampling and represent fixed relay
stray-light or rate-offset approximations. Detector presampling response,
physical-pixel integration, quantum efficiency, exposure, stochastic response,
and readout belong to the downstream detector-acquisition stage instead.
"""
struct CurvatureBranchResponse{T<:AbstractFloat}
    plus_throughput::T
    minus_throughput::T
    plus_background::T
    minus_background::T
end

function CurvatureBranchResponse(; plus_throughput::Real=1.0, minus_throughput::Real=1.0,
    plus_background::Real=0.0, minus_background::Real=0.0, T::Type{<:AbstractFloat}=Float64)
    plus_throughput >= 0 || throw(InvalidConfiguration("plus_throughput must be >= 0"))
    minus_throughput >= 0 || throw(InvalidConfiguration("minus_throughput must be >= 0"))
    plus_background >= 0 || throw(InvalidConfiguration("plus_background must be >= 0"))
    minus_background >= 0 || throw(InvalidConfiguration("minus_background must be >= 0"))
    return CurvatureBranchResponse{T}(T(plus_throughput), T(minus_throughput), T(plus_background), T(minus_background))
end

"""Run-immutable contract for two-branch defocus propagation and sampling."""
struct CurvaturePropagationPlan{
    D<:CurvatureDefocusPair,T<:AbstractFloat,R<:CurvatureBranchResponse{T}}
    defocus_pair::D
    pupil_resolution::Int
    pupil_samples::Int
    readout_crop_resolution::Int
    readout_pixels_per_sample::Int
    branch_response::R
end

# Direct sensor calls reuse the last pair. Each prepared optics plan retains
# its own reference, so preparing another colour never overwrites its masks.
struct _CurvatureDefocusMasks{A}
    rms_waves::Float64
    pupil_resolution::Int
    values::A
end

"""
Replaceable single-writer diffraction and sampling workspace for one Curvature
propagation plan.
"""
mutable struct CurvaturePropagationWorkspace{
    T<:AbstractFloat,
    C<:AbstractMatrix{Complex{T}},
    CS<:AbstractArray{Complex{T},3},
    R<:AbstractMatrix{T},
    RS<:AbstractArray{T,3},
    Pfs,
}
    phasor::C
    field_stack::CS
    cached_defocus::Union{Nothing,_CurvatureDefocusMasks{CS}}
    intensity_stack::RS
    cropped_plus::R
    cropped_minus::R
    frame_plus::R
    frame_minus::R
    fft_stack_plan::Pfs
end

"""Exact plan/workspace owner for one Curvature propagation execution."""
struct PreparedCurvaturePropagation{
    P<:CurvaturePropagationPlan,W<:CurvaturePropagationWorkspace}
    plan::P
    workspace::W
end

@inline curvature_propagation_plan(
    propagation::PreparedCurvaturePropagation) = propagation.plan
@inline curvature_propagation_workspace(
    propagation::PreparedCurvaturePropagation) = propagation.workspace

"""Prepared intra-/extra-focal Curvature optical front end."""
struct CurvatureOpticalFrontEnd{D,P,S}
    defocus_pair::D
    propagation::P
    source::S
end

"""Run-immutable detector-facing Curvature readout mapping."""
struct CurvatureAcquisitionPlan{R<:AbstractCurvatureReadoutModel}
    readout_model::R
end

"""Caller-visible packed detector-facing Curvature rate product."""
mutable struct CurvatureAcquisitionProducts{R<:AbstractMatrix}
    frame::R
end

struct CurvatureDetectorAcquisition{P,PR}
    plan::P
    products::PR
end

struct CurvatureWFS{F,A,B<:AbstractArrayBackend} <:
    AbstractWFS
    front_end::F
    acquisition::A
end

@inline backend(::CurvatureWFS{F,A,B}) where {F,A,B} = B()

@inline curvature_acquisition_plan(wfs::CurvatureWFS) = wfs.acquisition.plan
@inline curvature_acquisition_products(wfs::CurvatureWFS) =
    wfs.acquisition.products
@inline curvature_propagation(wfs::CurvatureWFS) = wfs.front_end.propagation
@inline curvature_propagation_plan(wfs::CurvatureWFS) =
    curvature_propagation_plan(curvature_propagation(wfs))
@inline curvature_propagation_workspace(wfs::CurvatureWFS) =
    curvature_propagation_workspace(curvature_propagation(wfs))
@inline curvature_propagation_workspace(front_end::CurvatureOpticalFrontEnd) =
    curvature_propagation_workspace(front_end.propagation)

"""
    CurvatureWFS(tel; pupil_samples, defocus_rms_nm=500.0, diffraction_padding=2,
                 readout_crop_resolution=tel.params.resolution, readout_pixels_per_sample=1,
                 readout_model=CurvatureFrameReadout(), branch_response=CurvatureBranchResponse(), ...)

Construct a curvature WFS using two propagated defocus branches.

`defocus_rms_nm` is RMS optical path difference in nanometres. The positive
and negative branches apply equal and opposite phase at the input wavelength.
`branch_response` models intra-/extra-focal throughput and background imbalance.
`readout_crop_resolution` selects the square detector-plane crop before export and
`readout_pixels_per_sample` controls the exported frame sampling for frame-style
readout.
"""
function CurvatureWFS(tel::Telescope; pupil_samples::Int, defocus_rms_nm::Real=500.0,
    diffraction_padding::Int=2, readout_model::AbstractCurvatureReadoutModel=CurvatureFrameReadout(),
    readout_crop_resolution::Integer=tel.params.resolution, readout_pixels_per_sample::Integer=1,
    branch_response::CurvatureBranchResponse=CurvatureBranchResponse(),
    T::Type{<:AbstractFloat}=Float64, backend::AbstractArrayBackend=backend(tel))
    selector = require_same_backend(tel, _resolve_backend_selector(backend))
    backend = _resolve_array_backend(selector)
    tel.params.resolution % pupil_samples == 0 ||
        throw(InvalidConfiguration("telescope resolution must be divisible by pupil_samples"))
    diffraction_padding >= 1 ||
        throw(InvalidConfiguration("diffraction_padding must be >= 1"))
    rms_nm = Optics._converted_nonnegative_finite(defocus_rms_nm, T, "Curvature defocus RMS (nm)")
    readout_crop_resolution > 0 ||
        throw(InvalidConfiguration("readout_crop_resolution must be > 0"))
    readout_crop_resolution <= tel.params.resolution ||
        throw(InvalidConfiguration("readout_crop_resolution must be <= telescope resolution"))
    readout_pixels_per_sample >= 1 ||
        throw(InvalidConfiguration("readout_pixels_per_sample must be >= 1"))
    readout_side = pupil_samples * Int(readout_pixels_per_sample)
    readout_crop_resolution % readout_side == 0 ||
        throw(InvalidConfiguration("readout_crop_resolution must be divisible by pupil_samples * readout_pixels_per_sample"))
    validate_curvature_readout_geometry(readout_model, Int(readout_pixels_per_sample))
    n = tel.params.resolution
    pad = n * diffraction_padding
    response = convert_curvature_branch_response(branch_response, T)
    defocus_pair = CurvatureDefocusPair(rms_nm, diffraction_padding)
    propagation_plan = CurvaturePropagationPlan(defocus_pair, n,
        pupil_samples, Int(readout_crop_resolution),
        Int(readout_pixels_per_sample), response)
    n_branches = 2
    phasor = backend{Complex{T}}(undef, pad, pad)
    field_stack = backend{Complex{T}}(undef, pad, pad, n_branches)
    intensity_stack = backend{T}(undef, pad, pad, n_branches)
    cropped_plus = backend{T}(undef, propagation_plan.readout_crop_resolution,
        propagation_plan.readout_crop_resolution)
    cropped_minus = similar(cropped_plus)
    frame_side = propagation_plan.pupil_samples *
        propagation_plan.readout_pixels_per_sample
    frame_plus = backend{T}(undef, frame_side, frame_side)
    frame_minus = backend{T}(undef, frame_side, frame_side)
    camera_frame = curvature_camera_frame(backend, T, pupil_samples, readout_model;
        readout_pixels_per_sample=Int(readout_pixels_per_sample))
    fill!(field_stack, zero(eltype(field_stack)))
    fill!(intensity_stack, zero(T))
    fill!(cropped_plus, zero(T))
    fill!(cropped_minus, zero(T))
    fill!(frame_plus, zero(T))
    fill!(frame_minus, zero(T))
    fill!(camera_frame, zero(T))
    fft_stack_plan = _plan_workspace_fft!(plan_fft_backend!, field_stack, (1, 2))
    propagation_workspace = CurvaturePropagationWorkspace{
        T,
        typeof(phasor),
        typeof(field_stack),
        typeof(frame_plus),
        typeof(intensity_stack),
        typeof(fft_stack_plan),
    }(
        phasor,
        field_stack,
        nothing,
        intensity_stack,
        cropped_plus,
        cropped_minus,
        frame_plus,
        frame_minus,
        fft_stack_plan,
    )
    propagation = PreparedCurvaturePropagation(propagation_plan,
        propagation_workspace)
    acquisition = CurvatureDetectorAcquisition(
        CurvatureAcquisitionPlan(readout_model),
        CurvatureAcquisitionProducts(camera_frame))
    front_end = CurvatureOpticalFrontEnd(defocus_pair, propagation, nothing)
    wfs = CurvatureWFS{
        typeof(front_end),typeof(acquisition),typeof(selector),
    }(front_end, acquisition)
    build_curvature_phasor!(curvature_propagation_workspace(wfs).phasor)
    return wfs
end

sensing_mode(::CurvatureWFS) = Diffractive()
validate_curvature_readout_geometry(::CurvatureFrameReadout, readout_pixels_per_sample::Int) = nothing
function validate_curvature_readout_geometry(::CurvatureChannelReadout, readout_pixels_per_sample::Int)
    readout_pixels_per_sample == 1 ||
        throw(InvalidConfiguration("CurvatureChannelReadout requires readout_pixels_per_sample == 1"))
    return nothing
end
convert_curvature_branch_response(response::CurvatureBranchResponse, ::Type{T}) where {T<:AbstractFloat} =
    CurvatureBranchResponse(T=T, plus_throughput=response.plus_throughput, minus_throughput=response.minus_throughput,
        plus_background=response.plus_background, minus_background=response.minus_background)
curvature_camera_dims(pupil_samples::Int, ::CurvatureFrameReadout) = (2 * pupil_samples, pupil_samples)
curvature_camera_dims(pupil_samples::Int, ::CurvatureChannelReadout) = (2, pupil_samples * pupil_samples)
curvature_camera_dims(pupil_samples::Int, readout_pixels_per_sample::Int, ::CurvatureFrameReadout) =
    (2 * pupil_samples * readout_pixels_per_sample, pupil_samples * readout_pixels_per_sample)
curvature_camera_dims(pupil_samples::Int, readout_pixels_per_sample::Int, ::CurvatureChannelReadout) = (2, pupil_samples * pupil_samples)
curvature_camera_frame(backend, ::Type{T}, pupil_samples::Int, readout_model::AbstractCurvatureReadoutModel;
    readout_pixels_per_sample::Int=1) where {T<:AbstractFloat} =
    backend{T}(undef, curvature_camera_dims(pupil_samples, readout_pixels_per_sample, readout_model)...)

@inline function _require_curvature_pupil_geometry(wfs::CurvatureWFS,
    pupil::PupilFunction)
    resolution = curvature_propagation_plan(wfs).pupil_resolution
    pupil.metadata.dimensions == (resolution, resolution) || throw(
        DimensionMismatchError(
            "CurvatureWFS PupilFunction dimensions do not match its prepared pupil grid"))
    return nothing
end

function _prepare_curvature_atmospheric_propagation(wfs::CurvatureWFS,
    pupil::PupilFunction, src::AbstractSource,
    atm::AbstractAtmosphere, model::AbstractAtmosphericFieldModel)
    plan = curvature_propagation_plan(wfs)
    workspace = curvature_propagation_workspace(wfs)
    return AtmosphericFieldPropagation(atm, pupil, src;
        model=model,
        zero_padding=plan.defocus_pair.diffraction_padding,
        T=eltype(workspace.frame_plus))
end

function build_curvature_phasor!(phasor::AbstractMatrix{Complex{T}}) where {T<:AbstractFloat}
    return build_curvature_phasor!(execution_style(phasor), phasor)
end

function build_curvature_phasor!(::ScalarCPUStyle, phasor::AbstractMatrix{Complex{T}}) where {T<:AbstractFloat}
    n = size(phasor, 1)
    scale = -T(pi) * (n + 1) / n
    @inbounds for j in 1:n, i in 1:n
        phasor[i, j] = cis(scale * (i + j - 2))
    end
    return phasor
end

function build_curvature_phasor!(style::AcceleratorStyle, phasor::AbstractMatrix{Complex{T}}) where {T<:AbstractFloat}
    n = size(phasor, 1)
    scale = -T(pi) * (n + 1) / n
    launch_kernel!(style, curvature_phasor_kernel!, phasor, scale, n; ndrange=size(phasor))
    return phasor
end

function _curvature_defocus_masks(propagation::PreparedCurvaturePropagation, wavelength_m)
    plan = curvature_propagation_plan(propagation)
    workspace = curvature_propagation_workspace(propagation)
    n = plan.pupil_resolution
    pad = size(workspace.field_stack, 1)
    λ = Optics._converted_positive_finite(wavelength_m, Float64, "Curvature wavelength (m)")
    rms_nm = Float64(plan.defocus_pair.rms_nm)
    rms_waves = λ <= 1 ? rms_nm / (λ * 1e9) : (rms_nm / λ) * 1e-9
    target = compute_device(workspace.field_stack)
    cached = workspace.cached_defocus
    if !isnothing(cached) && cached.rms_waves == rms_waves && cached.pupil_resolution == n &&
            size(cached.values) == size(workspace.field_stack) && compute_device(cached.values) == target
        return cached.values
    end

    # On the unit disk Z₄ = √3 (2ρ² − 1). The two phase factors are
    # exp(±2πi · RMS_OPD[m] · Z₄ / λ[m]); outside the disk they are unity.
    phase_scale = 2sqrt(3.0) * rms_waves
    isfinite(phase_scale) || throw(InvalidConfiguration("Curvature defocus phase must be finite"))
    center = (pad + 1) / 2
    radius = n / 2
    host = Array{eltype(workspace.field_stack)}(undef, pad, pad, 2)
    @inbounds for j in 1:pad, i in 1:pad
        r2 = ((i - center) / radius)^2 + ((j - center) / radius)^2
        positive = r2 <= 1 ? cispi(phase_scale * (2r2 - 1)) : one(ComplexF64)
        host[i, j, 1] = positive
        host[i, j, 2] = conj(positive)
    end
    masks = allocate_device_array(target, eltype(host), size(host)...)
    copyto!(masks, host)
    workspace.cached_defocus = _CurvatureDefocusMasks(rms_waves, n, masks)
    return masks
end

function sample_curvature_frames!(wfs::CurvatureWFS)
    frame = curvature_acquisition_products(wfs).frame
    return sample_curvature_frames!(
        execution_style(frame), wfs)
end

function sample_curvature_frames!(::ScalarCPUStyle, wfs::CurvatureWFS)
    plan = curvature_propagation_plan(wfs)
    workspace = curvature_propagation_workspace(wfs)
    crop_n = plan.readout_crop_resolution
    pad = size(workspace.intensity_stack, 1)
    ox = div(pad - crop_n, 2)
    oy = div(pad - crop_n, 2)
    sub = div(crop_n,
        plan.pupil_samples * plan.readout_pixels_per_sample)
    copyto!(workspace.cropped_plus,
        @view(workspace.intensity_stack[ox+1:ox+crop_n,
            oy+1:oy+crop_n, 1]))
    copyto!(workspace.cropped_minus,
        @view(workspace.intensity_stack[ox+1:ox+crop_n,
            oy+1:oy+crop_n, 2]))
    bin2d!(workspace.frame_plus, workspace.cropped_plus, sub)
    bin2d!(workspace.frame_minus, workspace.cropped_minus, sub)
    apply_curvature_branch_response!(wfs)
    pack_curvature_readout!(wfs)
    return curvature_acquisition_products(wfs).frame
end

function sample_curvature_frames!(style::AcceleratorStyle,
    wfs::CurvatureWFS)
    plan = curvature_propagation_plan(wfs)
    workspace = curvature_propagation_workspace(wfs)
    crop_n = plan.readout_crop_resolution
    pad = size(workspace.intensity_stack, 1)
    ox = div(pad - crop_n, 2)
    oy = div(pad - crop_n, 2)
    sub = div(crop_n,
        plan.pupil_samples * plan.readout_pixels_per_sample)
    response = plan.branch_response
    n_out, m_out = size(workspace.frame_plus)
    launch_kernel_async!(style, curvature_sample_branch_kernel!,
        workspace.frame_plus, workspace.intensity_stack,
        ox, oy, sub, 1, response.plus_throughput, response.plus_background, n_out, m_out;
        ndrange=size(workspace.frame_plus))
    launch_kernel_async!(style, curvature_sample_branch_kernel!,
        workspace.frame_minus, workspace.intensity_stack,
        ox, oy, sub, 2, response.minus_throughput, response.minus_background, n_out, m_out;
        ndrange=size(workspace.frame_minus))
    pack_curvature_readout!(wfs)
    return curvature_acquisition_products(wfs).frame
end

function apply_curvature_branch_response!(wfs::CurvatureWFS)
    plan = curvature_propagation_plan(wfs)
    workspace = curvature_propagation_workspace(wfs)
    response = plan.branch_response
    @. workspace.frame_plus = response.plus_throughput *
        workspace.frame_plus + response.plus_background
    @. workspace.frame_minus = response.minus_throughput *
        workspace.frame_minus + response.minus_background
    return wfs
end

function pack_curvature_readout!(wfs::CurvatureWFS)
    frame = curvature_acquisition_products(wfs).frame
    return pack_curvature_readout!(execution_style(frame),
        curvature_acquisition_plan(wfs).readout_model, wfs)
end

function pack_curvature_readout!(::ScalarCPUStyle, ::CurvatureFrameReadout, wfs::CurvatureWFS)
    workspace = curvature_propagation_workspace(wfs)
    frame = curvature_acquisition_products(wfs).frame
    side = size(workspace.frame_plus, 1)
    @views copyto!(frame[1:side, :], workspace.frame_plus)
    @views copyto!(frame[side+1:2*side, :], workspace.frame_minus)
    return frame
end

function pack_curvature_readout!(::ScalarCPUStyle, ::CurvatureChannelReadout, wfs::CurvatureWFS)
    workspace = curvature_propagation_workspace(wfs)
    frame = curvature_acquisition_products(wfs).frame
    copyto!(@view(frame[1, :]), vec(workspace.frame_plus))
    copyto!(@view(frame[2, :]), vec(workspace.frame_minus))
    return frame
end

function pack_curvature_readout!(style::AcceleratorStyle, ::CurvatureFrameReadout, wfs::CurvatureWFS)
    workspace = curvature_propagation_workspace(wfs)
    frame = curvature_acquisition_products(wfs).frame
    side = size(workspace.frame_plus, 1)
    launch_kernel!(style, curvature_frame_pack_kernel!, frame,
        workspace.frame_plus, workspace.frame_minus, side;
        ndrange=size(workspace.frame_plus))
    return frame
end

function pack_curvature_readout!(style::AcceleratorStyle, ::CurvatureChannelReadout, wfs::CurvatureWFS)
    workspace = curvature_propagation_workspace(wfs)
    frame = curvature_acquisition_products(wfs).frame
    n_sub = curvature_propagation_plan(wfs).pupil_samples
    launch_kernel!(style, curvature_channel_pack_kernel!, frame,
        workspace.frame_plus, workspace.frame_minus, n_sub;
        ndrange=size(workspace.frame_plus))
    return frame
end

function curvature_intensity!(wfs::CurvatureWFS, pupil::PupilFunction,
    src::AbstractSource)
    require_leaf_source(src, "CurvatureWFS")
    return curvature_intensity!(execution_style(
        curvature_acquisition_products(wfs).frame), wfs, pupil, src)
end

function curvature_intensity!(::ScalarCPUStyle, wfs::CurvatureWFS,
    pupil::PupilFunction, src::AbstractSource)
    _require_curvature_pupil_geometry(wfs, pupil)
    workspace = curvature_propagation_workspace(wfs)
    defocus_stack = _curvature_defocus_masks(curvature_propagation(wfs), wavelength(src))
    n = pupil.metadata.dimensions[1]
    pad = size(workspace.field_stack, 1)
    ox = div(pad - n, 2)
    oy = div(pad - n, 2)
    opd_to_cycles = eltype(workspace.frame_plus)(2) / wavelength(src)
    amp_scale = Optics._photon_amplitude_scale(src, _pupil_cell_area(pupil), eltype(workspace.frame_plus))
    amplitude = pupil.amplitude
    fill!(workspace.field_stack, zero(eltype(workspace.field_stack)))
    @inbounds for y in 1:n, x in 1:n
        if amplitude[x, y] > zero(eltype(amplitude))
            val = Optics._pupil_field_sample(amplitude[x, y], pupil.opd[x, y], amp_scale, opd_to_cycles)
            xx = ox + x
            yy = oy + y
            common = val * workspace.phasor[xx, yy]
            workspace.field_stack[xx, yy, 1] = common * defocus_stack[xx, yy, 1]
            workspace.field_stack[xx, yy, 2] = common * defocus_stack[xx, yy, 2]
        end
    end
    fraunhofer_intensity_stack!(workspace.intensity_stack,
        workspace.field_stack, workspace.fft_stack_plan)
    return sample_curvature_frames!(wfs)
end

function curvature_intensity!(style::AcceleratorStyle, wfs::CurvatureWFS,
    pupil::PupilFunction, src::AbstractSource)
    _require_curvature_pupil_geometry(wfs, pupil)
    workspace = curvature_propagation_workspace(wfs)
    defocus_stack = _curvature_defocus_masks(curvature_propagation(wfs), wavelength(src))
    n = pupil.metadata.dimensions[1]
    pad = size(workspace.field_stack, 1)
    ox = div(pad - n, 2)
    oy = div(pad - n, 2)
    opd_to_cycles = eltype(workspace.frame_plus)(2) / wavelength(src)
    amp_scale = Optics._photon_amplitude_scale(src, _pupil_cell_area(pupil), eltype(workspace.frame_plus))
    phase = begin_kernel_phase(style)
    queue_kernel!(phase, curvature_branch_field_stack_kernel!,
        workspace.field_stack, pupil.amplitude, pupil.opd,
        defocus_stack, workspace.phasor, amp_scale, opd_to_cycles, ox, oy,
        n, pad;
        ndrange=size(workspace.field_stack))
    finish_kernel_phase!(phase)
    fraunhofer_intensity_stack!(workspace.intensity_stack,
        workspace.field_stack, workspace.fft_stack_plan)
    return sample_curvature_frames!(wfs)
end

function curvature_branch_stack_from_field!(wfs::CurvatureWFS, field::ElectricField)
    workspace = curvature_propagation_workspace(wfs)
    size(field.values) == size(workspace.phasor) || throw(DimensionMismatchError(
        "ElectricField padded resolution must match CurvatureWFS diffraction grid"))
    masks = _curvature_defocus_masks(curvature_propagation(wfs), modulated_input_wavelength(field))
    return _form_curvature_field_input!(execution_style(workspace.field_stack), workspace, field, masks)
end

function curvature_intensity_from_field!(wfs::CurvatureWFS,
    pupil::PupilFunction, field::ElectricField)
    _require_curvature_pupil_geometry(wfs, pupil)
    workspace = curvature_propagation_workspace(wfs)
    curvature_branch_stack_from_field!(wfs, field)
    fraunhofer_intensity_stack!(workspace.intensity_stack,
        workspace.field_stack, workspace.fft_stack_plan)
    return sample_curvature_frames!(wfs)
end

function curvature_intensity!(wfs::CurvatureWFS, pupil::PupilFunction,
    src::AbstractSource, atm::AbstractAtmosphere;
    propagation::Union{Nothing,AtmosphericFieldPropagation}=nothing,
    model::AbstractAtmosphericFieldModel=LayeredFresnelAtmosphericPropagation(
        T=eltype(curvature_propagation_workspace(wfs).frame_plus)))
    require_leaf_source(src, "atmosphere-aware CurvatureWFS")
    prop = isnothing(propagation) ?
        _prepare_curvature_atmospheric_propagation(wfs, pupil, src, atm,
            model) : propagation
    field = propagate_atmosphere_field!(prop, atm, current_epoch(atm))
    return curvature_intensity_from_field!(wfs, pupil, field)
end

@inline wfs_output_metadata(wfs::CurvatureWFS) = wfs_output_metadata(
    curvature_acquisition_plan(wfs).readout_model, wfs)
@inline wfs_output_metadata(::CurvatureFrameReadout, wfs::CurvatureWFS) = nothing
@inline wfs_output_metadata(::CurvatureChannelReadout, wfs::CurvatureWFS) =
    ChannelReadoutMetadata(:branch_by_channel,
        size(curvature_acquisition_products(wfs).frame),
        length(curvature_acquisition_products(wfs).frame))

@inline supports_sensor_preparation(::CurvatureWFS, src::AbstractSource) =
    is_leaf_source(src)
@inline supports_detector_output(wfs::CurvatureWFS,
    det::AbstractDetector) = supports_detector_output(
    curvature_acquisition_plan(wfs).readout_model, det)
@inline supports_detector_output(::CurvatureFrameReadout, ::AbstractDetector) = true
@inline supports_detector_output(::CurvatureChannelReadout, ::AbstractDetector) = false
@inline supports_detector_output(::CurvatureChannelReadout, ::AbstractCountingDetector) = true
@inline supports_detector_output(::CurvatureChannelReadout,
    ::LinearAPDDetector) = true

@inline function prepare_sensor!(wfs::CurvatureWFS,
    pupil::PupilFunction, src::AbstractSource)
    require_leaf_source(src, "CurvatureWFS runtime preparation")
    _require_curvature_pupil_geometry(wfs, pupil)
    _curvature_defocus_masks(curvature_propagation(wfs), wavelength(src))
    return wfs
end

include("curvature/stages.jl")
