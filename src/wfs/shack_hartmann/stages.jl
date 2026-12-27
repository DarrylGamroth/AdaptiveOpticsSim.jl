#
# Prepared Shack-Hartmann stage composition
#

@inline sh_fft_amplitude_scale(::Type{T}, pad::Integer) where {T} =
    inv(T(pad))

# A focal field contributes |F|² / pad² per FFT cell. Source models that
# operate on intensities have already applied this normalization.
@inline _sh_cell_rate(field::Complex, scale) = Optics._scaled_abs2(field, scale)
@inline _sh_cell_rate(rate::Real, scale) = rate

@inline sh_stacked_asterism_compatible(source::Asterism) =
    !isempty(source.sources) && all(!is_lgs_source, source.sources)

@kernel function complex_abs2_stack_kernel!(intensity_stack, fft_stack,
    amplitude_scale, pad::Int, n_spots::Int)
    x, y, index = @index(Global, NTuple)
    if x <= pad && y <= pad && index <= n_spots
        @inbounds intensity_stack[x, y, index] =
            _sh_cell_rate(fft_stack[x, y, index], amplitude_scale)
    end
end

# Native FFT intensities are cell-integrated rates. Each output pixel sums
# the fractions of native cells inside its centered angular footprint. Source
# cells outside the finite FFT grid contribute zero; no ROI renormalization.
@inline function _sh_sample_detector_cell(stack, index::Int,
    u::Int, v::Int, pad::Int, n_out::Int, ratio::T) where {T}
    center = T(pad) / T(2)
    output_center = T(n_out) / T(2)
    # Form centered edges before scaling to retain the exact central boundary
    # even for very coarse sampling. Clamp before integer conversion so wholly
    # out-of-grid footprints never overflow a device index.
    left_x = clamp(center + (T(u - 1) - output_center) * ratio,
        zero(T), T(pad))
    left_y = clamp(center + (T(v - 1) - output_center) * ratio,
        zero(T), T(pad))
    right_x = clamp(center + (T(u) - output_center) * ratio,
        zero(T), T(pad))
    right_y = clamp(center + (T(v) - output_center) * ratio,
        zero(T), T(pad))
    first_x = max(1, floor(Int, left_x) + 1)
    first_y = max(1, floor(Int, left_y) + 1)
    last_x = min(pad, ceil(Int, right_x))
    last_y = min(pad, ceil(Int, right_y))
    scale = sh_fft_amplitude_scale(T, pad)
    value = zero(T)
    @inbounds for y in first_y:last_y, x in first_x:last_x
        weight_x = min(right_x, T(x)) - max(left_x, T(x - 1))
        weight_y = min(right_y, T(y)) - max(left_y, T(y - 1))
        value += weight_x * weight_y * _sh_cell_rate(stack[x, y, index], scale)
    end
    return value
end

@inline function _sh_write_sample!(spots, rate_map, value, i, j, u, v, n_sub, n_out)
    @inbounds spots[sh_lenslet_index(i, j, n_sub), u, v] = value
    if rate_map !== nothing
        @inbounds rate_map[(i - 1) * n_out + u, (j - 1) * n_out + v] = value
    end
    return nothing
end

@kernel function sh_sample_spot_stack_kernel!(spot_cube, rate_map, stack,
    valid_mask, ratio, n_sub::Int, pad::Int, n_out::Int)
    i, j, u, v = @index(Global, NTuple)
    if i <= n_sub && j <= n_sub && u <= n_out && v <= n_out
        index = sh_lenslet_index(i, j, n_sub)
        value = zero(eltype(spot_cube))
        if @inbounds valid_mask[i, j]
            value = _sh_sample_detector_cell(stack, index,
                u, v, pad, n_out, ratio)
        end
        _sh_write_sample!(spot_cube, rate_map, value, i, j, u, v, n_sub, n_out)
    end
end

function sample_spot_stack!(::ScalarCPUStyle,
    optics::ShackHartmannOptics)
    propagation = microlens_propagation_workspace(optics.propagation)
    intensity_stack = propagation.intensity_stack
    sampled_spot_cube = propagation.sampled_spot_cube
    pad = size(intensity_stack, 1)
    n_out = size(sampled_spot_cube, 2)
    ratio = propagation.sampling_ratio
    @inbounds for v in axes(sampled_spot_cube, 3),
            u in axes(sampled_spot_cube, 2),
            index in axes(sampled_spot_cube, 1)
        sampled_spot_cube[index, u, v] = _sh_sample_detector_cell(
            intensity_stack, index, u, v, pad, n_out, ratio)
    end
    return sampled_spot_cube
end

function sample_spot_stack!(style::AcceleratorStyle,
    optics::ShackHartmannOptics)
    propagation = microlens_propagation_workspace(optics.propagation)
    pad = size(propagation.intensity_stack, 1)
    n_out = size(propagation.sampled_spot_cube, 2)
    n_sub = n_lenslets(optics)
    launch_kernel!(style, sh_sample_spot_stack_kernel!,
        propagation.sampled_spot_cube, nothing, propagation.intensity_stack,
        optics.front_end.layout.valid_mask, propagation.sampling_ratio,
        n_sub, pad, n_out; ndrange=(n_sub, n_sub, n_out, n_out))
    return propagation.sampled_spot_cube
end

# Fourier integration of the pupil autocorrelation evaluates the focal-plane
# intensity without a finer FFT. The separable matrix formulation is related
# to Soummer et al. (2007), https://doi.org/10.1364/OE.15.015935.
struct ShackHartmannFourierIntegration{W<:AbstractMatrix,N}
    weights::W
    rows_per_thread::Val{N}
end

struct ShackHartmannFourierWorkspace{T<:AbstractFloat}
    row_integrals::Matrix{T}
    pixel_integrals::Matrix{T}
end

function _sh_fourier_pixel_weights(::Type{T}, fft_samples, pixels, bandwidth,
    ratio) where {T}
    weights = Matrix{T}(undef, pixels, fft_samples)
    for j in axes(weights, 2), i in axes(weights, 1)
        # Native samples and detector pixels have the same geometric center.
        distance = (i - 0.5 - pixels / 2) * ratio -
            (j - 0.5 - fft_samples / 2)
        integral = 1.0
        for k in 1:bandwidth
            integral += 2 * cospi(2k * distance / fft_samples) *
                sinc(k * ratio / fft_samples)
        end
        weights[i, j] = (ratio / fft_samples) * integral
    end
    return weights
end

@inline _prepare_sh_pixel_integration(::Val{:cell_overlap}, optics, input,
    workspace) = (nothing, nothing)

function _prepare_sh_pixel_integration(::Val{:fourier}, optics, input,
    workspace)
    T = eltype(workspace.intensity_stack)
    input isa PupilFunction && optics.front_end.source isa Source &&
        T in (Float32, Float64) || throw(WFSPreparationError(:wfs_optics,
        :detector_sampling, "Fourier detector sampling requires a Float32 or Float64 pupil and a monochromatic natural guide star"))
    fft_samples = size(workspace.intensity_stack, 1)
    pixels = size(workspace.sampled_spot_cube, 2)
    ratio = workspace.sampling_ratio
    bandwidth = optics.front_end.layout.subap_pixels - 1
    2bandwidth < fft_samples || throw(WFSPreparationError(:wfs_optics,
        :detector_sampling, "the focal FFT must resolve the lenslet pupil autocorrelation for Fourier detector sampling"))
    pixels * Float64(ratio) <= fft_samples || throw(WFSPreparationError(
        :wfs_optics, :detector_sampling, "the detector window must fit within the native FFT period for Fourier detector sampling"))
    weights = _sh_fourier_pixel_weights(T, fft_samples, pixels,
        bandwidth, Float64(ratio))
    return _sh_fourier_storage(execution_style(workspace.fft_stack), weights, workspace)
end

function _sh_fourier_storage(::ScalarCPUStyle, weights::Matrix{T}, workspace) where {T}
    pixels, fft_samples = size(weights)
    return ShackHartmannFourierIntegration(weights, Val(1)),
        ShackHartmannFourierWorkspace(Matrix{T}(undef, pixels, fft_samples),
            Matrix{T}(undef, pixels, pixels))
end

_sh_fourier_rows_per_thread(::AcceleratorStyle, weights) = Val(1)

function _sh_fourier_storage(style::AcceleratorStyle, weights, workspace)
    # The FFT is at least as fine as the detector. The first pass can reuse
    # the native intensity stack for its pixels × fft_samples row integrals.
    size(weights, 1) <= size(workspace.intensity_stack, 1) ||
        throw(WFSPreparationError(:wfs_optics, :detector_sampling,
            "the Fourier detector grid exceeds the native intensity workspace"))
    resident = copyto!(similar(workspace.intensity_stack, size(weights)), weights)
    return ShackHartmannFourierIntegration(resident, _sh_fourier_rows_per_thread(style, weights)), nothing
end

# For each lenslet, integrate W |F / N|² Wᵀ. Keep signed row integrals until
# both axes have been integrated. Only the final intensity is nonnegative.
@inline function _accumulate_sh_rows(values::NTuple{N}, weights, offset, x, rate) where {N}
    return ntuple(k -> @inbounds(values[k] + weights[offset + k, x] * rate), Val(N))
end

@kernel function sh_fourier_rows_kernel!(rows, fields, weights, mask, scale, ::Val{N}) where {N}
    group, y, index = @index(Global, NTuple)
    offset = (group - 1) * N
    values = ntuple(_ -> zero(eltype(rows)), Val(N))
    @inbounds if mask[index]
        for x in axes(fields, 1)
            # Share one intensity sample across N rows without reordering any sum.
            rate = _sh_cell_rate(fields[x, y, index], scale)
            values = _accumulate_sh_rows(values, weights, offset, x, rate)
        end
    end
    @inbounds for k in 1:N
        rows[offset + k, y, index] = values[k]
    end
end

@kernel function sh_fourier_pixels_kernel!(spots, rate_map, rows, weights, n_sub::Int)
    u, v, index = @index(Global, NTuple)
    value = zero(eltype(rows))
    @inbounds for y in axes(weights, 2)
        value += rows[u, y, index] * weights[v, y]
    end
    i = mod1(index, n_sub)
    j = cld(index, n_sub)
    _sh_write_sample!(spots, rate_map, max(zero(value), value), i, j, u, v,
        n_sub, size(weights, 1))
end

@inline _sample_sh_detector!(style, optics, ::Nothing, ::Nothing) =
    sample_spot_stack!(style, optics)

function _sample_sh_detector!(::ScalarCPUStyle, optics,
    integration::ShackHartmannFourierIntegration,
    scratch::ShackHartmannFourierWorkspace)
    propagation = microlens_propagation_workspace(optics.propagation)
    stack = propagation.intensity_stack
    spots = propagation.sampled_spot_cube
    weights = integration.weights
    mask = optics.front_end.layout.valid_mask
    @inbounds for index in axes(spots, 1)
        if mask[index]
            mul!(scratch.row_integrals, weights, view(stack, :, :, index))
            mul!(scratch.pixel_integrals, scratch.row_integrals,
                transpose(weights))
            for v in axes(spots, 3), u in axes(spots, 2)
                # Suppress negative roundoff at dark pixels.
                spots[index, u, v] = max(zero(eltype(spots)),
                    scratch.pixel_integrals[u, v])
            end
        else
            for v in axes(spots, 3), u in axes(spots, 2)
                spots[index, u, v] = zero(eltype(spots))
            end
        end
    end
    return spots
end

"""Run-immutable physical and numerical contract for one SH rate plane."""
struct ShackHartmannOpticsPlan{M,S,T<:AbstractFloat,SS,PI} <:
        AbstractWFSOpticsPlan
    microlens_array::M
    source::S
    threshold_convolution::T
    wavelength_m::T
    sampling_signature::SS
    pixel_integration::PI

    function ShackHartmannOpticsPlan(
        ::_WFSOpticsToken, microlens_array::M, source::S, threshold_convolution::T,
        wavelength_m::T, sampling_signature::SS,
        pixel_integration::PI) where {M, S, T<:AbstractFloat, SS, PI}
        return new{M,S,T,SS,PI}(microlens_array, source, threshold_convolution,
            wavelength_m, sampling_signature, pixel_integration)
    end
end

"""Exact live owner for one prepared Shack-Hartmann optics execution."""
struct PreparedShackHartmannOptics{P,F,W,I,O,R,L,B,D,PW}
    plan::P
    optics::F
    workspace::W
    pixel_workspace::PW
    input::I
    output::O
    workspace_binding::R
    layout_binding::L
    backend::B
    device::D

    function PreparedShackHartmannOptics(
        ::_WFSOpticsToken, plan::P, optics::F, workspace::W, pixel_workspace::PW, input::I,
        output::O, workspace_binding::R, layout_binding::L, backend::B,
        device::D) where {P<:ShackHartmannOpticsPlan, F, W, I, O, R, L, B, D, PW}
        return new{P,F,W,I,O,R,L,B,D,PW}(plan, optics, workspace, pixel_workspace, input,
            output, workspace_binding, layout_binding, backend, device)
    end
end

"""Fixed-membership spectral SH optics plan."""
struct ShackHartmannOpticsBundlePlan{P<:FixedSizeVector} <:
        AbstractWFSOpticsPlan
    plans::P

    function ShackHartmannOpticsBundlePlan(
        ::_WFSOpticsToken, plans::P) where {P<:FixedSizeVector}
        return new{P}(plans)
    end
end

"""Exact live owner for fixed-membership spectral SH optics."""
struct PreparedShackHartmannOpticsBundle{
    P,C<:FixedSizeVector,I,O}
    plan::P
    components::C
    input::I
    output::O

    function PreparedShackHartmannOpticsBundle(
        ::_WFSOpticsToken, plan::P, components::C, input::I,
        output::O) where {P<:ShackHartmannOpticsBundlePlan, C<:FixedSizeVector, I, O}
        return new{P,C,I,O}(plan, components, input, output)
    end
end

@inline wfs_optics_plan(prepared::PreparedShackHartmannOptics) = prepared.plan
@inline wfs_optical_products(prepared::PreparedShackHartmannOptics) =
    prepared.output
@inline wfs_optics_plan(prepared::PreparedShackHartmannOpticsBundle) = prepared.plan
@inline wfs_optical_products(prepared::PreparedShackHartmannOpticsBundle) =
    prepared.output

struct ShackHartmannSpectralComponent{S,T<:AbstractFloat} <: AbstractSource
    source::S
    wavelength_m::T
    photon_rate_m2_s::T
end

@inline wavelength(source::ShackHartmannSpectralComponent) =
    source.wavelength_m
@inline photon_irradiance(source::ShackHartmannSpectralComponent) =
    source.photon_rate_m2_s

@inline function _sh_microlens_workspace_binding(workspace)
    return (
        workspace.field,
        workspace.phasor,
        workspace.fft_buffer,
        workspace.fft_stack,
        workspace.intensity,
        workspace.intensity_stack,
        workspace.intensity_tmp_stack,
        workspace.temp,
        workspace.bin_buffer,
        workspace.spot,
        workspace.sampled_spot_cube,
        workspace.spot_cube_accum,
        workspace.fft_plan,
        workspace.fft_stack_plan,
        workspace.ifft_plan,
        workspace.ifft_stack_plan,
        workspace.elongation_kernel,
        workspace.lgs_kernel_fft,
        workspace.lgs_fft_stack,
        workspace.lgs_fft_plan,
        workspace.lgs_ifft_plan,
        workspace.fft_asterism_stack,
        workspace.fft_asterism_plan,
        workspace.amp_scales,
        workspace.amp_scales_host,
        workspace.opd_to_cycles,
        workspace.opd_to_cycles_host,
    )
end

@inline function _sh_layout_storage_binding(layout::SubapertureLayout)
    return (layout.valid_mask, layout.valid_mask_host,
        layout.valid_indices_host)
end

@inline _sh_input_storages(input::PupilFunction) =
    (input.amplitude, input.opd)
@inline _sh_input_storages(input::ElectricField) = (input.values,)

@inline function _require_sh_optics_aliases(input, output::IntensityMap,
    workspace, layout::SubapertureLayout)
    input_storages = _sh_input_storages(input)
    resources = (_sh_microlens_workspace_binding(workspace)...,
        layout.valid_mask, layout.valid_mask_host)
    (_wfs_mightalias_any(output.values, input_storages) ||
        _wfs_mightalias_any(output.values, resources) ||
        _wfs_any_cross_alias(input_storages, resources)) &&
        throw(WFSPreparationError(:wfs_optics, :aliasing,
            "Shack-Hartmann input, rate product, layout, and workspace storage must not alias"))
    return nothing
end

@inline function _sh_pupil_diameter(metadata::OpticalPlaneMetadata)
    return metadata.sampling[1] * metadata.dimensions[1]
end

@inline function _sh_sampling_signature(
    optics::ShackHartmannOptics)
    workspace = microlens_propagation_workspace(optics.propagation)
    return (size(workspace.fft_stack), workspace.effective_padding,
        workspace.sampling_ratio, workspace.sampled_n_pix_subap,
        workspace.phasor_ratio,
        subaperture_layout_revision(optics.front_end.layout))
end

@inline function _sh_output_wavelength(source::AbstractSource)
    return wavelength(source)
end

@inline function _sh_output_wavelength(source::SpectralSource)
    return require_sh_common_spectral_grid(source)
end

function require_sh_common_spectral_grid(source::SpectralSource)
    samples = spectral_bundle(source).samples
    isempty(samples) && throw(WFSPreparationError(:wfs_optics,
        :plane_count, "spectral source must contain at least one sample"))
    wavelength_ref = first(samples).wavelength
    @inbounds for index in 2:length(samples)
        samples[index].wavelength == wavelength_ref ||
            throw(WFSPreparationError(:wfs_optics, :plane_count,
                "distinct Shack-Hartmann spectral grids require an OpticalProductBundle"))
    end
    return wavelength_ref
end

@inline function _sh_front_end_wavelength(optics::ShackHartmannOptics,
    input::PupilFunction)
    source = optics.front_end.source
    source === nothing && throw(WFSPreparationError(:wfs_optics,
        :radiometry,
        "dimensionless PupilFunction input requires an illumination source"))
    return _sh_output_wavelength(source)
end

@inline function _sh_front_end_wavelength(::ShackHartmannOptics,
    input::ElectricField)
    return _sh_monochromatic_wavelength(input.metadata.spectral)
end


@inline _sh_monochromatic_wavelength(channel::MonochromaticChannel) =
    channel.wavelength_m

function _sh_monochromatic_wavelength(::AbstractSpectralCoordinate)
    throw(WFSPreparationError(:wfs_optics, :plane_metadata,
        "Shack-Hartmann electric-field input must declare a monochromatic channel"))
end

function _require_sh_front_end_input(optics::ShackHartmannOptics,
    input::PupilFunction)
    optics.front_end.source === nothing && throw(WFSPreparationError(
        :wfs_optics, :radiometry,
        "Shack-Hartmann WFS optics require a source for PupilFunction input"))
    _require_sh_pupil_semantics(input, :wfs_optics)
    return nothing
end

function _require_sh_pupil_semantics(input::PupilFunction, stage::Symbol)
    _require_sh_metric_coordinates(input.metadata.coordinate_domain, stage)
    _require_sh_default_orientation(input.metadata.orientation, stage)
    _require_sh_centered_geometry(input.metadata, "pupil input", stage)
    _require_sh_pupil_normalization(input.metadata.normalization, stage)
    _require_sh_pupil_measure(input.metadata.spatial_measure, stage)
    _require_sh_coherent_input(input.metadata.coherence, stage)
    _require_sh_achromatic_pupil(input.metadata.spectral, stage)
    return nothing
end

function _require_sh_front_end_input(optics::ShackHartmannOptics,
    input::ElectricField)
    optics.front_end.source === nothing || throw(WFSPreparationError(
        :wfs_optics, :radiometry,
        "photon-rate ElectricField input must not also supply a source"))
    _require_sh_metric_coordinates(input.metadata.coordinate_domain,
        :wfs_optics)
    _require_sh_default_orientation(input.metadata.orientation,
        :wfs_optics)
    _require_sh_centered_geometry(input.metadata, "electric-field input",
        :wfs_optics)
    _require_sh_field_normalization(input.metadata.normalization)
    _require_sh_field_measure(input.metadata.spatial_measure)
    _require_sh_coherent_input(input.metadata.coherence, :wfs_optics)
    return nothing
end


@inline _require_sh_metric_coordinates(::MetricCoordinates, ::Symbol) =
    nothing

function _require_sh_metric_coordinates(::AbstractPlaneCoordinateDomain,
    stage::Symbol)
    throw(WFSPreparationError(stage, :plane_metadata,
        "Shack-Hartmann pupil input must use metric coordinates"))
end

function _require_sh_default_orientation(orientation::PlaneAxisOrientation,
    stage::Symbol)
    orientation.axes == (:x, :y) && orientation.signs == (1, 1) ||
        throw(WFSPreparationError(stage, :plane_metadata,
            "Shack-Hartmann currently requires (:x, :y) axes with positive signs"))
    return nothing
end

function _require_sh_centered_geometry(metadata::OpticalPlaneMetadata,
    label::AbstractString, stage::Symbol)
    expected_centering = (
        axis_centering(metadata.dimensions[1]),
        axis_centering(metadata.dimensions[2]),
    )
    metadata.centering == expected_centering ||
        throw(WFSPreparationError(stage, :plane_metadata,
            "Shack-Hartmann $label centering does not match its dimensions"))
    metadata.origin == centered_grid_origin(metadata.dimensions,
        metadata.sampling) ||
        throw(WFSPreparationError(stage, :plane_metadata,
            "Shack-Hartmann $label must use a centered-grid origin"))
    return nothing
end

@inline _require_sh_pupil_normalization(::DimensionlessNormalization,
    ::Symbol) = nothing

function _require_sh_pupil_normalization(::AbstractOpticalNormalization,
    stage::Symbol)
    throw(WFSPreparationError(stage, :radiometry,
        "Shack-Hartmann PupilFunction amplitude must be dimensionless"))
end

@inline _require_sh_pupil_measure(::PointSampledMeasure, ::Symbol) = nothing

function _require_sh_pupil_measure(::AbstractSpatialMeasure, stage::Symbol)
    throw(WFSPreparationError(stage, :radiometry,
        "Shack-Hartmann PupilFunction amplitude must be point sampled"))
end

@inline _require_sh_coherent_input(::CoherentFieldCombination, ::Symbol) =
    nothing

function _require_sh_coherent_input(::AbstractCombinationPolicy,
    stage::Symbol)
    throw(WFSPreparationError(stage, :radiometry,
        "Shack-Hartmann pupil input must declare coherent field combination"))
end

@inline _require_sh_achromatic_pupil(::AchromaticSpectralCoordinate,
    ::Symbol) = nothing

function _require_sh_achromatic_pupil(::AbstractSpectralCoordinate,
    stage::Symbol)
    throw(WFSPreparationError(stage, :plane_metadata,
        "Shack-Hartmann PupilFunction input must be achromatic"))
end


@inline _require_sh_field_normalization(::PhotonRateNormalization) = nothing

function _require_sh_field_normalization(::AbstractOpticalNormalization)
    throw(WFSPreparationError(:wfs_optics, :radiometry,
        "electric-field input must carry photon-rate normalization"))
end

@inline _require_sh_field_measure(::CellIntegratedMeasure) = nothing

function _require_sh_field_measure(::AbstractSpatialMeasure)
    throw(WFSPreparationError(:wfs_optics, :radiometry,
        "electric-field input must carry cell-integrated photon rate"))
end

function _require_sh_stage_domains(optics::ShackHartmannOptics,
    input, output::IntensityMap)
    typeof(input.metadata.backend) === typeof(output.metadata.backend) ||
        throw(WFSPreparationError(:wfs_optics, :backend,
            "Shack-Hartmann input and output backends differ"))
    input.metadata.device == output.metadata.device ||
        throw(WFSPreparationError(:wfs_optics, :device,
            "Shack-Hartmann input and output occupy different devices"))
    workspace = microlens_propagation_workspace(optics.propagation)
    propagation_storage = workspace.fft_stack
    typeof(input.metadata.backend) === typeof(backend(propagation_storage)) ||
        throw(WFSPreparationError(:wfs_optics, :backend,
            "Shack-Hartmann input and microlens propagation backends differ"))
    input.metadata.device == compute_device(propagation_storage) ||
        throw(WFSPreparationError(:wfs_optics, :device,
            "Shack-Hartmann input and microlens propagation occupy different devices"))
    typeof(input.metadata.backend) ===
        typeof(backend(optics.front_end.layout.valid_mask)) ||
        throw(WFSPreparationError(:wfs_optics, :backend,
            "Shack-Hartmann input and subaperture-layout backends differ"))
    input.metadata.device == compute_device(optics.front_end.layout.valid_mask) ||
        throw(WFSPreparationError(:wfs_optics, :device,
            "Shack-Hartmann input and subaperture layout occupy different devices"))
    propagation_type = eltype(workspace.intensity)
    _sh_input_numeric_type(input) === propagation_type ||
        throw(WFSPreparationError(:wfs_optics, :numeric_type,
            "Shack-Hartmann input type must match prepared propagation precision"))
    output.metadata.numeric_type === propagation_type ||
        throw(WFSPreparationError(:wfs_optics, :numeric_type,
            "Shack-Hartmann rate output type must match prepared propagation precision"))
    return nothing
end

function _require_sh_layout_geometry(layout::SubapertureLayout,
    n_sub::Int, input, stage::Symbol)
    resolution = input.metadata.dimensions[1]
    input.metadata.dimensions[2] == resolution ||
        throw(WFSPreparationError(stage, :shape,
            "Shack-Hartmann pupil input must be square"))
    input.metadata.sampling[1] == input.metadata.sampling[2] ||
        throw(WFSPreparationError(stage, :plane_metadata,
            "Shack-Hartmann pupil sampling must be square"))
    resolution % n_sub == 0 ||
        throw(WFSPreparationError(stage, :shape,
            "Shack-Hartmann pupil resolution must be divisible by the lenslet count"))
    layout.subap_pixels == div(resolution, n_sub) ||
        throw(WFSPreparationError(stage, :shape,
            "SubapertureLayout sampling does not match the pupil grid"))
    layout_diameter = layout.pitch_m * n_sub
    pupil_diameter = _sh_pupil_diameter(input.metadata)
    T_geometry = promote_type(typeof(layout_diameter),
        typeof(pupil_diameter))
    isapprox(T_geometry(layout_diameter), T_geometry(pupil_diameter);
        rtol=T_geometry(8) * eps(T_geometry), atol=zero(T_geometry)) ||
        throw(WFSPreparationError(stage, :plane_metadata,
            "SubapertureLayout diameter does not match the pupil grid"))
    return resolution, pupil_diameter
end

function _require_sh_rate_mosaic(optics::ShackHartmannOptics,
    output::IntensityMap, wavelength_m::Real, pupil_diameter_m::Real)
    workspace = microlens_propagation_workspace(optics.propagation)
    n_sub = n_lenslets(optics)
    n_pix = workspace.sampled_n_pix_subap
    size(output.values) == (n_sub * n_pix, n_sub * n_pix) ||
        throw(WFSPreparationError(:wfs_optics, :shape,
            "Shack-Hartmann rate output must be an n_lenslets-by-n_lenslets tiled spot mosaic"))
    _require_sh_rate_coordinates(output.metadata.coordinate_domain)
    _require_sh_rate_measure(output.metadata.spatial_measure)
    _require_sh_default_orientation(output.metadata.orientation,
        :wfs_optics)
    _require_sh_centered_geometry(output.metadata, "rate output",
        :wfs_optics)
    T = eltype(workspace.intensity)
    requested_scale = microlens_array(optics).params.pixel_scale_arcsec
    expected_scale_arcsec = requested_scale === nothing ? sh_pixel_scale_init(
        pupil_diameter_m / n_sub,
        workspace.effective_padding, wavelength_m) *
        workspace.sampling_ratio : requested_scale
    expected_scale_rad = T(expected_scale_arcsec / ARCSEC_PER_RAD)
    output.metadata.sampling == (expected_scale_rad, expected_scale_rad) ||
        throw(WFSPreparationError(:wfs_optics, :plane_metadata,
            "Shack-Hartmann rate output sampling does not match prepared microlens propagation"))
    _require_sh_output_wavelength(output.metadata.spectral, wavelength_m)
    return nothing
end


@inline _require_sh_rate_coordinates(::AngularCoordinates) = nothing

function _require_sh_rate_coordinates(::AbstractPlaneCoordinateDomain)
    throw(WFSPreparationError(:wfs_optics, :plane_metadata,
        "Shack-Hartmann rate output must use angular coordinates"))
end

@inline _require_sh_rate_measure(::CellIntegratedMeasure) = nothing

function _require_sh_rate_measure(::AbstractSpatialMeasure)
    throw(WFSPreparationError(:wfs_optics, :radiometry,
        "Shack-Hartmann rate output must contain cell-integrated photon rate"))
end


function _require_sh_output_wavelength(channel::MonochromaticChannel,
    wavelength_m::Real)
    channel.wavelength_m == typeof(channel.wavelength_m)(wavelength_m) ||
        throw(WFSPreparationError(
        :wfs_optics, :plane_metadata,
        "Shack-Hartmann rate output wavelength does not match its optical input"))
    return nothing
end


function _require_sh_output_wavelength(::AbstractSpectralCoordinate,
    ::Real)
    throw(WFSPreparationError(:wfs_optics, :plane_metadata,
        "Shack-Hartmann rate output must declare a monochromatic channel"))
end

function _prepare_sh_optics_candidate(
    optics::ShackHartmannOptics, input,
    output::IntensityMap; detector_sampling::Val=Val(:cell_overlap))
    validate_wfs_optical_input(input)
    validate_wfs_optical_products(output)
    _require_sh_front_end_input(optics, input)
    _require_sh_stage_domains(optics, input, output)
    resolution, pupil_diameter = _require_sh_layout_geometry(
        optics.front_end.layout, n_lenslets(optics), input,
        :wfs_optics)
    wavelength_m = _sh_front_end_wavelength(optics, input)
    _prepare_microlens_sampling_wavelength!(optics, resolution,
        _sh_pupil_diameter(input.metadata), wavelength_m)
    _prepare_sh_source_workspace!(execution_style(_sh_input_storage(input)),
        optics, input, optics.front_end.source, wavelength_m)
    _require_sh_rate_mosaic(optics, output, wavelength_m,
        pupil_diameter)
    sampling_signature = _sh_sampling_signature(optics)
    workspace = microlens_propagation_workspace(optics.propagation)
    integration, pixel_workspace = _prepare_sh_pixel_integration(
        detector_sampling, optics, input, workspace)
    T = eltype(workspace.intensity)
    plan = ShackHartmannOpticsPlan(
        _WFSOpticsToken(), optics.front_end.microlens_array, optics.front_end.source,
        T(optics.front_end.threshold_convolution), T(wavelength_m),
        sampling_signature, integration)
    _require_sh_optics_aliases(input, output, workspace,
        optics.front_end.layout)
    return PreparedShackHartmannOptics(_WFSOpticsToken(), plan, optics,
        workspace, pixel_workspace, input, output,
        _sh_microlens_workspace_binding(workspace),
        _sh_layout_storage_binding(optics.front_end.layout),
        input.metadata.backend, input.metadata.device)
end

function _sh_independent_optics(
    optics::ShackHartmannOptics{F,PR}, source) where {F,PR}
    sourced = _sh_optics_with_source(optics, source)
    propagation = _prepare_microlens_propagation_like(sourced.propagation)
    return ShackHartmannOptics(sourced.front_end,
        propagation)
end

function _sh_commit_optics_candidate!(
    optics::ShackHartmannOptics,
    candidate::PreparedShackHartmannOptics{P}) where {P}
    workspace = microlens_propagation_workspace(optics.propagation)
    _replace_microlens_propagation_workspace!(workspace,
        candidate.workspace)
    return PreparedShackHartmannOptics(_WFSOpticsToken(), candidate.plan, optics,
        workspace, candidate.pixel_workspace, candidate.input, candidate.output,
        _sh_microlens_workspace_binding(workspace),
        candidate.layout_binding, candidate.backend, candidate.device)
end

"""
    prepare_wfs_optics(optics::ShackHartmannOptics, input, output;
        detector_sampling=Val(:cell_overlap))

Prepare the Shack–Hartmann rate mosaic. Use `Val(:fourier)` to integrate a
band-limited focal-plane intensity over each detector pixel for Float32 or
Float64 propagation with a monochromatic natural guide star on CPU or GPU.
"""
function prepare_wfs_optics(
    optics::ShackHartmannOptics, input,
    output::IntensityMap; detector_sampling::Val=Val(:cell_overlap))
    candidate_optics = _sh_independent_optics(optics,
        optics.front_end.source)
    candidate = _prepare_sh_optics_candidate(
        candidate_optics, input, output; detector_sampling)
    return _sh_commit_optics_candidate!(optics, candidate)
end

@inline _prepare_sh_source_workspace!(::AbstractExecutionStyle,
    ::ShackHartmannOptics, input, source, wavelength_m) =
    nothing

@inline _prepare_sh_asterism_workspace!(::AbstractExecutionStyle,
    ::ShackHartmannOptics, ::Asterism) = nothing

function _prepare_sh_asterism_workspace!(::AcceleratorStyle,
    optics::ShackHartmannOptics, source::Asterism)
    sh_stacked_asterism_compatible(source) &&
        ensure_sh_asterism_buffers!(optics, length(source.sources))
    return nothing
end

function _prepare_sh_source_workspace!(style::AbstractExecutionStyle,
    optics::ShackHartmannOptics, input::PupilFunction,
    source::Asterism, wavelength_m::Real)
    _prepare_sh_asterism_workspace!(style, optics, source)
    @inbounds for component in source.sources
        _prepare_sh_source_workspace!(style, optics, input, component,
            wavelength(component))
    end
    return nothing
end

function _prepare_sh_source_workspace!(::AbstractExecutionStyle,
    optics::ShackHartmannOptics, input::PupilFunction,
    source::LGSSource, wavelength_m::Real)
    return _prepare_sh_lgs_workspace!(sodium_layer_profile_style(source),
        optics, input,
        source, wavelength_m)
end

function _prepare_sh_source_workspace!(::AbstractExecutionStyle,
    optics::ShackHartmannOptics, input::PupilFunction,
    source::ShackHartmannSpectralComponent{<:LGSSource}, wavelength_m::Real)
    return _prepare_sh_lgs_workspace!(
        sodium_layer_profile_style(source.source), optics,
        input, source.source, wavelength_m)
end

function _prepare_sh_lgs_workspace!(::NoSodiumLayerProfileStyle,
    optics::ShackHartmannOptics, ::PupilFunction,
    source::LGSSource, ::Real)
    workspace = microlens_propagation_workspace(optics.propagation)
    T = eltype(workspace.elongation_kernel)
    factor = T(lgs_elongation_factor(source))
    workspace.elongation_kernel =
        prepare_elongation_kernel!(workspace.elongation_kernel, factor)
    return nothing
end

function _prepare_sh_lgs_workspace!(::SampledSodiumLayerProfileStyle,
    optics::ShackHartmannOptics, input::PupilFunction,
    source::LGSSource, wavelength_m::Real)
    metadata = input.metadata
    ensure_lgs_kernels!(optics, source, metadata.dimensions,
        _sh_pupil_diameter(metadata), metadata.sampling, metadata.origin,
        wavelength_m)
    return nothing
end

function prepare_wfs_optics(
    optics::ShackHartmannOptics{
        <:ShackHartmannOpticalFrontEnd{
            M,L,FT,<:SpectralSource}}, input,
    output::OpticalProductBundle) where {M,L,FT}
    validate_wfs_optical_input(input)
    validate_wfs_optical_products(output)
    source = optics.front_end.source
    samples = spectral_bundle(source).samples
    length(output) == length(samples) || throw(WFSPreparationError(
        :wfs_optics, :plane_count,
        "spectral Shack-Hartmann output count must match its spectral samples"))
    input_type = _sh_input_numeric_type(input)
    T = promote_type(input_type, typeof(photon_irradiance(source)))
    first_sample = first(samples)
    first_component = ShackHartmannSpectralComponent(source.source,
        T(first_sample.wavelength),
        T(photon_irradiance(source)) * T(first_sample.weight))
    first_optics = _sh_independent_optics(optics, first_component)
    first_plan = _prepare_sh_optics_candidate(first_optics,
        input, output[1])
    components = Vector{typeof(first_plan)}(undef, length(samples))
    components[1] = first_plan
    @inbounds for index in 2:length(samples)
        sample = samples[index]
        component = ShackHartmannSpectralComponent(source.source,
            T(sample.wavelength),
            T(photon_irradiance(source)) * T(sample.weight))
        component_optics = _sh_independent_optics(optics, component)
        components[index] = _prepare_sh_optics_candidate(
            component_optics, input, output[index])
    end
    fixed_components = FixedSizeVectorDefault{typeof(first_plan)}(components)
    plan_values = FixedSizeVectorDefault{
        typeof(first_plan.plan)}(map(wfs_optics_plan, components))
    plan = ShackHartmannOpticsBundlePlan(_WFSOpticsToken(), plan_values)
    return PreparedShackHartmannOpticsBundle(_WFSOpticsToken(), plan,
        fixed_components, input, output)
end

@inline function _sh_optics_with_source(
    optics::ShackHartmannOptics, source)
    return ShackHartmannOptics(optics, source)
end

@inline function _require_sh_optics_binding(output::IntensityMap, input,
    prepared::PreparedShackHartmannOptics)
    output.metadata === prepared.output.metadata &&
        output.values === prepared.output.values ||
        throw(WFSPreparationError(:wfs_optics, :prepared_binding,
            "Shack-Hartmann rate output does not match prepared storage"))
    input === prepared.input || throw(WFSPreparationError(:wfs_optics,
        :prepared_binding,
        "Shack-Hartmann pupil input does not match prepared storage"))
    optics = prepared.optics
    plan = prepared.plan
    workspace = microlens_propagation_workspace(optics.propagation)
    workspace === prepared.workspace &&
        _sh_microlens_workspace_binding(workspace) ===
            prepared.workspace_binding ||
        throw(WFSPreparationError(:wfs_optics, :prepared_binding,
            "Shack-Hartmann microlens workspace was replaced after preparation"))
    _sh_layout_storage_binding(optics.front_end.layout) ===
        prepared.layout_binding ||
        throw(WFSPreparationError(:wfs_optics, :prepared_binding,
            "Shack-Hartmann layout storage was replaced after preparation"))
    optics.front_end.microlens_array === plan.microlens_array &&
        optics.front_end.source === plan.source &&
        isequal(optics.front_end.threshold_convolution,
            plan.threshold_convolution) ||
        throw(WFSPreparationError(:wfs_optics, :prepared_binding,
            "Shack-Hartmann optical definition changed after preparation"))
    _sh_sampling_signature(optics) == plan.sampling_signature ||
        throw(WFSPreparationError(:wfs_optics, :prepared_binding,
            "Shack-Hartmann microlens sampling no longer matches its prepared plan"))
    input.metadata.backend === prepared.backend &&
        output.metadata.backend === prepared.backend &&
        input.metadata.device == prepared.device &&
        output.metadata.device == prepared.device ||
        throw(WFSPreparationError(:wfs_optics, :prepared_binding,
            "Shack-Hartmann backend or device binding changed after preparation"))
    _require_sh_optics_aliases(input, output, workspace,
        optics.front_end.layout)
    return nothing
end

@inline validate_wfs_optics_binding(output::IntensityMap, input,
    plan::PreparedShackHartmannOptics) =
    _require_sh_optics_binding(output, input, plan)

@kernel function sh_explicit_pupil_stack_kernel!(fft_stack, valid_mask,
    amplitude, opd, phasor, amp_scale, opd_to_cycles, n_sub::Int, sub::Int,
    ox::Int, oy::Int, n::Int, pad::Int)
    x, y, i, j = @index(Global, NTuple)
    if x <= pad && y <= pad && i <= n_sub && j <= n_sub
        index = sh_lenslet_index(i, j, n_sub)
        xi = x - ox
        yi = y - oy
        value = zero(eltype(fft_stack))
        if 1 <= xi <= sub && 1 <= yi <= sub && @inbounds(valid_mask[i, j])
            px = (i - 1) * sub + xi
            py = (j - 1) * sub + yi
            if px <= n && py <= n
                @inbounds value = amp_scale * amplitude[px, py] *
                    cispi(opd_to_cycles * opd[px, py]) * phasor[x, y]
            end
        end
        @inbounds fft_stack[x, y, index] = value
    end
end

@kernel function sh_explicit_field_stack_kernel!(fft_stack, valid_mask,
    pupil_field, phasor, n_sub::Int, sub::Int, ox::Int, oy::Int, n::Int,
    pad::Int)
    x, y, i, j = @index(Global, NTuple)
    if x <= pad && y <= pad && i <= n_sub && j <= n_sub
        index = sh_lenslet_index(i, j, n_sub)
        xi = x - ox
        yi = y - oy
        value = zero(eltype(fft_stack))
        if 1 <= xi <= sub && 1 <= yi <= sub && @inbounds(valid_mask[i, j])
            px = (i - 1) * sub + xi
            py = (j - 1) * sub + yi
            if px <= n && py <= n
                @inbounds value = pupil_field[px, py] * phasor[x, y]
            end
        end
        @inbounds fft_stack[x, y, index] = value
    end
end

@kernel function sh_explicit_pupil_asterism_stack_kernel!(fft_stack,
    valid_mask, amplitude, opd, phasor, amp_scales, opd_to_cycles,
    n_sub::Int, sub::Int, ox::Int, oy::Int, n::Int, pad::Int,
    n_spots::Int, n_src::Int)
    x, y, source_index, i, j = @index(Global, NTuple)
    if x <= pad && y <= pad && source_index <= n_src &&
            i <= n_sub && j <= n_sub
        spot_index = sh_lenslet_index(i, j, n_sub)
        stack_index = (source_index - 1) * n_spots + spot_index
        xi = x - ox
        yi = y - oy
        value = zero(eltype(fft_stack))
        if 1 <= xi <= sub && 1 <= yi <= sub &&
                @inbounds(valid_mask[i, j])
            px = (i - 1) * sub + xi
            py = (j - 1) * sub + yi
            if px <= n && py <= n
                @inbounds value = amp_scales[source_index] *
                    amplitude[px, py] *
                    cispi(opd_to_cycles[source_index] * opd[px, py]) *
                    phasor[x, y]
            end
        end
        @inbounds fft_stack[x, y, stack_index] = value
    end
end

function _form_sh_explicit_stack!(::ScalarCPUStyle,
    sensor::ShackHartmannOptics, input::PupilFunction,
    source::AbstractSource, wavelength_m, integration=nothing,
    pixel_workspace=nothing)
    workspace = microlens_propagation_workspace(sensor.propagation)
    n = input.metadata.dimensions[1]
    n_sub = n_lenslets(sensor)
    sub = div(n, n_sub)
    pad = size(workspace.fft_stack, 1)
    ox = div(pad - sub, 2)
    oy = div(pad - sub, 2)
    T = eltype(workspace.intensity_stack)
    pupil_cell_area = T(input.metadata.sampling[1] *
        input.metadata.sampling[2])
    amp_scale = sqrt(T(photon_irradiance(source)) * pupil_cell_area)
    opd_to_cycles = T(2) / T(wavelength_m)
    fill!(workspace.fft_stack, zero(eltype(workspace.fft_stack)))
    index = 1
    @inbounds for j in 1:n_sub, i in 1:n_sub
        if sensor.front_end.layout.valid_mask[i, j]
            for y in 1:sub, x in 1:sub
                px = (i - 1) * sub + x
                py = (j - 1) * sub + y
                workspace.fft_stack[ox + x, oy + y, index] =
                    amp_scale * input.amplitude[px, py] *
                    cispi(opd_to_cycles * input.opd[px, py]) *
                    workspace.phasor[ox + x, oy + y]
            end
        end
        index += 1
    end
    return _finish_sh_explicit_stack!(ScalarCPUStyle(), sensor, input,
        source, integration, pixel_workspace)
end

function _enqueue_sh_pupil_stack!(style::AcceleratorStyle,
    sensor::ShackHartmannOptics, input::PupilFunction,
    source::AbstractSource, wavelength_m)
    workspace = microlens_propagation_workspace(sensor.propagation)
    n = input.metadata.dimensions[1]
    n_sub = n_lenslets(sensor)
    sub = div(n, n_sub)
    pad = size(workspace.fft_stack, 1)
    ox = div(pad - sub, 2)
    oy = div(pad - sub, 2)
    T = eltype(workspace.intensity_stack)
    pupil_cell_area = T(input.metadata.sampling[1] *
        input.metadata.sampling[2])
    amp_scale = sqrt(T(photon_irradiance(source)) * pupil_cell_area)
    opd_to_cycles = T(2) / T(wavelength_m)
    launch_kernel_async!(style, sh_explicit_pupil_stack_kernel!,
        workspace.fft_stack, sensor.front_end.layout.valid_mask, input.amplitude,
        input.opd, workspace.phasor, amp_scale, opd_to_cycles, n_sub, sub,
        ox, oy, n, pad; ndrange=(pad, pad, n_sub, n_sub))
    return nothing
end

function _form_sh_explicit_stack!(style::AcceleratorStyle,
    sensor::ShackHartmannOptics, input::PupilFunction,
    source::AbstractSource, wavelength_m)
    _enqueue_sh_pupil_stack!(style, sensor, input, source, wavelength_m)
    synchronize_backend!(style)
    return _finish_sh_explicit_stack!(style, sensor, input, source)
end

function _form_sh_explicit_stack!(::ScalarCPUStyle,
    sensor::ShackHartmannOptics, input::ElectricField, ::Nothing,
    wavelength_m)
    workspace = microlens_propagation_workspace(sensor.propagation)
    n = input.metadata.dimensions[1]
    n_sub = n_lenslets(sensor)
    sub = div(n, n_sub)
    pad = size(workspace.fft_stack, 1)
    ox = div(pad - sub, 2)
    oy = div(pad - sub, 2)
    fill!(workspace.fft_stack, zero(eltype(workspace.fft_stack)))
    index = 1
    @inbounds for j in 1:n_sub, i in 1:n_sub
        if sensor.front_end.layout.valid_mask[i, j]
            for y in 1:sub, x in 1:sub
                px = (i - 1) * sub + x
                py = (j - 1) * sub + y
                workspace.fft_stack[ox + x, oy + y, index] =
                    input.values[px, py] * workspace.phasor[ox + x, oy + y]
            end
        end
        index += 1
    end
    return _finish_sh_explicit_stack!(ScalarCPUStyle(), sensor, input,
        nothing)
end

function _form_sh_explicit_stack!(style::AcceleratorStyle,
    sensor::ShackHartmannOptics, input::ElectricField, ::Nothing,
    wavelength_m)
    workspace = microlens_propagation_workspace(sensor.propagation)
    n = input.metadata.dimensions[1]
    n_sub = n_lenslets(sensor)
    sub = div(n, n_sub)
    pad = size(workspace.fft_stack, 1)
    ox = div(pad - sub, 2)
    oy = div(pad - sub, 2)
    launch_kernel_async!(style, sh_explicit_field_stack_kernel!,
        workspace.fft_stack, sensor.front_end.layout.valid_mask, input.values,
        workspace.phasor, n_sub, sub, ox, oy, n, pad;
        ndrange=(pad, pad, n_sub, n_sub))
    synchronize_backend!(style)
    return _finish_sh_explicit_stack!(style, sensor, input, nothing)
end

function _form_sh_explicit_asterism_serial!(style::AbstractExecutionStyle,
    sensor::ShackHartmannOptics, input::PupilFunction,
    source::Asterism)
    wavelength(source)
    workspace = microlens_propagation_workspace(sensor.propagation)
    fill!(workspace.spot_cube_accum,
        zero(eltype(workspace.spot_cube_accum)))
    @inbounds for component in source.sources
        _form_sh_explicit_stack!(style, sensor, input, component,
            wavelength(component))
        @. workspace.spot_cube_accum = workspace.spot_cube_accum +
            workspace.sampled_spot_cube
    end
    copyto!(workspace.sampled_spot_cube, workspace.spot_cube_accum)
    return workspace.sampled_spot_cube
end

@inline _form_sh_explicit_asterism!(style::ScalarCPUStyle,
    sensor::ShackHartmannOptics, input::PupilFunction,
    source::Asterism) =
    _form_sh_explicit_asterism_serial!(style, sensor, input, source)

function _form_sh_explicit_asterism!(style::AcceleratorStyle,
    sensor::ShackHartmannOptics, input::PupilFunction,
    source::Asterism)
    sh_stacked_asterism_compatible(source) ||
        return _form_sh_explicit_asterism_serial!(style, sensor, input,
            source)
    workspace = microlens_propagation_workspace(sensor.propagation)
    n_src = length(source.sources)
    n = input.metadata.dimensions[1]
    n_sub = n_lenslets(sensor)
    n_spots = n_sub * n_sub
    sub = div(n, n_sub)
    pad = size(workspace.fft_stack, 1)
    ox = div(pad - sub, 2)
    oy = div(pad - sub, 2)
    T = eltype(workspace.intensity_stack)
    pupil_cell_area = T(input.metadata.sampling[1] *
        input.metadata.sampling[2])
    @inbounds for index in eachindex(source.sources)
        component = source.sources[index]
        workspace.amp_scales_host[index] =
            sqrt(T(photon_irradiance(component)) * pupil_cell_area)
        workspace.opd_to_cycles_host[index] = T(2) / T(wavelength(component))
    end
    copyto!(workspace.amp_scales, workspace.amp_scales_host)
    copyto!(workspace.opd_to_cycles, workspace.opd_to_cycles_host)
    total = n_spots * n_src
    fft_view = @view workspace.fft_asterism_stack[:, :, 1:total]
    intensity_view = @view workspace.intensity_tmp_stack[:, :, 1:total]
    launch_kernel_async!(style, sh_explicit_pupil_asterism_stack_kernel!,
        fft_view, sensor.front_end.layout.valid_mask, input.amplitude, input.opd,
        workspace.phasor, workspace.amp_scales, workspace.opd_to_cycles,
        n_sub, sub, ox, oy, n, pad, n_spots, n_src;
        ndrange=(pad, pad, n_src, n_sub, n_sub))
    synchronize_backend!(style)
    execute_fft_plan!(fft_view, workspace.fft_asterism_plan)
    amplitude_scale = sh_fft_amplitude_scale(T, pad)
    phase = begin_kernel_phase(style)
    queue_kernel!(phase, complex_abs2_stack_kernel!, intensity_view,
        fft_view, amplitude_scale, pad, total;
        ndrange=size(intensity_view))
    queue_kernel!(phase, reduce_grouped_blocks_kernel!,
        workspace.intensity_stack, intensity_view, n_spots, n_src,
        size(workspace.intensity_stack, 1),
        size(workspace.intensity_stack, 2);
        ndrange=size(workspace.intensity_stack))
    finish_kernel_phase!(phase)
    sample_spot_stack!(style, sensor)
    return workspace.sampled_spot_cube
end

@inline _form_sh_explicit_stack!(style::ScalarCPUStyle,
    sensor::ShackHartmannOptics, input::PupilFunction,
    source::Asterism,
    wavelength_m) = _form_sh_explicit_asterism!(style, sensor, input, source)

@inline _form_sh_explicit_stack!(style::AcceleratorStyle,
    sensor::ShackHartmannOptics, input::PupilFunction,
    source::Asterism,
    wavelength_m) = _form_sh_explicit_asterism!(style, sensor, input, source)

function _finish_sh_explicit_stack!(style::AbstractExecutionStyle,
    sensor::ShackHartmannOptics, input, source, integration=nothing,
    pixel_workspace=nothing)
    workspace = microlens_propagation_workspace(sensor.propagation)
    execute_fft_plan!(workspace.fft_stack, workspace.fft_stack_plan)
    T = eltype(workspace.intensity_stack)
    pad = size(workspace.fft_stack, 1)
    amplitude_scale = sh_fft_amplitude_scale(T, pad)
    _sh_stack_intensity!(style, sensor, amplitude_scale, pad)
    _apply_sh_source_spot_model!(style, sensor, input, source)
    _sample_sh_detector!(style, sensor, integration, pixel_workspace)
    return workspace.sampled_spot_cube
end

@inline _apply_sh_source_spot_model!(::AbstractExecutionStyle,
    ::ShackHartmannOptics, input, source) = nothing

@inline function _apply_sh_source_spot_model!(style::AbstractExecutionStyle,
    sensor::ShackHartmannOptics, input, source::LGSSource)
    return _apply_sh_lgs_spot_model!(sodium_layer_profile_style(source),
        style, sensor,
        input, source, wavelength(source))
end

@inline function _apply_sh_source_spot_model!(style::AbstractExecutionStyle,
    sensor::ShackHartmannOptics, input,
    source::ShackHartmannSpectralComponent{<:LGSSource})
    return _apply_sh_lgs_spot_model!(
        sodium_layer_profile_style(source.source), style,
        sensor, input, source.source, wavelength(source))
end

function _apply_sh_lgs_spot_model!(::NoSodiumLayerProfileStyle,
    ::AbstractExecutionStyle, sensor::ShackHartmannOptics, input,
    source::LGSSource,
    wavelength_m::Real)
    workspace = microlens_propagation_workspace(sensor.propagation)
    workspace.elongation_kernel = apply_prepared_elongation_stack!(
        workspace.intensity_stack, lgs_elongation_factor(source),
        workspace.intensity_tmp_stack, workspace.elongation_kernel)
    return nothing
end

function _apply_sh_lgs_spot_model!(::SampledSodiumLayerProfileStyle,
    ::AbstractExecutionStyle, sensor::ShackHartmannOptics, input,
    source::LGSSource,
    wavelength_m::Real)
    metadata = input.metadata
    ensure_lgs_kernels!(sensor, source, metadata.dimensions,
        _sh_pupil_diameter(metadata), metadata.sampling, metadata.origin,
        wavelength_m)
    workspace = microlens_propagation_workspace(sensor.propagation)
    _apply_sh_lgs_convolution!(execution_style(workspace.intensity_stack),
        workspace.intensity_stack, workspace.lgs_kernel_fft, workspace.lgs_fft_stack,
        workspace.lgs_fft_plan, workspace.lgs_ifft_plan)
    return nothing
end

function _sh_stack_intensity!(::ScalarCPUStyle,
    sensor::ShackHartmannOptics,
    amplitude_scale, ::Int)
    workspace = microlens_propagation_workspace(sensor.propagation)
    @inbounds for index in axes(workspace.fft_stack, 3),
            y in axes(workspace.fft_stack, 2),
            x in axes(workspace.fft_stack, 1)
        workspace.intensity_stack[x, y, index] =
            _sh_cell_rate(workspace.fft_stack[x, y, index], amplitude_scale)
    end
    return workspace.intensity_stack
end

function _sh_stack_intensity!(style::AcceleratorStyle,
    sensor::ShackHartmannOptics, amplitude_scale, pad::Int)
    workspace = microlens_propagation_workspace(sensor.propagation)
    launch_kernel!(style, complex_abs2_stack_kernel!,
        workspace.intensity_stack, workspace.fft_stack,
        amplitude_scale, pad, n_lenslets(sensor)^2;
        ndrange=size(workspace.intensity_stack))
    return workspace.intensity_stack
end

function _enqueue_sh_detector!(style, rate_map, optics, ::Nothing)
    workspace = microlens_propagation_workspace(optics.propagation)
    n_sub = n_lenslets(optics)
    n_out = size(workspace.sampled_spot_cube, 2)
    pad = size(workspace.fft_stack, 1)
    launch_kernel_async!(style, sh_sample_spot_stack_kernel!,
        workspace.sampled_spot_cube, rate_map, workspace.fft_stack,
        optics.front_end.layout.valid_mask, workspace.sampling_ratio,
        n_sub, pad, n_out; ndrange=(n_sub, n_sub, n_out, n_out))
    return nothing
end

function _enqueue_sh_detector!(style, rate_map, optics,
    integration::ShackHartmannFourierIntegration{W,N}) where {W,N}
    workspace = microlens_propagation_workspace(optics.propagation)
    rows = workspace.intensity_stack
    weights = integration.weights
    pixels, pad = size(weights)
    count = size(workspace.fft_stack, 3)
    launch_kernel_async!(style, sh_fourier_rows_kernel!, rows, workspace.fft_stack,
        weights, optics.front_end.layout.valid_mask, sh_fft_amplitude_scale(eltype(rows), pad),
        integration.rows_per_thread; ndrange=(div(pixels, N), pad, count))
    launch_kernel_async!(style, sh_fourier_pixels_kernel!, workspace.sampled_spot_cube,
        rate_map, rows, weights, n_lenslets(optics); ndrange=(pixels, pixels, count))
    return nothing
end

# Both streamed and captured single-source execution use the same prepared
# sampler, with no intermediate host observation or separate mosaic copy.
function enqueue_wfs_optical_products!(output::IntensityMap, input::PupilFunction,
    prepared::PreparedShackHartmannOptics)
    return _enqueue_sh_rate!(execution_style(input.opd), output, input, prepared,
        prepared.optics.front_end.source)
end

function _enqueue_sh_rate!(style::AcceleratorStyle, output, input, prepared, source::Source)
    optics = prepared.optics
    workspace = prepared.workspace
    _enqueue_sh_pupil_stack!(style, optics, input, source, _sh_front_end_wavelength(optics, input))
    enqueue_fft_plan!(workspace.fft_stack, workspace.fft_stack_plan)
    _enqueue_sh_detector!(style, output.values, optics, prepared.plan.pixel_integration)
    return output
end

@inline _form_sh_prepared_stack!(style, optics, input, source, wavelength,
    ::Nothing, ::Nothing) =
    _form_sh_explicit_stack!(style, optics, input, source, wavelength)

@inline _form_sh_prepared_stack!(style::ScalarCPUStyle, optics,
    input::PupilFunction, source::Source, wavelength,
    integration::ShackHartmannFourierIntegration,
    pixel_workspace::ShackHartmannFourierWorkspace) =
    _form_sh_explicit_stack!(style, optics, input, source, wavelength,
        integration, pixel_workspace)

function form_wfs_optical_products!(output::IntensityMap, input,
    prepared::PreparedShackHartmannOptics)
    _require_sh_optics_binding(output, input, prepared)
    return _form_sh_rate!(execution_style(_sh_input_storage(input)), output,
        input, prepared, prepared.optics.front_end.source)
end

function _form_sh_rate!(style::AcceleratorStyle, output, input::PupilFunction,
    prepared, source::Source)
    _enqueue_sh_rate!(style, output, input, prepared, source)
    synchronize_backend!(style)
    return output
end

function _form_sh_rate!(style, output, input, prepared, source)
    optics = prepared.optics
    wavelength_m = _sh_front_end_wavelength(optics, input)
    _form_sh_prepared_stack!(style, optics, input, source, wavelength_m,
        prepared.plan.pixel_integration, prepared.pixel_workspace)
    _tile_shack_hartmann_spot_cube!(output.values,
        prepared.workspace.sampled_spot_cube, n_lenslets(optics))
    return output
end

function form_wfs_optical_products!(output::OpticalProductBundle, input,
    prepared::PreparedShackHartmannOpticsBundle)
    validate_wfs_optics_binding(output, input, prepared)
    @inbounds for index in eachindex(prepared.components)
        form_wfs_optical_products!(output[index], input,
            prepared.components[index])
    end
    return output
end

function validate_wfs_optics_binding(
    output::OpticalProductBundle, input,
    prepared::PreparedShackHartmannOpticsBundle)
    output === prepared.output && input === prepared.input ||
        throw(WFSPreparationError(:wfs_optics, :prepared_binding,
            "spectral Shack-Hartmann products do not match prepared storage"))
    length(prepared.plan.plans) == length(prepared.components) ||
        throw(WFSPreparationError(:wfs_optics, :prepared_binding,
            "spectral Shack-Hartmann plan membership changed"))
    @inbounds for index in eachindex(prepared.components)
        prepared.components[index].plan === prepared.plan.plans[index] ||
            throw(WFSPreparationError(:wfs_optics,
                :prepared_binding,
                "spectral Shack-Hartmann component plan was replaced"))
        validate_wfs_optics_binding(output[index], input,
            prepared.components[index])
    end
    return nothing
end

"""
    photon_rate_map(sensor, input, source=nothing)
    photon_rate_map(model, input, values)

Allocate a detector-plane photon-rate mosaic with metadata compatible with a
prepared Shack-Hartmann optical front end. Execution remains allocation-free;
the `values` overload binds an already allocated caller-owned, one-based output
matrix.
"""
function photon_rate_map(
    sensor::ShackHartmannWFS,
    input::Union{PupilFunction,ElectricField}, source::SpectralSource)
    return photon_rate_map(
        ShackHartmannOptics(sensor.optics, source), input,
        source)
end

function photon_rate_map(
    model::ShackHartmannOptics,
    input::Union{PupilFunction,ElectricField}, source::SpectralSource)
    samples = spectral_bundle(source).samples
    T = eltype(model.propagation.workspace.intensity)
    first_sample = first(samples)
    first_component = ShackHartmannSpectralComponent(source.source,
        T(first_sample.wavelength),
        T(photon_irradiance(source)) * T(first_sample.weight))
    first_map = photon_rate_map(
        _sh_optics_with_source(model, first_component), input)
    maps = Vector{typeof(first_map)}(undef, length(samples))
    maps[1] = first_map
    @inbounds for index in 2:length(samples)
        sample = samples[index]
        component = ShackHartmannSpectralComponent(source.source,
            T(sample.wavelength),
            T(photon_irradiance(source)) * T(sample.weight))
        maps[index] = photon_rate_map(
            _sh_optics_with_source(model, component), input)
    end
    return OpticalProductBundle(maps)
end


function photon_rate_map(sensor::ShackHartmannWFS,
    input::Union{PupilFunction,ElectricField}, source=nothing)
    optics = source === nothing ? sensor.optics :
        ShackHartmannOptics(sensor.optics, source)
    return photon_rate_map(optics, input)
end

function _shack_hartmann_rate_map(
    resolved_model::ShackHartmannOptics,
    input::Union{PupilFunction,ElectricField},
    values::AbstractMatrix,
)
    Base.require_one_based_indexing(values)
    wavelength_m = _sh_front_end_wavelength(resolved_model, input)
    sampling = _sh_microlens_sampling_configuration(resolved_model,
        input.metadata.dimensions[1],
        _sh_pupil_diameter(input.metadata), wavelength_m)
    propagation = microlens_propagation_workspace(resolved_model.propagation)
    n = n_lenslets(resolved_model) * sampling.spot_samples_per_axis
    T = eltype(propagation.intensity)
    eltype(values) === T || throw(WFSPreparationError(
        :wfs_optics,
        :numeric_type,
        "Shack-Hartmann rate output numeric type must match its optics workspace",
    ))
    size(values) == (n, n) || throw(WFSPreparationError(
        :wfs_optics,
        :shape,
        "Shack-Hartmann rate output must match the configured spot mosaic",
    ))
    compute_device(values) == compute_device(_sh_input_storage(input)) ||
        throw(WFSPreparationError(
            :wfs_optics,
            :device,
            "Shack-Hartmann input and rate output occupy different compute devices",
        ))
    pixel_scale_rad = T(sampling.pixel_scale_arcsec / ARCSEC_PER_RAD)
    metadata = OpticalPlaneMetadata(DetectorPlane(), values;
        coordinate_domain=AngularCoordinates(),
        sampling=(pixel_scale_rad, pixel_scale_rad),
        spectral=MonochromaticChannel(T(wavelength_m)),
        normalization=PhotonRateNormalization(),
        spatial_measure=CellIntegratedMeasure(),
        coherence=IncoherentIntensityAddition())
    return IntensityMap(metadata, values)
end

function photon_rate_map(
    model::ShackHartmannOptics,
    input::Union{PupilFunction,ElectricField},
    values::AbstractMatrix,
)
    return _shack_hartmann_rate_map(model, input, values)
end

function photon_rate_map(model::ShackHartmannOptics,
    input::Union{PupilFunction,ElectricField}, source=nothing)
    resolved_model = source === nothing ? model :
        _sh_optics_with_source(model, source)
    sampling = _sh_microlens_sampling_configuration(resolved_model,
        input.metadata.dimensions[1],
        _sh_pupil_diameter(input.metadata),
        _sh_front_end_wavelength(resolved_model, input))
    propagation = microlens_propagation_workspace(resolved_model.propagation)
    n = n_lenslets(resolved_model) * sampling.spot_samples_per_axis
    values = similar(
        _sh_input_storage(input),
        eltype(propagation.intensity),
        n,
        n,
    )
    fill!(values, zero(eltype(values)))
    return _shack_hartmann_rate_map(resolved_model, input, values)
end


@inline _sh_input_storage(input::PupilFunction) = input.opd
@inline _sh_input_storage(input::ElectricField) = input.values
@inline _sh_input_numeric_type(input::PupilFunction) = eltype(input.opd)
@inline _sh_input_numeric_type(input::ElectricField) =
    typeof(real(zero(eltype(input.values))))
