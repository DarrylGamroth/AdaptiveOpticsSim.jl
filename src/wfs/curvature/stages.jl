#
# Prepared Curvature WFS stages
#

"""Fixed optical configuration for propagating a Curvature input to its defocus planes."""
struct CurvatureOpticsPlan{P,S,C,M} <: AbstractWFSOpticsPlan
    propagation::P
    source::S
    pupil_coefficients::C
    defocus_masks::M

    function CurvatureOpticsPlan(
        ::_WFSOpticsToken, propagation::P, source::S, pupil_coefficients::C,
        defocus_masks::M) where {P, S, C, M}
        return new{P,S,C,M}(propagation, source, pupil_coefficients, defocus_masks)
    end
end

"""Prepared Curvature propagation with its bound input and defocused optical products."""
struct PreparedCurvatureOptics{P,F,W,I,O,R,B,D}
    plan::P
    front_end::F
    workspace::W
    input::I
    output::O
    workspace_binding::R
    backend::B
    device::D

    function PreparedCurvatureOptics(
        ::_WFSOpticsToken, plan::P, front_end::F, workspace::W, input::I, output::O,
        workspace_binding::R, backend::B,
        device::D) where {P<:CurvatureOpticsPlan, F, W, I, O, R, B, D}
        return new{P,F,W,I,O,R,B,D}(plan, front_end, workspace, input, output,
            workspace_binding, backend, device)
    end
end

@inline wfs_optics_plan(prepared::PreparedCurvatureOptics) = prepared.plan
@inline wfs_optical_products(prepared::PreparedCurvatureOptics) =
    prepared.output

@inline modulated_wfs_propagation_storage(
    front_end::CurvatureOpticalFrontEnd) =
    curvature_propagation_workspace(front_end).field_stack

@inline function _curvature_propagation_workspace_binding(workspace)
    return (workspace.phasor, workspace.field_stack,
        workspace.intensity_stack, workspace.cropped_plus,
        workspace.cropped_minus, workspace.frame_plus,
        workspace.frame_minus, workspace.fft_stack_plan)
end

@inline _curvature_input_storages(input::PupilFunction) =
    (input.amplitude, input.opd, input.support)
@inline _curvature_input_storages(input::ElectricField) = (input.values,)

function _require_curvature_optics_aliases(input, output, workspace, masks)
    storages = (_curvature_input_storages(input)...,
        output[1].values, output[2].values, masks,
        _curvature_propagation_workspace_binding(workspace)...)
    _wfs_any_alias(storages) && throw(WFSPreparationError(
        :wfs_optics, :aliasing,
        "Curvature input, branch products, and propagation workspace must not alias"))
    return nothing
end

"""
    CurvaturePackedAcquisition(detector; readout_model, source)

Declare a single-detector mapping for the two Curvature branch rate planes.
The detector is the sole owner that applies exposure duration.
"""
struct CurvaturePackedAcquisition{D,R,S}
    detector::D
    readout_model::R
    source::S
end

@inline _curvature_detector_exposure_duration(detector::Detector) =
    detector.params.exposure_duration
@inline _curvature_detector_exposure_duration(
    detector::AbstractCountingDetector) =
    counting_exposure_duration(detector)
@inline _curvature_detector_exposure_duration(detector::LinearAPDDetector) =
    detector.params.exposure_duration

function CurvaturePackedAcquisition(detector::AbstractDetector;
    readout_model::AbstractCurvatureReadoutModel=CurvatureFrameReadout(),
    source=nothing)
    return CurvaturePackedAcquisition{typeof(detector),
        typeof(readout_model),typeof(source)}(detector, readout_model, source)
end

struct PreparedCurvaturePackedFrameAcquisition{M,I,O,R,P,T}
    model::M
    optical_products::I
    observation::O
    packed_rate::R
    detector_acquisition::P
    detector_exposure_duration::T
end

struct PreparedCurvaturePackedChannelAcquisition{M,I,O,C,A,F,S,T,B}
    model::M
    optical_products::I
    observation::O
    channels::C
    detector_input::A
    detector_output::F
    source_throughput::S
    detector_exposure_duration::T
    detector_binding::B
end

@inline _curvature_channel_detector_binding(
    detector::AbstractCountingDetector) =
    _counting_wfs_detector_binding(detector)

@inline function _curvature_channel_detector_binding(
    detector::LinearAPDDetector)
    return (noise_buffer=detector.workspace.noise_buffer,)
end

@inline _require_curvature_channel_detector_binding(
    detector::AbstractCountingDetector, binding::NamedTuple) =
    _require_counting_wfs_detector_binding(detector, binding)

@inline function _require_curvature_channel_detector_binding(
    detector::LinearAPDDetector, binding::NamedTuple)
    detector.workspace.noise_buffer === binding.noise_buffer || throw(
        WFSPreparationError(:acquisition, :prepared_binding,
            "packed Curvature linear-APD workspace changed after preparation"))
    return nothing
end

function CurvatureOpticalFrontEnd(sensor::CurvatureWFS, source=nothing)
    front_end = sensor.front_end
    return CurvatureOpticalFrontEnd(front_end.defocus_pair,
        front_end.propagation, source)
end

@inline function curvature_branch_dimensions(
    front_end::CurvatureOpticalFrontEnd)
    plan = curvature_propagation_plan(front_end.propagation)
    side = plan.pupil_samples * plan.readout_pixels_per_sample
    return (side, side)
end

function _require_curvature_front_end_source(
    front_end::CurvatureOpticalFrontEnd, ::PupilFunction)
    source = front_end.source
    source === nothing && throw(WFSPreparationError(:wfs_optics,
        :radiometry, "Curvature WFS optics require a source for PupilFunction input"))
    require_leaf_source(source, "prepared Curvature optics")
    return source
end

function _require_curvature_front_end_source(
    front_end::CurvatureOpticalFrontEnd, ::ElectricField)
    front_end.source === nothing || throw(WFSPreparationError(
        :wfs_optics, :radiometry,
        "photon-rate ElectricField input must not also supply a Curvature source"))
    return nothing
end

@inline _curvature_front_end_wavelength(front_end::CurvatureOpticalFrontEnd,
    input::PupilFunction) = modulated_input_wavelength(input,
        front_end.source)
@inline _curvature_front_end_wavelength(::CurvatureOpticalFrontEnd,
    input::ElectricField) = modulated_input_wavelength(input)

function _require_curvature_input_geometry(
    front_end::CurvatureOpticalFrontEnd, input::PupilFunction)
    plan = curvature_propagation_plan(front_end.propagation)
    input.metadata.dimensions == (plan.pupil_resolution,
        plan.pupil_resolution) || throw(WFSPreparationError(
        :wfs_optics, :shape,
        "Curvature pupil input dimensions differ from the prepared relay"))
    return nothing
end

function _require_curvature_input_geometry(
    front_end::CurvatureOpticalFrontEnd, input::ElectricField)
    workspace = curvature_propagation_workspace(front_end)
    input.metadata.dimensions == size(workspace.phasor) || throw(
        WFSPreparationError(:wfs_optics, :shape,
            "Curvature ElectricField dimensions differ from the prepared diffraction grid"))
    return nothing
end

@inline _require_curvature_rate_coordinates(
    ::NormalizedPupilCoordinates, ::AbstractString) = nothing

function _require_curvature_rate_coordinates(
    ::AbstractPlaneCoordinateDomain, label::AbstractString)
    throw(WFSPreparationError(:wfs_optics, :plane_metadata,
        "$label must use normalized pupil coordinates"))
end

@inline _require_curvature_rate_measure(
    ::CellIntegratedMeasure, ::AbstractString) = nothing

function _require_curvature_rate_measure(
    ::AbstractSpatialMeasure, label::AbstractString)
    throw(WFSPreparationError(:wfs_optics, :radiometry,
        "$label must carry cell-integrated photon rate"))
end

function _require_curvature_rate_wavelength(channel::MonochromaticChannel,
    wavelength_m, label::AbstractString)
    channel.wavelength_m == wavelength_m || throw(
        WFSPreparationError(:wfs_optics, :plane_metadata,
            "$label wavelength differs from its input"))
    return nothing
end

function _require_curvature_rate_wavelength(
    ::AbstractSpectralCoordinate, ::Any, label::AbstractString)
    throw(WFSPreparationError(:wfs_optics, :plane_metadata,
        "$label wavelength differs from its input"))
end

function _require_curvature_rate_product(product::IntensityMap,
    expected_dimensions, wavelength_m, label::AbstractString)
    validate_wfs_optical_products(product)
    _require_curvature_rate_coordinates(product.metadata.coordinate_domain,
        label)
    _require_curvature_rate_measure(product.metadata.spatial_measure, label)
    size(product.values) == expected_dimensions || throw(
        WFSPreparationError(:wfs_optics, :shape,
            "$label has the wrong prepared dimensions"))
    _require_curvature_rate_wavelength(product.metadata.spectral,
        wavelength_m, label)
    return product
end

_curvature_pupil_coefficients(input::PupilFunction, source, T) =
    Optics._pupil_field_coefficients(input, source, T)
_curvature_pupil_coefficients(::ElectricField, ::Nothing, T) = nothing

function prepare_wfs_optics(front_end::CurvatureOpticalFrontEnd,
    input::Union{PupilFunction,ElectricField},
    output::Tuple{<:IntensityMap,<:IntensityMap})
    require_modulated_wfs_input(input)
    _require_curvature_front_end_source(front_end, input)
    _require_curvature_input_geometry(front_end, input)
    wavelength_m = _curvature_front_end_wavelength(front_end, input)
    dimensions = curvature_branch_dimensions(front_end)
    _require_curvature_rate_product(output[1], dimensions, wavelength_m,
        "positive-defocus Curvature product")
    _require_curvature_rate_product(output[2], dimensions, wavelength_m,
        "negative-defocus Curvature product")
    output[1].values === output[2].values && throw(WFSPreparationError(
        :wfs_optics, :prepared_binding,
        "Curvature branch products require distinct storage"))
    require_modulated_wfs_domains(front_end, input, output[1])
    require_modulated_wfs_domains(front_end, input, output[2])
    workspace = curvature_propagation_workspace(front_end)
    T = eltype(workspace.intensity_stack)
    output[1].metadata.numeric_type === T &&
        output[2].metadata.numeric_type === T || throw(
        WFSPreparationError(:wfs_optics, :numeric_type,
            "Curvature output precision differs from prepared propagation"))
    propagation_plan = curvature_propagation_plan(front_end.propagation)
    coefficients = _curvature_pupil_coefficients(input, front_end.source, T)
    masks = _curvature_defocus_masks(front_end.propagation, wavelength_m)
    _require_curvature_optics_aliases(input, output, workspace, masks)
    plan = CurvatureOpticsPlan(_WFSOpticsToken(), propagation_plan, front_end.source,
        coefficients, masks)
    return PreparedCurvatureOptics(_WFSOpticsToken(), plan, front_end, workspace,
        input, output, _curvature_propagation_workspace_binding(workspace),
        input.metadata.backend, input.metadata.device)
end

function photon_rate_maps(sensor::CurvatureWFS,
    input::Union{PupilFunction,ElectricField}, source=nothing)
    return photon_rate_maps(CurvatureOpticalFrontEnd(sensor, source),
        input)
end

function photon_rate_maps(front_end::CurvatureOpticalFrontEnd,
    input::Union{PupilFunction,ElectricField})
    wavelength_m = _curvature_front_end_wavelength(front_end, input)
    dimensions = curvature_branch_dimensions(front_end)
    plan = curvature_propagation_plan(front_end.propagation)
    workspace = curvature_propagation_workspace(front_end)
    T = eltype(workspace.intensity_stack)
    sampling_value = T(plan.readout_crop_resolution /
        (plan.pupil_resolution * dimensions[1]))
    function branch_map()
        values = similar(_modulated_input_storage(input), T, dimensions...)
        fill!(values, zero(T))
        metadata = OpticalPlaneMetadata(DetectorPlane(), values;
            coordinate_domain=NormalizedPupilCoordinates(),
            sampling=(sampling_value, sampling_value),
            spectral=MonochromaticChannel(wavelength_m),
            normalization=PhotonRateNormalization(),
            spatial_measure=CellIntegratedMeasure(),
            coherence=IncoherentIntensityAddition())
        return IntensityMap(metadata, values)
    end
    return (branch_map(), branch_map())
end

function _require_curvature_optical_binding(
    prepared::PreparedCurvatureOptics, input, output)
    input === prepared.input && output === prepared.output || throw(
        WFSPreparationError(:wfs_optics, :prepared_binding,
            "Curvature optical products do not match their prepared plan"))
    workspace = prepared.workspace
    prepared.backend === input.metadata.backend &&
        prepared.device == input.metadata.device || throw(
        WFSPreparationError(:wfs_optics, :prepared_binding,
            "Curvature optical input target changed after preparation"))
    prepared.plan.propagation === curvature_propagation_plan(
        prepared.front_end.propagation) &&
        prepared.front_end.defocus_pair ===
            prepared.plan.propagation.defocus_pair &&
        prepared.front_end.source === prepared.plan.source &&
        workspace === curvature_propagation_workspace(prepared.front_end) &&
        _curvature_propagation_workspace_binding(workspace) ===
            prepared.workspace_binding || throw(
        WFSPreparationError(:wfs_optics, :prepared_binding,
            "Curvature propagation storage changed after preparation"))
    return nothing
end

@inline validate_wfs_optics_binding(
    output::Tuple{<:IntensityMap,<:IntensityMap}, input,
    plan::PreparedCurvatureOptics) =
    _require_curvature_optical_binding(plan, input, output)

function _form_curvature_branch_fields!(::ScalarCPUStyle,
    workspace, input::PupilFunction, plan::CurvatureOpticsPlan)
    coefficients = plan.pupil_coefficients
    n = plan.propagation.pupil_resolution
    pad = size(workspace.field_stack, 1)
    ox = div(pad - n, 2)
    oy = div(pad - n, 2)
    fill!(workspace.field_stack, zero(eltype(workspace.field_stack)))
    @inbounds for y in 1:n, x in 1:n
        value = Optics._pupil_field_sample(input.amplitude[x, y], input.opd[x, y],
            coefficients.amplitude_scale, coefficients.opd_to_cycles)
        xx = ox + x
        yy = oy + y
        common = value * workspace.phasor[xx, yy]
        workspace.field_stack[xx, yy, 1] = common *
            plan.defocus_masks[xx, yy, 1]
        workspace.field_stack[xx, yy, 2] = common *
            plan.defocus_masks[xx, yy, 2]
    end
    return workspace.field_stack
end

function _form_curvature_branch_fields!(style::AcceleratorStyle,
    workspace, input::PupilFunction, plan::CurvatureOpticsPlan)
    coefficients = plan.pupil_coefficients
    n = plan.propagation.pupil_resolution
    pad = size(workspace.field_stack, 1)
    ox = div(pad - n, 2)
    oy = div(pad - n, 2)
    launch_kernel!(style, curvature_branch_field_stack_kernel!,
        workspace.field_stack, input.amplitude, input.opd,
        plan.defocus_masks, workspace.phasor, coefficients.amplitude_scale,
        coefficients.opd_to_cycles, ox, oy, n, pad;
        ndrange=size(workspace.field_stack))
    return workspace.field_stack
end

function _form_curvature_branch_fields!(style::AbstractExecutionStyle,
    workspace, input::ElectricField, plan::CurvatureOpticsPlan)
    return _form_curvature_field_input!(style, workspace, input, plan.defocus_masks)
end

function _form_curvature_field_input!(::ScalarCPUStyle, workspace,
    input::ElectricField, masks)
    pad = size(workspace.field_stack, 1)
    @inbounds for branch in axes(workspace.field_stack, 3), y in 1:pad,
            x in 1:pad
        workspace.field_stack[x, y, branch] = input.values[x, y] *
            masks[x, y, branch] *
            workspace.phasor[x, y]
    end
    return workspace.field_stack
end

function _form_curvature_field_input!(style::AcceleratorStyle,
    workspace, input::ElectricField, masks)
    phase = begin_kernel_phase(style)
    queue_kernel!(phase, curvature_branch_field_from_input_kernel!,
        workspace.field_stack, input.values, masks,
        workspace.phasor, size(workspace.field_stack, 1),
        size(workspace.field_stack, 3);
        ndrange=size(workspace.field_stack))
    finish_kernel_phase!(phase)
    return workspace.field_stack
end

function _sample_curvature_rate_planes!(::ScalarCPUStyle, output,
    front_end::CurvatureOpticalFrontEnd)
    plan = curvature_propagation_plan(front_end.propagation)
    workspace = curvature_propagation_workspace(front_end)
    crop_n = plan.readout_crop_resolution
    pad = size(workspace.intensity_stack, 1)
    ox = div(pad - crop_n, 2)
    oy = div(pad - crop_n, 2)
    factor = div(crop_n, size(output[1].values, 1))
    copyto!(workspace.cropped_plus,
        @view(workspace.intensity_stack[
            ox+1:ox+crop_n, oy+1:oy+crop_n, 1]))
    copyto!(workspace.cropped_minus,
        @view(workspace.intensity_stack[
            ox+1:ox+crop_n, oy+1:oy+crop_n, 2]))
    bin2d!(output[1].values, workspace.cropped_plus, factor)
    bin2d!(output[2].values, workspace.cropped_minus, factor)
    response = plan.branch_response
    @. output[1].values = response.plus_throughput * output[1].values +
        response.plus_background
    @. output[2].values = response.minus_throughput * output[2].values +
        response.minus_background
    return output
end

function _sample_curvature_rate_planes!(style::AcceleratorStyle, output,
    front_end::CurvatureOpticalFrontEnd)
    plan = curvature_propagation_plan(front_end.propagation)
    workspace = curvature_propagation_workspace(front_end)
    crop_n = plan.readout_crop_resolution
    pad = size(workspace.intensity_stack, 1)
    ox = div(pad - crop_n, 2)
    oy = div(pad - crop_n, 2)
    factor = div(crop_n, size(output[1].values, 1))
    response = plan.branch_response
    phase = begin_kernel_phase(style)
    queue_kernel!(phase, curvature_sample_branch_kernel!,
        output[1].values, workspace.intensity_stack, ox, oy, factor, 1,
        response.plus_throughput, response.plus_background,
        size(output[1].values, 1), size(output[1].values, 2);
        ndrange=size(output[1].values))
    queue_kernel!(phase, curvature_sample_branch_kernel!,
        output[2].values, workspace.intensity_stack, ox, oy, factor, 2,
        response.minus_throughput, response.minus_background,
        size(output[2].values, 1), size(output[2].values, 2);
        ndrange=size(output[2].values))
    finish_kernel_phase!(phase)
    return output
end

function form_wfs_optical_products!(
    output::Tuple{<:IntensityMap,<:IntensityMap},
    input::Union{PupilFunction,ElectricField},
    plan::PreparedCurvatureOptics)
    validate_wfs_optics_binding(output, input, plan)
    style = execution_style(output[1].values)
    workspace = plan.workspace
    _form_curvature_branch_fields!(style, workspace, input, plan.plan)
    fraunhofer_intensity_stack!(workspace.intensity_stack,
        workspace.field_stack, workspace.fft_stack_plan)
    _sample_curvature_rate_planes!(style, output, plan.front_end)
    return output
end

function _require_curvature_branch_compatibility(products)
    plus = products[1].metadata
    minus = products[2].metadata
    plus.dimensions == minus.dimensions || throw(WFSPreparationError(
        :acquisition, :shape,
        "packed Curvature branches require identical dimensions"))
    typeof(plus.kind) === typeof(minus.kind) &&
        typeof(plus.coordinate_domain) === typeof(minus.coordinate_domain) &&
        plus.sampling == minus.sampling && plus.origin == minus.origin &&
        plus.centering == minus.centering &&
        plus.orientation == minus.orientation &&
        plus.spectral == minus.spectral || throw(WFSPreparationError(
        :acquisition, :plane_metadata,
        "packed Curvature branches require compatible plane geometry"))
    typeof(plus.normalization) === typeof(minus.normalization) &&
        typeof(plus.spatial_measure) === typeof(minus.spatial_measure) &&
        typeof(plus.coherence) === typeof(minus.coherence) || throw(
        WFSPreparationError(:acquisition, :radiometry,
            "packed Curvature branches require compatible radiometry"))
    plus.numeric_type === minus.numeric_type || throw(WFSPreparationError(
        :acquisition, :numeric_type,
        "packed Curvature branches require identical numeric types"))
    typeof(plus.backend) === typeof(minus.backend) || throw(
        WFSPreparationError(:acquisition, :backend,
            "packed Curvature branches occupy different backends"))
    plus.device == minus.device || throw(WFSPreparationError(:acquisition,
        :device, "packed Curvature branches occupy different devices"))
    products[1].values === products[2].values && throw(
        WFSPreparationError(:acquisition, :prepared_binding,
            "packed Curvature branches require distinct storage"))
    return nothing
end

function _curvature_packed_rate_map(products)
    plus = products[1]
    n, m = size(plus.values)
    T = eltype(plus.values)
    values = similar(plus.values, T, 2 * n, m)
    fill!(values, zero(T))
    metadata = plus.metadata
    packed_metadata = OpticalPlaneMetadata(DetectorPlane(), values;
        coordinate_domain=metadata.coordinate_domain,
        sampling=metadata.sampling,
        orientation=metadata.orientation,
        spectral=metadata.spectral,
        normalization=metadata.normalization,
        spatial_measure=metadata.spatial_measure,
        coherence=metadata.coherence)
    return IntensityMap(packed_metadata, values)
end

@inline _require_curvature_channel_measure(::CellIntegratedMeasure) = nothing

function _require_curvature_channel_measure(::AbstractSpatialMeasure)
    throw(WFSPreparationError(:acquisition, :radiometry,
        "packed Curvature channel inputs must carry cell-integrated photon rate"))
end

function prepare_wfs_acquisition(
    model::CurvaturePackedAcquisition{<:Detector,<:CurvatureFrameReadout},
    optical_products::Tuple{<:IntensityMap,<:IntensityMap},
    observation::WFSObservation)
    validate_wfs_optical_products(optical_products)
    validate_wfs_observation(observation)
    _require_curvature_branch_compatibility(optical_products)
    duration = _curvature_detector_exposure_duration(model.detector)
    isequal(observation.metadata.layout, :curvature_branch_regions) ||
        throw(WFSPreparationError(:acquisition, :detector_mapping,
            "packed frame Curvature observation requires :curvature_branch_regions layout"))
    packed_rate = _curvature_packed_rate_map(optical_products)
    detector_acquisition = prepare_wfs_acquisition(model.detector, packed_rate,
        observation; source=model.source)
    return PreparedCurvaturePackedFrameAcquisition(model,
        optical_products, observation, packed_rate, detector_acquisition,
        duration)
end

function prepare_wfs_acquisition(
    model::CurvaturePackedAcquisition{
        <:AbstractCountingDetector,<:CurvatureChannelReadout},
    optical_products::Tuple{<:IntensityMap,<:IntensityMap},
    observation::WFSObservation)
    validate_wfs_optical_products(optical_products)
    validate_wfs_observation(observation)
    _require_curvature_branch_compatibility(optical_products)
    duration = _curvature_detector_exposure_duration(model.detector)
    _require_curvature_channel_measure(
        optical_products[1].metadata.spatial_measure)
    isequal(observation.metadata.layout, :curvature_branch_channels) ||
        throw(WFSPreparationError(:acquisition, :detector_mapping,
            "packed counting Curvature observation requires :curvature_branch_channels layout"))
    n, m = size(optical_products[1].values)
    n == m || throw(WFSPreparationError(:acquisition, :shape,
        "packed counting Curvature branches must be square"))
    T = eltype(optical_products[1].values)
    channels = similar(optical_products[1].values, T, 2, n * n)
    fill!(channels, zero(T))
    detector = model.detector
    _require_counting_wfs_source(detector, model.source)
    _require_counting_wfs_spectral_match(optical_products[1].metadata,
        model.source)
    eltype(channels) === eltype(counting_array(detector)) || throw(
        WFSPreparationError(:acquisition, :numeric_type,
            "counting detector and packed Curvature precision differ"))
    typeof(backend(detector)) === typeof(backend(channels)) || throw(
        WFSPreparationError(:acquisition, :backend,
            "counting detector and packed Curvature channels use different backends"))
    compute_device(counting_array(detector)) == compute_device(channels) ||
        throw(WFSPreparationError(:acquisition, :device,
            "counting detector and packed Curvature channels occupy different devices"))
    ensure_buffers!(detector, size(channels))
    output = output_frame(detector)
    size(observation.storage) == size(output) || throw(WFSPreparationError(
        :acquisition, :shape,
        "packed counting Curvature observation must match detector output"))
    observation.metadata.numeric_type === eltype(output) || throw(
        WFSPreparationError(:acquisition, :numeric_type,
            "packed counting Curvature observation type must match detector output"))
    typeof(backend(observation.storage)) === typeof(backend(detector)) ||
        throw(WFSPreparationError(:acquisition, :backend,
            "packed counting Curvature observation and detector backends differ"))
    compute_device(observation.storage) == compute_device(output) || throw(
        WFSPreparationError(:acquisition, :device,
            "packed counting Curvature observation and detector output occupy different devices"))
    source_throughput = model.source === nothing ? one(T) :
        counting_source_throughput(detector, model.source, T)
    return PreparedCurvaturePackedChannelAcquisition(model,
        optical_products, observation, channels, counting_array(detector),
        output, source_throughput, duration,
        _curvature_channel_detector_binding(detector))
end

function prepare_wfs_acquisition(
    model::CurvaturePackedAcquisition{
        <:LinearAPDDetector,<:CurvatureChannelReadout},
    optical_products::Tuple{<:IntensityMap,<:IntensityMap},
    observation::WFSObservation)
    validate_wfs_optical_products(optical_products)
    validate_wfs_observation(observation)
    _require_curvature_branch_compatibility(optical_products)
    duration = _curvature_detector_exposure_duration(model.detector)
    _require_curvature_channel_measure(
        optical_products[1].metadata.spatial_measure)
    isequal(observation.metadata.layout, :curvature_branch_channels) ||
        throw(WFSPreparationError(:acquisition, :detector_mapping,
            "packed channel Curvature observation requires :curvature_branch_channels layout"))
    n, m = size(optical_products[1].values)
    n == m || throw(WFSPreparationError(:acquisition, :shape,
        "packed channel Curvature branches must be square"))
    detector = model.detector
    detector_input = channel_output(detector)
    length(detector_input) == 2 * n * n || throw(WFSPreparationError(
        :acquisition, :shape,
        "linear-APD channel bank must contain exactly two channels per Curvature sample"))
    T = eltype(optical_products[1].values)
    T === eltype(detector_input) || throw(WFSPreparationError(
        :acquisition, :numeric_type,
        "linear-APD detector and packed Curvature precision differ"))
    typeof(backend(detector)) === typeof(backend(optical_products[1].values)) ||
        throw(WFSPreparationError(:acquisition, :backend,
            "linear-APD detector and packed Curvature channels use different backends"))
    compute_device(detector_input) ==
        compute_device(optical_products[1].values) || throw(
        WFSPreparationError(:acquisition, :device,
            "linear-APD detector and packed Curvature channels occupy different devices"))
    channels = reshape(detector_input, 2, n * n)
    size(observation.storage) == size(channels) || throw(
        WFSPreparationError(:acquisition, :shape,
            "packed channel Curvature observation must match the linear-APD channel layout"))
    observation.metadata.numeric_type === eltype(detector_input) || throw(
        WFSPreparationError(:acquisition, :numeric_type,
            "packed channel Curvature observation type must match linear-APD output"))
    typeof(backend(observation.storage)) === typeof(backend(detector)) ||
        throw(WFSPreparationError(:acquisition, :backend,
            "packed channel Curvature observation and linear-APD detector backends differ"))
    compute_device(observation.storage) == compute_device(detector_input) ||
        throw(WFSPreparationError(:acquisition, :device,
            "packed channel Curvature observation and linear-APD output occupy different devices"))
    return PreparedCurvaturePackedChannelAcquisition(model,
        optical_products, observation, channels, detector_input,
        detector_input, nothing, duration,
        _curvature_channel_detector_binding(detector))
end

function prepare_wfs_acquisition(model::CurvaturePackedAcquisition,
    optical_products::Tuple{<:IntensityMap,<:IntensityMap},
    observation::WFSObservation)
    throw(WFSPreparationError(:acquisition, :detector_mapping,
        "CurvatureFrameReadout requires a frame Detector and CurvatureChannelReadout requires a linear-mode APD channel bank or counting detector"))
end

function _pack_curvature_regions!(::ScalarCPUStyle, packed, plus, minus)
    n = size(plus, 1)
    @views copyto!(packed[1:n, :], plus)
    @views copyto!(packed[n+1:2*n, :], minus)
    return packed
end

function _pack_curvature_regions!(style::AcceleratorStyle, packed, plus,
    minus)
    launch_kernel!(style, curvature_frame_pack_kernel!, packed, plus,
        minus, size(plus, 1); ndrange=size(plus))
    return packed
end

function _pack_curvature_channels!(::ScalarCPUStyle, channels, plus,
    minus)
    n = size(plus, 1)
    @inbounds for i in 1:n, j in 1:n
        index = (i - 1) * n + j
        channels[1, index] = plus[i, j]
        channels[2, index] = minus[i, j]
    end
    return channels
end

function _pack_curvature_channels!(style::AcceleratorStyle, channels,
    plus, minus)
    launch_kernel!(style, curvature_channel_pack_kernel!, channels, plus,
        minus, size(plus, 1); ndrange=size(plus))
    return channels
end

function acquire_wfs_observation!(observation::WFSObservation,
    optical_products::Tuple{<:IntensityMap,<:IntensityMap},
    plan::PreparedCurvaturePackedFrameAcquisition, rng::AbstractRNG)
    validate_wfs_acquisition_binding(observation, optical_products, plan)
    _pack_curvature_regions!(execution_style(plan.packed_rate.values),
        plan.packed_rate.values, optical_products[1].values,
        optical_products[2].values)
    acquire_wfs_observation!(observation, plan.packed_rate,
        plan.detector_acquisition, rng)
    return observation
end

function validate_wfs_acquisition_binding(observation::WFSObservation,
    optical_products::Tuple{<:IntensityMap,<:IntensityMap},
    plan::PreparedCurvaturePackedFrameAcquisition)
    observation === plan.observation &&
        optical_products === plan.optical_products || throw(
        WFSPreparationError(:acquisition, :prepared_binding,
            "packed Curvature frame storage does not match its plan"))
    _curvature_detector_exposure_duration(plan.model.detector) ==
        plan.detector_exposure_duration || throw(WFSPreparationError(:acquisition,
        :prepared_binding,
        "packed Curvature detector exposure duration changed after preparation"))
    validate_wfs_acquisition_binding(observation, plan.packed_rate,
        plan.detector_acquisition)
    return nothing
end

function acquire_wfs_observation!(observation::WFSObservation,
    optical_products::Tuple{<:IntensityMap,<:IntensityMap},
    plan::PreparedCurvaturePackedChannelAcquisition, rng::AbstractRNG)
    validate_wfs_acquisition_binding(observation, optical_products, plan)
    detector = plan.model.detector
    _pack_curvature_channels!(execution_style(plan.channels), plan.channels,
        optical_products[1].values, optical_products[2].values)
    frame = _capture_curvature_channel_detector!(detector, plan, rng)
    copyto!(observation.storage, frame)
    return observation
end

function _capture_curvature_channel_detector!(detector::AbstractCountingDetector,
    plan::PreparedCurvaturePackedChannelAcquisition, rng::AbstractRNG)
    return _capture_prevalidated_counting!(detector, plan.channels,
        plan.source_throughput, rng)
end

function _capture_curvature_channel_detector!(detector::LinearAPDDetector,
    plan::PreparedCurvaturePackedChannelAcquisition, rng::AbstractRNG)
    return capture!(detector, plan.detector_input, rng)
end

function validate_wfs_acquisition_binding(observation::WFSObservation,
    optical_products::Tuple{<:IntensityMap,<:IntensityMap},
    plan::PreparedCurvaturePackedChannelAcquisition{
        <:CurvaturePackedAcquisition{<:AbstractCountingDetector}})
    observation === plan.observation &&
        optical_products === plan.optical_products || throw(
        WFSPreparationError(:acquisition, :prepared_binding,
            "packed Curvature channel storage does not match its plan"))
    detector = plan.model.detector
    counting_array(detector) === plan.detector_input &&
        output_frame(detector) === plan.detector_output || throw(
        WFSPreparationError(:acquisition, :prepared_binding,
            "packed Curvature counting storage changed after preparation"))
    _require_curvature_channel_detector_binding(
        detector, plan.detector_binding)
    _curvature_detector_exposure_duration(detector) ==
        plan.detector_exposure_duration ||
        throw(WFSPreparationError(:acquisition, :prepared_binding,
            "packed Curvature detector exposure duration changed after preparation"))
    return nothing
end

function validate_wfs_acquisition_binding(observation::WFSObservation,
    optical_products::Tuple{<:IntensityMap,<:IntensityMap},
    plan::PreparedCurvaturePackedChannelAcquisition{
        <:CurvaturePackedAcquisition{<:LinearAPDDetector}})
    observation === plan.observation &&
        optical_products === plan.optical_products || throw(
        WFSPreparationError(:acquisition, :prepared_binding,
            "packed Curvature channel storage does not match its plan"))
    detector = plan.model.detector
    channel_output(detector) === plan.detector_input &&
        plan.detector_input === plan.detector_output || throw(
        WFSPreparationError(:acquisition, :prepared_binding,
            "packed Curvature linear-APD storage changed after preparation"))
    _require_curvature_channel_detector_binding(
        detector, plan.detector_binding)
    _curvature_detector_exposure_duration(detector) ==
        plan.detector_exposure_duration ||
        throw(WFSPreparationError(:acquisition, :prepared_binding,
            "packed Curvature detector exposure duration changed after preparation"))
    return nothing
end
