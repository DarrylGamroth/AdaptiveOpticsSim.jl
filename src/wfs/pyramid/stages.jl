#
# Prepared Pyramid WFS stages
#

"""
Run-immutable physical and numerical contract for one pyramid detector-plane
photon-arrival-rate map.
"""
struct PyramidOpticsPlan{P,O,S,L<:AbstractPreparedFourPupilLGS,B} <:
        AbstractWFSOpticsPlan
    propagation::P
    operating_modulation::O
    source::S
    lgs_model::L
    propagation_revision::UInt
    rate_binning::B

    function PyramidOpticsPlan(
        ::_WFSOpticsToken, propagation::P, operating_modulation::O, source::S, lgs_model::L,
        propagation_revision::UInt,
        rate_binning::B) where {P, O, S, L<:AbstractPreparedFourPupilLGS, B}
        return new{P,O,S,L,B}(propagation, operating_modulation, source, lgs_model,
            propagation_revision, rate_binning)
    end
end

"""Exact live owner for one prepared pyramid optics execution."""
struct PreparedPyramidOptics{P,F,W,I,O,R,B,D,C}
    plan::P
    front_end::F
    workspace::W
    input::I
    output::O
    workspace_binding::R
    backend::B
    device::D
    workers::C

    function PreparedPyramidOptics(
        ::_WFSOpticsToken, plan::P, front_end::F, workspace::W, input::I, output::O,
        workspace_binding::R, backend::B, device::D,
        workers::C) where {P<:PyramidOpticsPlan, F, W, I, O, R, B, D, C}
        return new{P,F,W,I,O,R,B,D,C}(plan, front_end, workspace, input, output,
            workspace_binding, backend, device, workers)
    end
end

"""Run-immutable contract for one fixed Pyramid optics-product bundle."""
struct PyramidOpticsBundlePlan{P<:Tuple} <: AbstractWFSOpticsPlan
    plans::P

    function PyramidOpticsBundlePlan(
        ::_WFSOpticsToken, plans::P) where {P<:Tuple}
        return new{P}(plans)
    end
end

"""Exact live owner for one prepared Pyramid optics-product bundle."""
struct PreparedPyramidOpticsBundle{P,C<:Tuple,I,O}
    plan::P
    components::C
    input::I
    output::O

    function PreparedPyramidOpticsBundle(
        ::_WFSOpticsToken, plan::P, components::C, input::I,
        output::O) where {P<:PyramidOpticsBundlePlan, C<:Tuple, I, O}
        return new{P,C,I,O}(plan, components, input, output)
    end
end

@inline wfs_optics_plan(prepared::PreparedPyramidOptics) = prepared.plan
@inline wfs_optical_products(prepared::PreparedPyramidOptics) =
    prepared.output
@inline wfs_optics_plan(prepared::PreparedPyramidOpticsBundle) = prepared.plan
@inline wfs_optical_products(prepared::PreparedPyramidOpticsBundle) =
    prepared.output

@inline modulated_wfs_propagation_storage(
    front_end::PyramidOpticalFrontEnd) =
    pyramid_propagation_workspace(front_end).intensity

@inline _pyramid_modulation_batch_workspace_binding(
    ::NoPyramidModulationBatchWorkspace) = ()

@inline _pyramid_modulation_fft_workspace_binding(
    ::NoPyramidModulationFFTWorkspace) = ()

@inline function _pyramid_modulation_fft_workspace_binding(
    workspace::PyramidTransposeFFTWorkspace)
    return (workspace.field_stack, workspace.fft_plan, workspace.bfft_plan,
        workspace.forward_input, workspace.padding)
end

@inline function _pyramid_modulation_batch_workspace_binding(
    batch::PyramidModulationBatchWorkspace)
    return (batch.field_stack, batch.pupil_phase, batch.operating_weights, batch.fft_plan,
        batch.bfft_plan, batch.batch_size,
        _pyramid_modulation_fft_workspace_binding(batch.fft_workspace))
end

@inline function _pyramid_propagation_workspace_binding(ws::PyramidRateWorkspace)
    return (ws.points, ws.pyramid_mask, ws.phasor, ws.intensity,
        _pyramid_modulation_batch_workspace_binding(ws.modulation_batch))
end

@inline function _pyramid_propagation_workspace_binding(workspace)
    return (workspace.field, workspace.focal_field, workspace.pupil_field,
        workspace.pyramid_mask, workspace.phasor, workspace.intensity,
        workspace.temp, workspace.scratch, workspace.asterism_stack,
        workspace.fft_plan, workspace.ifft_plan, workspace.column_fft, workspace.elongation_kernel,
        workspace.lgs_kernel_fft,
        _pyramid_modulation_batch_workspace_binding(workspace.modulation_batch))
end

@inline function pyramid_output_sampling_factor(
    front_end::PyramidOpticalFrontEnd, pupil_resolution::Int)
    pupil_resolution % front_end.pupil_samples == 0 ||
        throw(WFSPreparationError(:wfs_optics, :shape,
            "pyramid pupil resolution must be divisible by pupil_samples"))
    return div(pupil_resolution, front_end.pupil_samples) *
        front_end.binning
end

function pyramid_output_dimensions(front_end::PyramidOpticalFrontEnd,
    pupil_resolution::Int)
    factor = pyramid_output_sampling_factor(front_end, pupil_resolution)
    side = size(pyramid_propagation_workspace(front_end).intensity, 1)
    side % factor == 0 || throw(WFSPreparationError(:wfs_optics,
        :shape, "pyramid sampling does not evenly divide the detector plane"))
    output_side = div(side, factor)
    return (output_side, output_side)
end

@inline function _pyramid_front_end_wavelength(
    front_end::PyramidOpticalFrontEnd, input::PupilFunction)
    return modulated_input_wavelength(input, front_end.source)
end

@inline function _pyramid_front_end_wavelength(
    ::PyramidOpticalFrontEnd, input::ElectricField)
    return modulated_input_wavelength(input)
end

function _require_pyramid_source(front_end::PyramidOpticalFrontEnd,
    ::PupilFunction)
    source = front_end.source
    source === nothing && throw(WFSPreparationError(:wfs_optics,
        :radiometry, "pyramid WFS optics require a source for PupilFunction input"))
    return _require_single_pyramid_source(source)
end

@inline _require_single_pyramid_source(source) = source

function _require_single_pyramid_source(source::SpectralSource)
    throw(WFSPreparationError(
        :wfs_optics, :plane_count,
        "spectral pyramid optics require an OpticalProductBundle"))
end

function _require_single_pyramid_source(source::Asterism)
    throw(WFSPreparationError(:wfs_optics,
        :plane_count,
        "asterism pyramid optics require path-local pupil inputs"))
end

function _require_single_pyramid_source(source::ExtendedSource)
    throw(WFSPreparationError(
        :wfs_optics, :plane_count,
        "extended pyramid optics require path-local pupil inputs"))
end

function _require_pyramid_source(front_end::PyramidOpticalFrontEnd,
    ::ElectricField)
    front_end.source === nothing || throw(WFSPreparationError(
        :wfs_optics, :radiometry,
        "photon-rate ElectricField input must not also supply a source"))
    return nothing
end

function prepare_wfs_optics(front_end::PyramidOpticalFrontEnd,
    input::Union{PupilFunction,ElectricField}, output::IntensityMap)
    require_modulated_wfs_input(input)
    _require_pyramid_source(front_end, input)
    resolution = input.metadata.dimensions[1]
    input.metadata.dimensions == (resolution, resolution) ||
        throw(WFSPreparationError(:wfs_optics, :shape,
            "pyramid pupil input must be square"))
    _modulation_resolution(front_end.modulation) == resolution ||
        throw(WFSPreparationError(:wfs_optics, :shape,
            "pyramid modulation was prepared for another pupil resolution"))
    expected = pyramid_output_dimensions(front_end, resolution)
    wavelength_m = _pyramid_front_end_wavelength(front_end, input)
    require_four_pupil_rate_map(output, expected, wavelength_m)
    require_modulated_wfs_domains(front_end, input, output)
    eltype(pyramid_propagation_workspace(front_end).intensity) ===
        output.metadata.numeric_type || throw(WFSPreparationError(
            :wfs_optics, :numeric_type,
            "pyramid output precision differs from prepared propagation"))
    lgs_model = prepare_four_pupil_lgs(front_end.source, input, front_end)
    propagation = front_end.propagation
    propagation_plan = pyramid_propagation_plan(propagation)
    workspace = pyramid_propagation_workspace(propagation)
    binning = _pyramid_rate_binning(workspace.intensity, output.values)
    plan = PyramidOpticsPlan(_WFSOpticsToken(), propagation_plan, front_end.modulation,
        front_end.source, lgs_model, _pyramid_revision(workspace), binning)
    return PreparedPyramidOptics(_WFSOpticsToken(), plan, front_end, workspace,
        input, output, _pyramid_propagation_workspace_binding(workspace),
        input.metadata.backend, input.metadata.device,
        _prepare_pyramid_workers(front_end, input, workspace))
end

function prepare_wfs_optics(front_end::PyramidOpticalFrontEnd,
    input::Union{PupilFunction,ElectricField},
    output::OpticalProductBundle)
    return prepare_pyramid_optical_bundle(front_end, input, output,
        front_end.source)
end

function prepare_pyramid_optical_bundle(front_end::PyramidOpticalFrontEnd,
    input::Union{PupilFunction,ElectricField}, output::OpticalProductBundle,
    source::SpectralSource)
    samples = spectral_bundle(source).samples
    length(output) == length(samples) || throw(WFSPreparationError(
        :wfs_optics, :plane_count,
        "pyramid spectral output count does not match the source"))
    T = eltype(pyramid_propagation_workspace(front_end).intensity)
    plans = ntuple(length(samples)) do index
        sample = samples[index]
        component = FourPupilSpectralComponent(source.source,
            T(sample.wavelength),
            T(photon_irradiance(source)) * T(sample.weight))
        prepare_wfs_optics(
            pyramid_front_end_with_source(front_end, component), input,
            output[index])
    end
    plan = PyramidOpticsBundlePlan(_WFSOpticsToken(), map(wfs_optics_plan, plans))
    return PreparedPyramidOpticsBundle(_WFSOpticsToken(), plan, plans, input, output)
end

function prepare_wfs_optics(front_end::PyramidOpticalFrontEnd,
    inputs::Union{Tuple,AbstractVector}, output::OpticalProductBundle)
    return prepare_pyramid_optical_bundle(front_end, inputs, output,
        front_end.source)
end

function prepare_pyramid_optical_bundle(front_end::PyramidOpticalFrontEnd,
    inputs::Union{Tuple,AbstractVector}, output::OpticalProductBundle,
    source::Union{Asterism,ExtendedSource})
    sources = four_pupil_path_sources(source)
    length(inputs) == length(sources) || throw(WFSPreparationError(
        :wfs_optics, :plane_count,
        "pyramid path-local pupil count does not match the source count"))
    length(output) == length(sources) || throw(WFSPreparationError(
        :wfs_optics, :plane_count,
        "pyramid path-local output count does not match the source count"))
    isempty(sources) && throw(WFSPreparationError(:wfs_optics,
        :plane_count, "pyramid path-local source collection is empty"))
    plans = ntuple(length(sources)) do index
        prepare_wfs_optics(
            pyramid_front_end_with_source(front_end, sources[index]),
            inputs[index], output[index])
    end
    plan = PyramidOpticsBundlePlan(_WFSOpticsToken(), map(wfs_optics_plan, plans))
    return PreparedPyramidOpticsBundle(_WFSOpticsToken(), plan, plans, inputs, output)
end

function prepare_pyramid_optical_bundle(front_end, input, output, source)
    throw(WFSPreparationError(
        :wfs_optics, :plane_count,
        "pyramid product bundles require a spectral or path-expanded source"))
end

function _pyramid_native_rate!(front_end::PyramidOpticalFrontEnd, input::PupilFunction,
    launch::L, execute_fft!::F) where {L,F}
    out = pyramid_propagation_workspace(front_end).intensity
    amplitude_scale, cycles = _pupil_scales(input, front_end.source, eltype(out))
    return _pyramid_pupil_intensity!(out, front_end, input, front_end.modulation,
        amplitude_scale, cycles, launch, execute_fft!)
end

function _pyramid_native_rate!(front_end::PyramidOpticalFrontEnd, input::ElectricField,
    launch::L, execute_fft!::F) where {L,F}
    propagation = pyramid_propagation_workspace(front_end)
    out = propagation.intensity
    resolution = size(input.values, 1)
    if _pyramid_has_batches(propagation.modulation_batch)
        return _pyramid_modulation_batches!(out, front_end, input.values, resolution,
            launch, execute_fft!)
    end

    return _pyramid_points!(out, front_end, resolution, front_end.modulation) do point
        _modulated_electric_field(input.values, front_end.modulation, point)
    end
end

_apply_prepared_pyramid_lgs!(::NoPreparedFourPupilLGS, propagation) = propagation.intensity

function _apply_prepared_pyramid_lgs!(model, propagation)
    apply_prepared_four_pupil_lgs!(model, propagation.intensity,
        propagation.scratch, propagation.focal_field,
        propagation.fft_plan, propagation.pupil_field,
        propagation.ifft_plan)
    return propagation.intensity
end

function form_wfs_optical_products!(output::IntensityMap,
    input::Union{PupilFunction,ElectricField},
    plan::PreparedPyramidOptics)
    validate_wfs_optics_binding(output, input, plan)
    native = _prepared_pyramid_rate!(plan.workers, plan.front_end, input,
        launch_kernel!, execute_fft_plan!)
    _apply_prepared_pyramid_lgs!(plan.plan.lgs_model, plan.workspace)
    factor = pyramid_output_sampling_factor(plan.front_end,
        input.metadata.dimensions[1])
    bin2d!(output.values, native, factor)
    return output
end

@inline _enqueue_prepared_pyramid_lgs!(::NoPreparedFourPupilLGS) = nothing

function enqueue_wfs_optical_products!(
    output::IntensityMap,
    input::Union{PupilFunction,ElectricField},
    plan::PreparedPyramidOptics,
)
    native = _prepared_pyramid_rate!(plan.workers, plan.front_end, input,
        launch_kernel_async!, enqueue_fft_plan!)
    _enqueue_prepared_pyramid_lgs!(plan.plan.lgs_model)
    factor = pyramid_output_sampling_factor(
        plan.front_end,
        input.metadata.dimensions[1],
    )
    return _enqueue_pyramid_rate!(plan.plan.rate_binning, output, native, factor)
end

_pyramid_rate_binning(native, out) = Val(:direct)
_enqueue_pyramid_rate!(::Val{:direct}, output, native, factor) =
    _enqueue_binned_rate!(output, native, factor)

# Load one 64 × 64 intensity tile cooperatively. Only lane one folds the
# tile, in the exact x-outer, y-inner order of bin2d_kernel!. A tree sum
# would change the rates reaching the detector.
@kernel function _pyramid_bin64_kernel!(out, input)
    lane = @index(Local, Linear)
    block = @index(Group, Linear)
    tile = @localmem eltype(out) (4096,)
    i = (block - 1) % size(out, 1)
    j = (block - 1) ÷ size(out, 1)
    @inbounds for k in (lane - 1):256:4095
        tile[k + 1] = input[64i + k % 64 + 1, 64j + k ÷ 64 + 1]
    end
    @synchronize
    if lane == 1
        acc = zero(eltype(out))
        @inbounds for x in 0:63, y in 0:63
            acc += tile[64y + x + 1]
        end
        @inbounds out[block] = acc
    end
end

function _enqueue_pyramid_rate!(::Val{:tile64}, output, native, factor)
    out = output.values
    style = execution_style(out)
    _pyramid_bin64_kernel!(style.backend, 256)(out, native; ndrange=256 * length(out))
    return output
end

function validate_wfs_optics_binding(output::IntensityMap,
    input::Union{PupilFunction,ElectricField},
    plan::PreparedPyramidOptics)
    output === plan.output && input === plan.input ||
        throw(WFSPreparationError(:wfs_optics, :prepared_binding,
            "pyramid optical products do not match prepared storage"))
    workspace = pyramid_propagation_workspace(plan.front_end)
    workspace === plan.workspace &&
        _pyramid_propagation_workspace_binding(workspace) ===
            plan.workspace_binding &&
        _pyramid_revision(workspace) == plan.plan.propagation_revision ||
        throw(WFSPreparationError(:wfs_optics, :prepared_binding,
            "pyramid propagation workspace changed after preparation"))
    plan.front_end.propagation.plan === plan.plan.propagation &&
        plan.front_end.phase_mask === plan.plan.propagation.phase_mask &&
        plan.front_end.modulation === plan.plan.operating_modulation &&
        plan.front_end.source === plan.plan.source ||
        throw(WFSPreparationError(:wfs_optics, :prepared_binding,
            "pyramid optics definition changed after preparation"))
    return nothing
end

function form_wfs_optical_products!(output::OpticalProductBundle, input,
    plan::PreparedPyramidOpticsBundle)
    validate_wfs_optics_binding(output, input, plan)
    return form_four_pupil_bundle!(output, input, plan.components)
end

function validate_wfs_optics_binding(
    output::OpticalProductBundle, input,
    plan::PreparedPyramidOpticsBundle)
    output === plan.output && input === plan.input ||
        throw(WFSPreparationError(:wfs_optics, :prepared_binding,
            "pyramid spectral products do not match prepared storage"))
    validate_four_pupil_bundle_binding(output, input, plan.components)
    return nothing
end

function photon_rate_map(sensor::PyramidWFS,
    inputs::Union{Tuple,AbstractVector}, source)
    return photon_rate_map(PyramidOpticalFrontEnd(sensor, source), inputs)
end

function photon_rate_map(front_end::PyramidOpticalFrontEnd,
    inputs::Union{Tuple,AbstractVector})
    return pyramid_path_rate_bundle(front_end, inputs, front_end.source)
end

function pyramid_path_rate_bundle(front_end::PyramidOpticalFrontEnd,
    inputs::Union{Tuple,AbstractVector},
    source::Union{Asterism,ExtendedSource})
    sources = four_pupil_path_sources(source)
    length(inputs) == length(sources) || throw(WFSPreparationError(
        :wfs_optics, :plane_count,
        "pyramid path-local pupil count does not match the source count"))
    isempty(sources) && throw(WFSPreparationError(:wfs_optics,
        :plane_count, "pyramid path-local source collection is empty"))
    first_map = photon_rate_map(
        pyramid_front_end_with_source(front_end, sources[1]), inputs[1])
    maps = Vector{typeof(first_map)}(undef, length(sources))
    maps[1] = first_map
    @inbounds for index in 2:length(sources)
        maps[index] = photon_rate_map(
            pyramid_front_end_with_source(front_end, sources[index]),
            inputs[index])
    end
    return OpticalProductBundle(maps)
end

function pyramid_path_rate_bundle(front_end, inputs, source)
    throw(WFSPreparationError(:wfs_optics, :plane_count,
        "path-local pyramid inputs require an Asterism or ExtendedSource"))
end

function photon_rate_map(sensor::PyramidWFS,
    input::Union{PupilFunction,ElectricField}, source=nothing)
    return photon_rate_map(PyramidOpticalFrontEnd(sensor, source), input)
end

function photon_rate_map(front_end::PyramidOpticalFrontEnd,
    input::Union{PupilFunction,ElectricField})
    return _pyramid_rate_map(front_end, input, front_end.source)
end

@inline _pyramid_rate_map(front_end::PyramidOpticalFrontEnd, input,
    source::SpectralSource) =
    _pyramid_spectral_rate_bundle(front_end, input, source)

function _pyramid_rate_map(front_end::PyramidOpticalFrontEnd, input,
    source::Union{Asterism,ExtendedSource})
    throw(WFSPreparationError(:wfs_optics, :plane_count,
        "path-expanded pyramid sources require path-local pupil inputs"))
end

function _pyramid_rate_map(
    front_end::PyramidOpticalFrontEnd,
    input::Union{PupilFunction,ElectricField},
    values::AbstractMatrix,
)
    wavelength_m = _pyramid_front_end_wavelength(front_end, input)
    dimensions = pyramid_output_dimensions(front_end,
        input.metadata.dimensions[1])
    T = eltype(pyramid_propagation_workspace(front_end).intensity)
    Base.require_one_based_indexing(values)
    eltype(values) === T || throw(WFSPreparationError(
        :wfs_optics,
        :numeric_type,
        "pyramid rate output numeric type must match its optics workspace",
    ))
    size(values) == dimensions || throw(WFSPreparationError(
        :wfs_optics,
        :shape,
        "pyramid rate output must match the configured four-pupil frame",
    ))
    compute_device(values) == compute_device(_modulated_input_storage(input)) ||
        throw(WFSPreparationError(
            :wfs_optics,
            :device,
            "pyramid input and rate output occupy different compute devices",
        ))
    factor = pyramid_output_sampling_factor(front_end,
        input.metadata.dimensions[1])
    normalized_sampling = T(factor / input.metadata.dimensions[1])
    metadata = OpticalPlaneMetadata(DetectorPlane(), values;
        coordinate_domain=NormalizedPupilCoordinates(),
        sampling=(normalized_sampling, normalized_sampling),
        spectral=MonochromaticChannel(wavelength_m),
        normalization=PhotonRateNormalization(),
        spatial_measure=CellIntegratedMeasure(),
        coherence=IncoherentIntensityAddition())
    return IntensityMap(metadata, values)
end

"""
    photon_rate_map(front_end, input, values)

Bind an already allocated caller-owned, one-based output matrix as the
detector-plane photon-rate frame for a prepared Pyramid optical front end.
The matrix must match the front end's numeric type, shape, and compute device.
Repeated optical execution remains allocation-free.
"""
function photon_rate_map(
    front_end::PyramidOpticalFrontEnd,
    input::Union{PupilFunction,ElectricField},
    values::AbstractMatrix,
)
    return _pyramid_rate_map(front_end, input, values)
end

function _pyramid_rate_map(front_end::PyramidOpticalFrontEnd, input, source)
    dimensions = pyramid_output_dimensions(front_end,
        input.metadata.dimensions[1])
    T = eltype(pyramid_propagation_workspace(front_end).intensity)
    values = similar(_modulated_input_storage(input), T, dimensions...)
    fill!(values, zero(T))
    return _pyramid_rate_map(front_end, input, values)
end

function _pyramid_spectral_rate_bundle(front_end::PyramidOpticalFrontEnd,
    input, source::SpectralSource)
    samples = spectral_bundle(source).samples
    T = eltype(pyramid_propagation_workspace(front_end).intensity)
    function component_map(sample)
        component = FourPupilSpectralComponent(source.source,
            T(sample.wavelength),
            T(photon_irradiance(source)) * T(sample.weight))
        component_front_end = pyramid_front_end_with_source(front_end,
            component)
        return photon_rate_map(component_front_end, input)
    end
    first_map = component_map(first(samples))
    maps = Vector{typeof(first_map)}(undef, length(samples))
    maps[1] = first_map
    @inbounds for index in 2:length(samples)
        maps[index] = component_map(samples[index])
    end
    return OpticalProductBundle(maps)
end
