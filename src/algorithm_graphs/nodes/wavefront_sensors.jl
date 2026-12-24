function _amplitude_ports(config, T)
    isempty(config.amplitude_schema) && return ()
    config.amplitude_schema != config.opd_schema || throw(AlgorithmGraphError(
        "pupil amplitude and OPD require distinct schemas"))
    n = config.telescope.resolution
    return (graph_port_contract(:amplitude, :input, :data, T, (n, n),
        config.amplitude_schema, :column_major),)
end

_sensor_pupil(telescope, inputs) =
    PupilFunction(telescope, inputs.opd; amplitude=get(inputs, :amplitude, nothing))

"""Graph adapter for the Shack–Hartmann lenslet mosaic photon rate before acquisition."""
struct ShackHartmannRateNode{T<:AbstractFloat} end

"""Construction values for one diffractive Shack–Hartmann photon-rate node."""
struct ShackHartmannRateNodeConfig{T<:AbstractFloat,TD,S}
    telescope::TD
    source::S
    n_lenslets::Int
    n_pix_subap::Int
    diffraction_padding::Int
    pixel_scale_arcsec::T
    valid_subaperture_threshold::T
    threshold_convolution::T
    half_pixel_shift::Bool
    shannon_sampling::Bool
    detector_sampling::Symbol
    opd_schema::String
    amplitude_schema::String
    photon_rate_schema::String
end

function _shack_hartmann_rate_config(
    ::Type{T};
    resolution::Integer,
    telescope_diameter_m::Real,
    central_obstruction_ratio::Real,
    pupil_reflectivity::Real,
    aperture_revision::Integer,
    n_lenslets::Integer,
    n_pix_subap::Integer,
    diffraction_padding::Integer,
    pixel_scale_arcsec::Real,
    valid_subaperture_threshold::Real,
    threshold_convolution::Real,
    half_pixel_shift::Bool,
    shannon_sampling::Bool,
    detector_sampling::Symbol,
    source_band::Symbol,
    source_magnitude::Real,
    source_wavelength_m::Real,
    source_photon_irradiance_m2_s::Union{Nothing,Real},
    source_separation_arcsec::Real,
    source_position_angle_deg::Real,
    opd_schema::AbstractString,
    amplitude_schema::AbstractString="",
    photon_rate_schema::AbstractString,
) where {T<:AbstractFloat}
    lenslets = Int(n_lenslets)
    pixels = Int(n_pix_subap)
    padding = Int(diffraction_padding)
    pupil_resolution = Int(resolution)
    lenslets > 0 || throw(AlgorithmGraphError(
        "Shack–Hartmann n_lenslets must be greater than zero",
    ))
    pupil_resolution > 0 || throw(AlgorithmGraphError(
        "Shack–Hartmann resolution must be greater than zero",
    ))
    pupil_resolution % lenslets == 0 || throw(AlgorithmGraphError(
        "Shack–Hartmann resolution must be divisible by n_lenslets",
    ))
    pixels > 0 && iseven(pixels) || throw(AlgorithmGraphError(
        "Shack–Hartmann n_pix_subap must be positive and even",
    ))
    padding > 0 || throw(AlgorithmGraphError(
        "Shack–Hartmann diffraction_padding must be greater than zero",
    ))
    detector_sampling in (:cell_overlap, :fourier) || throw(AlgorithmGraphError(
        "Shack–Hartmann detector_sampling must be cell_overlap or fourier",
    ))
    isempty(opd_schema) && throw(AlgorithmGraphError(
        "Shack–Hartmann opd_schema must not be empty",
    ))
    isempty(photon_rate_schema) && throw(AlgorithmGraphError(
        "Shack–Hartmann photon_rate_schema must not be empty",
    ))

    pixel_scale = T(pixel_scale_arcsec)
    valid_threshold = T(valid_subaperture_threshold)
    convolution_threshold = T(threshold_convolution)
    isfinite(pixel_scale) && pixel_scale > zero(T) || throw(
        AlgorithmGraphError(
            "Shack–Hartmann pixel_scale_arcsec must be finite and positive",
        ))
    isfinite(valid_threshold) && zero(T) <= valid_threshold <= one(T) ||
        throw(AlgorithmGraphError(
            "Shack–Hartmann valid_subaperture_threshold must lie in [0, 1]",
        ))
    isfinite(convolution_threshold) &&
        zero(T) <= convolution_threshold <= one(T) || throw(
            AlgorithmGraphError(
                "Shack–Hartmann threshold_convolution must lie in [0, 1]",
            ))

    telescope, source = try
        definition = TelescopeDefinition(
            resolution=pupil_resolution,
            diameter=telescope_diameter_m,
            central_obstruction=central_obstruction_ratio,
            pupil_reflectivity=pupil_reflectivity,
            revision=aperture_revision,
            T=T,
        )
        guide_source = Source(
            band=source_band,
            magnitude=source_magnitude,
            separation_arcsec=source_separation_arcsec,
            position_angle_deg=source_position_angle_deg,
            wavelength=source_wavelength_m,
            photon_irradiance=source_photon_irradiance_m2_s,
            T=T,
        )
        photon_irradiance(guide_source)
        (definition, guide_source)
    catch error
        error isa AbstractAdaptiveOpticsSimError || rethrow()
        throw(AlgorithmGraphError(sprint(showerror, error)))
    end

    return ShackHartmannRateNodeConfig(
        telescope,
        source,
        lenslets,
        pixels,
        padding,
        pixel_scale,
        valid_threshold,
        convolution_threshold,
        half_pixel_shift,
        shannon_sampling,
        detector_sampling,
        String(opd_schema),
        String(amplitude_schema),
        String(photon_rate_schema),
    )
end

"""
    shack_hartmann_rate_node(name; ...)

Declare one complete-frame diffractive Shack–Hartmann optics node. The node
consumes a pupil-plane OPD map and writes a cell-integrated detector-plane
photon-rate mosaic. Detector exposure/noise and slope estimation remain
separate graph operations. The default `detector_sampling=:cell_overlap`
uses native FFT cell overlap. Use `:fourier` to integrate band-limited
intensity over detector pixels on CPU or GPU.
"""
function shack_hartmann_rate_node(
    name::Symbol;
    resolution::Integer,
    telescope_diameter_m::Real,
    n_lenslets::Integer,
    n_pix_subap::Integer,
    pixel_scale_arcsec::Real,
    source_wavelength_m::Real,
    source_photon_irradiance_m2_s::Union{Nothing,Real}=nothing,
    opd_schema::AbstractString,
    amplitude_schema::AbstractString="",
    photon_rate_schema::AbstractString,
    central_obstruction_ratio::Real=0,
    pupil_reflectivity::Real=1,
    aperture_revision::Integer=0,
    diffraction_padding::Integer=2,
    valid_subaperture_threshold::Real=0.1,
    threshold_convolution::Real=0.05,
    half_pixel_shift::Bool=false,
    shannon_sampling::Bool=true,
    detector_sampling::Symbol=:cell_overlap,
    source_band::Symbol=:custom,
    source_magnitude::Real=0,
    source_separation_arcsec::Real=0,
    source_position_angle_deg::Real=0,
    T::Type{<:AbstractFloat}=Float32,
)
    config = _shack_hartmann_rate_config(
        T;
        resolution,
        telescope_diameter_m,
        central_obstruction_ratio,
        pupil_reflectivity,
        aperture_revision,
        n_lenslets,
        n_pix_subap,
        diffraction_padding,
        pixel_scale_arcsec,
        valid_subaperture_threshold,
        threshold_convolution,
        half_pixel_shift,
        shannon_sampling,
        detector_sampling,
        source_band,
        source_magnitude,
        source_wavelength_m,
        source_photon_irradiance_m2_s,
        source_separation_arcsec,
        source_position_angle_deg,
        opd_schema,
        amplitude_schema,
        photon_rate_schema,
    )
    return algorithm_node(
        name,
        ShackHartmannRateNode{T},
        config;
        props=NamedTuple(),
    )
end

function graph_node_ports(
    ::Type{ShackHartmannRateNode{T}},
    config::ShackHartmannRateNodeConfig{T},
) where {T}
    output_extent = config.n_lenslets * config.n_pix_subap
    return (
        graph_port_contract(
            :opd,
            :input,
            :data,
            T,
            (config.telescope.resolution, config.telescope.resolution),
            config.opd_schema,
            :column_major,
        ),
        _amplitude_ports(config, T)...,
        graph_port_contract(
            :photon_rate,
            :output,
            :data,
            T,
            (output_extent, output_extent),
            config.photon_rate_schema,
            :column_major,
        ),
    )
end

struct _ShackHartmannRateOwner{P}
    prepared::P
end

function prepare_graph_node(
    ::Type{ShackHartmannRateNode{T}},
    config::ShackHartmannRateNodeConfig{T},
    ::NamedTuple{()},
    inputs::Union{NamedTuple{(:opd,)},NamedTuple{(:opd,:amplitude)}},
    outputs::NamedTuple{(:photon_rate,)},
    ::NamedTuple{()},
    target,
) where {T}
    telescope = prepare_telescope(config.telescope, target)
    pupil = _sensor_pupil(telescope, inputs)
    sensor = ShackHartmannWFS(
        telescope;
        n_lenslets=config.n_lenslets,
        threshold=config.valid_subaperture_threshold,
        threshold_convolution=config.threshold_convolution,
        half_pixel_shift=config.half_pixel_shift,
        diffraction_padding=config.diffraction_padding,
        pixel_scale_arcsec=config.pixel_scale_arcsec,
        n_pix_subap=config.n_pix_subap,
        shannon_sampling=config.shannon_sampling,
        T=T,
        backend=compute_device_backend(target),
    )
    optics = shack_hartmann_optics(sensor, config.source)
    photon_rate = photon_rate_map(
        optics,
        pupil,
        outputs.photon_rate,
    )
    prepared = prepare_wfs_optics(optics, pupil, photon_rate;
        detector_sampling=Val(config.detector_sampling))
    return _ShackHartmannRateOwner(prepared)
end

@inline function step_graph_node!(owner::_ShackHartmannRateOwner)
    prepared = owner.prepared
    form_wfs_optical_products!(
        prepared.output,
        prepared.input,
        prepared,
    )
    return nothing
end

@inline function _enqueue_shack_hartmann_rate!(
    ::GraphNodeCaptureSafe,
    owner::_ShackHartmannRateOwner,
)
    prepared = owner.prepared
    enqueue_wfs_optical_products!(
        prepared.output,
        prepared.input,
        prepared,
    )
    return nothing
end

@inline function _enqueue_shack_hartmann_rate!(
    ::GraphNodeCaptureUnsupported,
    owner::_ShackHartmannRateOwner,
)
    step_graph_node!(owner)
    return nothing
end

@inline function enqueue_graph_node!(owner::_ShackHartmannRateOwner)
    _enqueue_shack_hartmann_rate!(
        graph_node_capture_capability(owner),
        owner,
    )
    return nothing
end

@inline function _shack_hartmann_rate_capture_capability(
    ::AcceleratorComputeDevice,
    ::Source,
)
    return GraphNodeCaptureSafe()
end

@inline function _shack_hartmann_rate_capture_capability(
    ::AbstractComputeDevice,
    source,
)
    return GraphNodeCaptureUnsupported()
end

@inline function graph_node_capture_capability(
    owner::_ShackHartmannRateOwner,
)
    prepared = owner.prepared
    return _shack_hartmann_rate_capture_capability(
        prepared.device,
        prepared.plan.source,
    )
end

@inline reset_graph_node!(::_ShackHartmannRateOwner) = nothing

"""Graph adapter for the Pyramid detector-plane photon rate before acquisition."""
struct PyramidRateNode{T<:AbstractFloat} end

"""Construction values for one diffractive Pyramid photon-rate node."""
struct PyramidRateNodeConfig{T<:AbstractFloat,TD,S,MS}
    telescope::TD
    source::S
    pupil_samples::Int
    modulation::T
    modulation_points::Union{Nothing,Int}
    modulation_propagation_strategy::MS
    diffraction_padding::Int
    psf_centering::Bool
    n_pix_separation::Union{Nothing,Int}
    n_pix_edge::Union{Nothing,Int}
    binning::Int
    pupil_shift_x_pixels::NTuple{4,T}
    pupil_shift_y_pixels::NTuple{4,T}
    input_quantity::Symbol
    opd_schema::String
    amplitude_schema::String
    field_schema::String
    photon_rate_schema::String
end

function _validate_link_binding(::AlgorithmLink, atmosphere::MultiLayerAtmosphereOPDNodeConfig,
        source_port, sensor::Union{ShackHartmannRateNodeConfig,PyramidRateNodeConfig},
        destination_port)
    isempty(atmosphere.amplitude_schema) && return nothing
    isempty(sensor.amplitude_schema) && throw(AlgorithmGraphError(
        "a directly connected Fresnel pupil requires a sensor amplitude input"))
    (source_port === :atmosphere_amplitude) == (destination_port === :amplitude) ||
        throw(AlgorithmGraphError("Fresnel amplitude and OPD cannot be interchanged"))
    Optics.wavelength(atmosphere.source) == Optics.wavelength(sensor.source) ||
        throw(AlgorithmGraphError("Fresnel pupil and sensor wavelengths differ"))
    a, b = atmosphere.telescope, sensor.telescope
    a.diameter == b.diameter && a.central_obstruction == b.central_obstruction &&
        a.pupil_reflectivity == b.pupil_reflectivity ||
        throw(AlgorithmGraphError("Fresnel pupil and sensor apertures differ"))
    return nothing
end

function _pyramid_rate_config(
    ::Type{T};
    resolution::Integer,
    telescope_diameter_m::Real,
    central_obstruction_ratio::Real,
    pupil_reflectivity::Real,
    aperture_revision::Integer,
    pupil_samples::Integer,
    modulation::Real,
    modulation_points::Union{Nothing,Integer},
    modulation_propagation_strategy::
        AbstractPyramidModulationPropagationStrategy,
    diffraction_padding::Integer,
    psf_centering::Bool,
    n_pix_separation::Union{Nothing,Integer},
    n_pix_edge::Union{Nothing,Integer},
    binning::Integer,
    pupil_shift_x_pixels,
    pupil_shift_y_pixels,
    source_band::Symbol,
    source_magnitude::Real,
    source_wavelength_m::Real,
    source_photon_irradiance_m2_s::Union{Nothing,Real},
    source_separation_arcsec::Real,
    source_position_angle_deg::Real,
    input_quantity::Symbol,
    opd_schema::AbstractString,
    amplitude_schema::AbstractString="",
    field_schema::AbstractString,
    photon_rate_schema::AbstractString,
) where {T<:AbstractFloat}
    pupil_resolution = Int(resolution)
    samples = Int(pupil_samples)
    padding = Int(diffraction_padding)
    bin = Int(binning)
    points = isnothing(modulation_points) ? nothing : Int(modulation_points)
    separation = isnothing(n_pix_separation) ? nothing :
        Int(n_pix_separation)
    edge = isnothing(n_pix_edge) ? nothing : Int(n_pix_edge)

    pupil_resolution > 0 || throw(AlgorithmGraphError(
        "Pyramid resolution must be greater than zero",
    ))
    samples > 0 || throw(AlgorithmGraphError(
        "Pyramid pupil_samples must be greater than zero",
    ))
    pupil_resolution % samples == 0 || throw(AlgorithmGraphError(
        "Pyramid resolution must be divisible by pupil_samples",
    ))
    padding > 0 || throw(AlgorithmGraphError(
        "Pyramid diffraction_padding must be greater than zero",
    ))
    bin > 0 && samples % bin == 0 || throw(AlgorithmGraphError(
        "Pyramid binning must be positive and divide pupil_samples",
    ))
    isnothing(points) || points > 0 || throw(AlgorithmGraphError(
        "Pyramid modulation_points must be greater than zero",
    ))
    if isnothing(separation)
        isnothing(edge) || throw(AlgorithmGraphError(
            "Pyramid n_pix_edge requires n_pix_separation",
        ))
    else
        separation >= 0 || throw(AlgorithmGraphError(
            "Pyramid n_pix_separation must be nonnegative",
        ))
        separation % (2 * bin) == 0 || throw(AlgorithmGraphError(
            "Pyramid n_pix_separation must remain even after binning",
        ))
        resolved_edge = isnothing(edge) ? div(separation, 2) : edge
        resolved_edge >= 0 || throw(AlgorithmGraphError(
            "Pyramid n_pix_edge must be nonnegative",
        ))
        resolved_edge % bin == 0 || throw(AlgorithmGraphError(
            "Pyramid n_pix_edge must remain integral after binning",
        ))
    end

    typed_modulation = T(modulation)
    isfinite(typed_modulation) && typed_modulation >= zero(T) || throw(
        AlgorithmGraphError(
            "Pyramid modulation must be finite and nonnegative",
        ),
    )
    input_quantity in (:opd, :electric_field) || throw(AlgorithmGraphError(
        "Pyramid input_quantity must be opd or electric_field"))
    if input_quantity === :electric_field
        isempty(amplitude_schema) || throw(AlgorithmGraphError(
            "Pyramid electric-field input already contains amplitude"))
        isempty(field_schema) && throw(AlgorithmGraphError(
            "Pyramid electric-field input requires field_schema"))
        iszero(source_separation_arcsec) ||
            throw(AlgorithmGraphError(
                "Pyramid electric-field input must already contain source angular offsets; source offsets must be zero"))
    else
        isempty(opd_schema) && throw(AlgorithmGraphError(
            "Pyramid opd_schema must not be empty"))
    end
    isempty(photon_rate_schema) && throw(AlgorithmGraphError(
        "Pyramid photon_rate_schema must not be empty",
    ))

    telescope, source, shift_x, shift_y = try
        definition = TelescopeDefinition(
            resolution=pupil_resolution,
            diameter=telescope_diameter_m,
            central_obstruction=central_obstruction_ratio,
            pupil_reflectivity=pupil_reflectivity,
            revision=aperture_revision,
            T=T,
        )
        guide_source = Source(
            band=source_band,
            magnitude=source_magnitude,
            separation_arcsec=source_separation_arcsec,
            position_angle_deg=source_position_angle_deg,
            wavelength=source_wavelength_m,
            photon_irradiance=source_photon_irradiance_m2_s,
            T=T,
        )
        photon_irradiance(guide_source)
        (definition, guide_source,
            _pyramid_face_shifts_pixels(T, pupil_shift_x_pixels),
            _pyramid_face_shifts_pixels(T, pupil_shift_y_pixels))
    catch error
        error isa AbstractAdaptiveOpticsSimError || rethrow()
        throw(AlgorithmGraphError(sprint(showerror, error)))
    end

    return PyramidRateNodeConfig(
        telescope,
        source,
        samples,
        typed_modulation,
        points,
        modulation_propagation_strategy,
        padding,
        psf_centering,
        separation,
        edge,
        bin,
        shift_x,
        shift_y,
        input_quantity,
        String(opd_schema),
        String(amplitude_schema),
        String(field_schema),
        String(photon_rate_schema),
    )
end

"""
    pyramid_rate_node(name; ...)

Declare one complete-frame diffractive Pyramid optics node. The node consumes
a pupil-plane OPD map, or `input_quantity=:electric_field` with `field_schema`,
and writes the four re-imaged pupils as one
cell-integrated detector-plane photon-rate frame. Detector acquisition and
external RTC processing remain separate graph operations.
The electric-field input is dimensionless relative complex amplitude already on
exactly the declared receiving `resolution × resolution` pupil grid, with AOS
x/y axes and zero coordinate at sample `fld(resolution, 2) + 1`. It includes the
pupil amplitude, aberration and source pointing. No aperture or source tilt is
applied again. Source irradiance and telescope cell area scale its amplitude
once to the internal photon-rate `ElectricField`; its wavelength is
`source_wavelength_m`. Diffraction padding does not change the input dimensions.
`pupil_shift_x_pixels` and `pupil_shift_y_pixels` accept a finite scalar or
four per-face real displacements in native detector pixels, before `binning`.
Fractional displacements change optical propagation without resampling a frame.

When preparing with `reuse=previous`, a matching node may share its fixed
mask and centering phases. Modulation, FFT plans and all writable storage
remain private to each graph.
"""
function pyramid_rate_node(
    name::Symbol;
    resolution::Integer,
    telescope_diameter_m::Real,
    pupil_samples::Integer,
    source_wavelength_m::Real,
    opd_schema::AbstractString="",
    amplitude_schema::AbstractString="",
    field_schema::AbstractString="",
    input_quantity::Symbol=:opd,
    photon_rate_schema::AbstractString,
    central_obstruction_ratio::Real=0,
    pupil_reflectivity::Real=1,
    aperture_revision::Integer=0,
    modulation::Real=2,
    modulation_points::Union{Nothing,Integer}=nothing,
    modulation_propagation_strategy::
        AbstractPyramidModulationPropagationStrategy=
        PyramidPupilTiltStrategy(),
    diffraction_padding::Integer=2,
    psf_centering::Bool=true,
    n_pix_separation::Union{Nothing,Integer}=nothing,
    n_pix_edge::Union{Nothing,Integer}=nothing,
    binning::Integer=1,
    pupil_shift_x_pixels=0,
    pupil_shift_y_pixels=0,
    source_band::Symbol=:custom,
    source_magnitude::Real=0,
    source_photon_irradiance_m2_s::Union{Nothing,Real}=nothing,
    source_separation_arcsec::Real=0,
    source_position_angle_deg::Real=0,
    T::Type{<:AbstractFloat}=Float32,
)
    config = _pyramid_rate_config(
        T;
        resolution,
        telescope_diameter_m,
        central_obstruction_ratio,
        pupil_reflectivity,
        aperture_revision,
        pupil_samples,
        modulation,
        modulation_points,
        modulation_propagation_strategy,
        diffraction_padding,
        psf_centering,
        n_pix_separation,
        n_pix_edge,
        binning,
        pupil_shift_x_pixels,
        pupil_shift_y_pixels,
        source_band,
        source_magnitude,
        source_wavelength_m,
        source_photon_irradiance_m2_s,
        source_separation_arcsec,
        source_position_angle_deg,
        input_quantity,
        opd_schema,
        amplitude_schema,
        field_schema,
        photon_rate_schema,
    )
    return algorithm_node(
        name,
        PyramidRateNode{T},
        config;
        props=NamedTuple(),
    )
end

@inline function _pyramid_rate_output_extent(
    config::PyramidRateNodeConfig,
)
    if isnothing(config.n_pix_separation)
        return div(
            config.pupil_samples * config.diffraction_padding,
            config.binning,
        )
    end
    edge = isnothing(config.n_pix_edge) ?
        div(config.n_pix_separation, 2) : config.n_pix_edge
    return div(
        2 * config.pupil_samples + config.n_pix_separation + 2 * edge,
        config.binning,
    )
end

function graph_node_ports(
    ::Type{PyramidRateNode{T}},
    config::PyramidRateNodeConfig{T},
) where {T}
    output_extent = _pyramid_rate_output_extent(config)
    return (
        graph_port_contract(
            config.input_quantity,
            :input,
            :data,
            config.input_quantity === :opd ? T : Complex{T},
            (config.telescope.resolution, config.telescope.resolution),
            config.input_quantity === :opd ? config.opd_schema : config.field_schema,
            :column_major,
        ),
        _amplitude_ports(config, T)...,
        graph_port_contract(
            :photon_rate,
            :output,
            :data,
            T,
            (output_extent, output_extent),
            config.photon_rate_schema,
            :column_major,
        ),
    )
end

struct _PyramidRateOwner{P,I,T}
    prepared::P
    field_input::I
    amplitude_scale::T
end

@kernel function _pyramid_input_field_kernel!(output, input, scale)
    i, j = @index(Global, NTuple)
    if i <= size(output, 1) && j <= size(output, 2)
        @inbounds output[i, j] = scale * input[i, j]
    end
end

@inline _scale_pyramid_rate_field!(::Nothing, prepared, scale) = nothing
@inline function _scale_pyramid_rate_field!(input, prepared, scale)
    values = prepared.input.values
    _scale_pyramid_rate_field!(execution_style(values), values, input, scale)
    return nothing
end

@inline function _scale_pyramid_rate_field!(::ScalarCPUStyle, values, input, scale)
    @. values = scale * input
    return nothing
end

@inline function _scale_pyramid_rate_field!(style::AcceleratorStyle, values, input, scale)
    launch_kernel!(style, _pyramid_input_field_kernel!,
        values, input, scale; ndrange=size(values))
    return nothing
end

@inline _enqueue_pyramid_rate_field!(::Nothing, prepared, scale) = nothing
@inline function _enqueue_pyramid_rate_field!(input, prepared, scale)
    values = prepared.input.values
    launch_kernel_async!(execution_style(values), _pyramid_input_field_kernel!,
        values, input, scale; ndrange=size(values))
    return nothing
end

function prepare_graph_node(
    ::Type{PyramidRateNode{T}},
    config::PyramidRateNodeConfig{T},
    ::NamedTuple{()},
    inputs::Union{NamedTuple{(:opd,)},NamedTuple{(:opd,:amplitude)},NamedTuple{(:electric_field,)}},
    outputs::NamedTuple{(:photon_rate,)},
    ::NamedTuple{()},
    target,
) where {T}
    return _prepare_pyramid_rate(config, inputs, outputs, target, nothing)
end

function _prepare_with_reuse(previous::_PyramidRateOwner, ::Type{PyramidRateNode{T}},
        config::PyramidRateNodeConfig{T}, ::NamedTuple{()}, inputs::NamedTuple,
        outputs::NamedTuple{(:photon_rate,)}, ::NamedTuple{()}, target) where {T}
    return _prepare_pyramid_rate(config, inputs, outputs, target, previous.prepared.front_end)
end

function _prepare_pyramid_rate(config::PyramidRateNodeConfig{T}, inputs, outputs,
        target, previous) where {T}
    telescope = prepare_telescope(config.telescope, target)
    pupil = config.input_quantity === :opd ?
        _sensor_pupil(telescope, inputs) : PupilFunction(telescope)
    source = config.input_quantity === :opd ? config.source : nothing
    front_end = _prepare_pyramid(PyramidOpticalFrontEnd, telescope, source, previous;
        pupil_samples=config.pupil_samples,
        modulation=config.modulation,
        modulation_points=config.modulation_points,
        modulation_propagation_strategy=
            config.modulation_propagation_strategy,
        diffraction_padding=config.diffraction_padding,
        psf_centering=config.psf_centering,
        n_pix_separation=config.n_pix_separation,
        n_pix_edge=config.n_pix_edge,
        binning=config.binning,
        pupil_shift_x_pixels=config.pupil_shift_x_pixels,
        pupil_shift_y_pixels=config.pupil_shift_y_pixels,
        T=T,
        backend=compute_device_backend(target),
    )
    if config.input_quantity === :electric_field
        field = Optics.ElectricField(pupil, config.source; zero_padding=1, T=T)
        photon_rate = photon_rate_map(front_end, field, outputs.photon_rate)
        prepared = prepare_wfs_optics(front_end, field, photon_rate)
        scale = sqrt(T(photon_irradiance(config.source))) *
            T(config.telescope.diameter) / T(config.telescope.resolution)
        return _PyramidRateOwner(prepared, inputs.electric_field, scale)
    end
    photon_rate = photon_rate_map(front_end, pupil, outputs.photon_rate)
    prepared = prepare_wfs_optics(front_end, pupil, photon_rate)
    return _PyramidRateOwner(prepared, nothing, one(T))
end

@inline function step_graph_node!(owner::_PyramidRateOwner)
    prepared = owner.prepared
    _scale_pyramid_rate_field!(owner.field_input, prepared, owner.amplitude_scale)
    form_wfs_optical_products!(
        prepared.output,
        prepared.input,
        prepared,
    )
    return nothing
end

@inline function _enqueue_pyramid_rate!(
    ::GraphNodeCaptureSafe,
    owner::_PyramidRateOwner,
)
    prepared = owner.prepared
    _enqueue_pyramid_rate_field!(owner.field_input, prepared, owner.amplitude_scale)
    enqueue_wfs_optical_products!(
        prepared.output,
        prepared.input,
        prepared,
    )
    return nothing
end

@inline function _enqueue_pyramid_rate!(
    ::GraphNodeCaptureUnsupported,
    owner::_PyramidRateOwner,
)
    step_graph_node!(owner)
    return nothing
end

@inline function enqueue_graph_node!(owner::_PyramidRateOwner)
    _enqueue_pyramid_rate!(
        graph_node_capture_capability(owner),
        owner,
    )
    return nothing
end

@inline function _pyramid_rate_capture_capability(
    ::AcceleratorComputeDevice,
    ::Union{Source,Nothing},
    ::NoPreparedFourPupilLGS,
    ::PyramidModulationBatchWorkspace,
)
    return GraphNodeCaptureSafe()
end

@inline function _pyramid_rate_capture_capability(
    ::AbstractComputeDevice,
    source,
    lgs_model,
    modulation_batch,
)
    return GraphNodeCaptureUnsupported()
end

@inline function graph_node_capture_capability(
    owner::_PyramidRateOwner,
)
    prepared = owner.prepared
    return _pyramid_rate_capture_capability(
        prepared.device,
        prepared.plan.source,
        prepared.plan.lgs_model,
        prepared.workspace.modulation_batch,
    )
end

@inline reset_graph_node!(::_PyramidRateOwner) = nothing
