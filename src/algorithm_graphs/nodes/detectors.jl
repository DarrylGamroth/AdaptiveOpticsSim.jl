struct CCDDetectorAcquisitionNode{T<:AbstractFloat} end

"""Construction values for one complete-frame single-read CCD acquisition."""
struct CCDDetectorAcquisitionNodeConfig{T<:AbstractFloat,N<:AbstractNoiseModel}
    rows::Int
    columns::Int
    binning::Int
    pixel_scale_arcsec::T
    wavelength_m::T
    exposure_duration_s::T
    quantum_efficiency::T
    noise::N
    rng_seed::UInt64
    photon_rate_schema::String
    frame_schema::String
end

@inline function _frame_detector_noise(
    ::Type{T},
    detector_name::AbstractString,
    photon_noise::Bool,
    readout_noise::Bool,
    readout_noise_e::Real,
) where {T<:AbstractFloat}
    sigma = T(readout_noise_e)
    isfinite(sigma) && sigma >= zero(T) || throw(AlgorithmGraphError(
        "$detector_name readout_noise_e must be finite and nonnegative",
    ))
    if readout_noise
        sigma > zero(T) || throw(AlgorithmGraphError(
            "$detector_name readout_noise_e must be positive when readout noise is enabled",
        ))
        return photon_noise ? NoisePhotonReadout{T}(sigma) :
            NoiseReadout{T}(sigma)
    end
    iszero(sigma) || throw(AlgorithmGraphError(
        "$detector_name readout_noise_e must be zero when readout noise is disabled",
    ))
    return photon_noise ? NoisePhoton() : NoiseNone()
end

function _ccd_detector_acquisition_config(
    ::Type{T};
    rows::Integer,
    columns::Integer,
    binning::Integer,
    pixel_scale_arcsec::Real,
    wavelength_m::Real,
    exposure_duration_s::Real,
    quantum_efficiency::Real,
    photon_noise::Bool,
    readout_noise::Bool,
    readout_noise_e::Real,
    rng_seed::Integer,
    photon_rate_schema::AbstractString,
    frame_schema::AbstractString,
) where {T<:AbstractFloat}
    n_rows = Int(rows)
    n_columns = Int(columns)
    bin = Int(binning)
    n_rows > 0 && n_columns > 0 || throw(AlgorithmGraphError(
        "CCD photon-rate dimensions must be positive",
    ))
    bin > 0 || throw(AlgorithmGraphError(
        "CCD binning must be positive",
    ))
    n_rows % bin == 0 && n_columns % bin == 0 || throw(
        AlgorithmGraphError(
            "CCD photon-rate dimensions must be divisible by binning",
        ))

    pixel_scale = T(pixel_scale_arcsec)
    wavelength = T(wavelength_m)
    exposure = T(exposure_duration_s)
    qe = T(quantum_efficiency)
    isfinite(pixel_scale) && pixel_scale > zero(T) || throw(
        AlgorithmGraphError(
            "CCD pixel_scale_arcsec must be finite and positive",
        ))
    isfinite(wavelength) && wavelength > zero(T) || throw(
        AlgorithmGraphError(
            "CCD wavelength_m must be finite and positive",
        ))
    isfinite(exposure) && exposure > zero(T) || throw(
        AlgorithmGraphError(
            "CCD exposure_duration_s must be finite and positive",
        ))
    isfinite(qe) && zero(T) <= qe <= one(T) || throw(
        AlgorithmGraphError(
            "CCD quantum_efficiency must lie in [0, 1]",
        ))
    rng_seed >= 0 || throw(AlgorithmGraphError(
        "CCD rng_seed must be nonnegative",
    ))
    rng_seed <= typemax(UInt64) || throw(AlgorithmGraphError(
        "CCD rng_seed exceeds UInt64",
    ))
    isempty(photon_rate_schema) && throw(AlgorithmGraphError(
        "CCD photon_rate_schema must not be empty",
    ))
    isempty(frame_schema) && throw(AlgorithmGraphError(
        "CCD frame_schema must not be empty",
    ))

    noise = _frame_detector_noise(
        T,
        "CCD",
        photon_noise,
        readout_noise,
        readout_noise_e,
    )
    return CCDDetectorAcquisitionNodeConfig(
        n_rows,
        n_columns,
        bin,
        pixel_scale,
        wavelength,
        exposure,
        qe,
        noise,
        UInt64(rng_seed),
        String(photon_rate_schema),
        String(frame_schema),
    )
end

"""
    ccd_detector_acquisition_node(name; ...)

Declare one complete-frame, single-read CCD acquisition. The node consumes a
cell-integrated detector-plane photon-rate mosaic and writes a detector frame.
Its RNG is explicit persistent state and is restored by `reset_graph!`.
Partial exposure timing, rolling shutters, frame transfer, and readout
readiness are outside the complete-frame graph contract.
"""
function ccd_detector_acquisition_node(
    name::Symbol;
    rows::Integer,
    columns::Integer,
    pixel_scale_arcsec::Real,
    wavelength_m::Real,
    exposure_duration_s::Real,
    quantum_efficiency::Real,
    rng_seed::Integer,
    photon_rate_schema::AbstractString,
    frame_schema::AbstractString,
    binning::Integer=1,
    photon_noise::Bool=true,
    readout_noise::Bool=false,
    readout_noise_e::Real=0,
    T::Type{<:AbstractFloat}=Float32,
)
    config = _ccd_detector_acquisition_config(
        T;
        rows,
        columns,
        binning,
        pixel_scale_arcsec,
        wavelength_m,
        exposure_duration_s,
        quantum_efficiency,
        photon_noise,
        readout_noise,
        readout_noise_e,
        rng_seed,
        photon_rate_schema,
        frame_schema,
    )
    return algorithm_node(
        name,
        CCDDetectorAcquisitionNode{T},
        config;
        props=NamedTuple(),
    )
end

function graph_node_ports(
    ::Type{CCDDetectorAcquisitionNode{T}},
    config::CCDDetectorAcquisitionNodeConfig{T},
) where {T}
    return (
        graph_port_contract(
            :photon_rate,
            :input,
            :data,
            T,
            (config.rows, config.columns),
            config.photon_rate_schema,
            :column_major,
        ),
        graph_port_contract(
            :frame,
            :output,
            :data,
            T,
            (div(config.rows, config.binning),
                div(config.columns, config.binning)),
            config.frame_schema,
            :column_major,
        ),
    )
end

struct _FrameDetectorAcquisitionOwner{P,R,O,A}
    prepared::P
    rng::R
    output::O
    latent_buffer::A
    rng_seed::UInt64
end

@inline _arcsec_to_rad(value::T) where {T<:AbstractFloat} =
    value * T(pi / (180 * 3600))

function prepare_graph_node(
    ::Type{CCDDetectorAcquisitionNode{T}},
    config::CCDDetectorAcquisitionNodeConfig{T},
    ::NamedTuple{()},
    inputs::NamedTuple{(:photon_rate,)},
    outputs::NamedTuple{(:frame,)},
    ::NamedTuple{()},
    target,
) where {T}
    sampling = _arcsec_to_rad(config.pixel_scale_arcsec)
    metadata = OpticalPlaneMetadata(
        DetectorPlane(),
        inputs.photon_rate;
        coordinate_domain=AngularCoordinates(),
        sampling=(sampling, sampling),
        spectral=MonochromaticChannel(config.wavelength_m),
        normalization=PhotonRateNormalization(),
        spatial_measure=CellIntegratedMeasure(),
        coherence=IncoherentIntensityAddition(),
    )
    photon_rate = IntensityMap(metadata, inputs.photon_rate)
    detector = Detector(
        exposure_duration=config.exposure_duration_s,
        qe=config.quantum_efficiency,
        psf_sampling=1,
        binning=config.binning,
        noise=config.noise,
        sensor=CCDSensor(T=T),
        response_model=NullFrameResponse(),
        T=T,
        backend=compute_device_backend(target),
    )
    prepared = prepare_detector_acquisition(detector, photon_rate)
    size(output_frame(detector)) == size(outputs.frame) || throw(
        AlgorithmGraphError(
            "prepared CCD output shape does not match its graph frame port",
        ))
    rng = _prepare_graph_rng(target, config.rng_seed)
    state = detector_acquisition_state(prepared)
    return _FrameDetectorAcquisitionOwner(
        prepared,
        rng,
        outputs.frame,
        state.latent_buffer,
        config.rng_seed,
    )
end

@inline function step_graph_node!(owner::_FrameDetectorAcquisitionOwner)
    frame = capture!(owner.prepared, owner.rng)
    _copy_frame!(owner.output, frame)
    return nothing
end

@inline function enqueue_captured_graph_node!(
    owner::_FrameDetectorAcquisitionOwner,
)
    _enqueue_detector_acquisition!(
        owner.prepared,
        owner.rng,
        owner.output,
    )
    return nothing
end

@inline function _preflight_captured_graph_node!(
    owner::_FrameDetectorAcquisitionOwner,
)
    _preflight_enqueued_detector_acquisition!(owner.prepared)
    return nothing
end

@inline function _complete_captured_graph_node!(
    owner::_FrameDetectorAcquisitionOwner,
)
    _complete_enqueued_detector_acquisition!(owner.prepared)
    return nothing
end

@inline function graph_node_capture_capability(
    owner::_FrameDetectorAcquisitionOwner,
)
    if _supports_enqueued_detector_acquisition(
        owner.prepared,
        owner.rng,
        owner.output,
    )
        return GraphNodeCaptureSafe()
    end
    return GraphNodeCaptureUnsupported()
end

function reset_graph_node!(owner::_FrameDetectorAcquisitionOwner)
    detector = detector_acquisition_detector(owner.prepared)
    reset_integration!(detector)
    fill!(owner.latent_buffer, zero(eltype(owner.latent_buffer)))
    fill!(output_frame(detector), zero(eltype(output_frame(detector))))
    fill!(owner.output, zero(eltype(owner.output)))
    _reset_graph_rng!(owner.rng, owner.rng_seed)
    return nothing
end

struct CMOSDetectorAcquisitionNode{T<:AbstractFloat} end

@inline function _graph_adc_output_type(bits::Union{Nothing,Int})
    bits === nothing && return nothing
    bits <= 8 && return UInt8
    bits <= 16 && return UInt16
    bits <= 32 && return UInt32
    return UInt64
end

"""Construction values for one complete-frame global-shutter CMOS acquisition."""
struct CMOSDetectorAcquisitionNodeConfig{
    T<:AbstractFloat,
    N<:AbstractNoiseModel,
}
    rows::Int
    columns::Int
    binning::Int
    pixel_scale_arcsec::T
    wavelength_m::T
    exposure_duration_s::T
    quantum_efficiency::T
    gain::T
    dark_current_e_per_pixel_s::T
    bits::Union{Nothing,Int}
    full_well_e::Union{Nothing,T}
    noise::N
    column_readout_noise_e::T
    row_readout_noise_e::T
    rng_seed::UInt64
    photon_rate_schema::String
    frame_schema::String
end

function _cmos_detector_acquisition_config(
    ::Type{T};
    rows::Integer,
    columns::Integer,
    binning::Integer,
    pixel_scale_arcsec::Real,
    wavelength_m::Real,
    exposure_duration_s::Real,
    quantum_efficiency::Real,
    gain::Real,
    dark_current_e_per_pixel_s::Real,
    bits::Union{Nothing,Integer},
    full_well_e::Union{Nothing,Real},
    photon_noise::Bool,
    readout_noise::Bool,
    readout_noise_e::Real,
    column_readout_noise_e::Real,
    row_readout_noise_e::Real,
    rng_seed::Integer,
    photon_rate_schema::AbstractString,
    frame_schema::AbstractString,
) where {T<:AbstractFloat}
    n_rows = Int(rows)
    n_columns = Int(columns)
    bin = Int(binning)
    output_bits = isnothing(bits) ? nothing : Int(bits)
    n_rows > 0 && n_columns > 0 || throw(AlgorithmGraphError(
        "CMOS photon-rate dimensions must be positive",
    ))
    bin > 0 || throw(AlgorithmGraphError(
        "CMOS binning must be positive",
    ))
    n_rows % bin == 0 && n_columns % bin == 0 || throw(
        AlgorithmGraphError(
            "CMOS photon-rate dimensions must be divisible by binning",
        ),
    )
    isnothing(output_bits) || 1 <= output_bits <= 64 || throw(
        AlgorithmGraphError("CMOS bits must lie in 1:64"),
    )
    isnothing(output_bits) || !isnothing(full_well_e) || throw(
        AlgorithmGraphError("CMOS bits requires full_well_e"),
    )

    pixel_scale = T(pixel_scale_arcsec)
    wavelength = T(wavelength_m)
    exposure = T(exposure_duration_s)
    qe = T(quantum_efficiency)
    linear_gain = T(gain)
    dark_current = T(dark_current_e_per_pixel_s)
    full_well = isnothing(full_well_e) ? nothing : T(full_well_e)
    column_noise = T(column_readout_noise_e)
    row_noise = T(row_readout_noise_e)

    isfinite(pixel_scale) && pixel_scale > zero(T) || throw(
        AlgorithmGraphError(
            "CMOS pixel_scale_arcsec must be finite and positive",
        ),
    )
    isfinite(wavelength) && wavelength > zero(T) || throw(
        AlgorithmGraphError(
            "CMOS wavelength_m must be finite and positive",
        ),
    )
    isfinite(exposure) && exposure > zero(T) || throw(
        AlgorithmGraphError(
            "CMOS exposure_duration_s must be finite and positive",
        ),
    )
    isfinite(qe) && zero(T) <= qe <= one(T) || throw(
        AlgorithmGraphError(
            "CMOS quantum_efficiency must lie in [0, 1]",
        ),
    )
    isfinite(linear_gain) && linear_gain > zero(T) || throw(
        AlgorithmGraphError("CMOS gain must be finite and positive"),
    )
    isfinite(dark_current) && dark_current >= zero(T) || throw(
        AlgorithmGraphError(
            "CMOS dark_current_e_per_pixel_s must be finite and nonnegative",
        ),
    )
    isnothing(full_well) || isfinite(full_well) && full_well > zero(T) ||
        throw(AlgorithmGraphError(
            "CMOS full_well_e must be finite and positive",
        ))
    isfinite(column_noise) && column_noise >= zero(T) || throw(
        AlgorithmGraphError(
            "CMOS column_readout_noise_e must be finite and nonnegative",
        ),
    )
    isfinite(row_noise) && row_noise >= zero(T) || throw(
        AlgorithmGraphError(
            "CMOS row_readout_noise_e must be finite and nonnegative",
        ),
    )
    rng_seed >= 0 || throw(AlgorithmGraphError(
        "CMOS rng_seed must be nonnegative",
    ))
    rng_seed <= typemax(UInt64) || throw(AlgorithmGraphError(
        "CMOS rng_seed exceeds UInt64",
    ))
    isempty(photon_rate_schema) && throw(AlgorithmGraphError(
        "CMOS photon_rate_schema must not be empty",
    ))
    isempty(frame_schema) && throw(AlgorithmGraphError(
        "CMOS frame_schema must not be empty",
    ))

    noise = _frame_detector_noise(
        T,
        "CMOS",
        photon_noise,
        readout_noise,
        readout_noise_e,
    )
    return CMOSDetectorAcquisitionNodeConfig(
        n_rows,
        n_columns,
        bin,
        pixel_scale,
        wavelength,
        exposure,
        qe,
        linear_gain,
        dark_current,
        output_bits,
        full_well,
        noise,
        column_noise,
        row_noise,
        UInt64(rng_seed),
        String(photon_rate_schema),
        String(frame_schema),
    )
end

"""
    cmos_detector_acquisition_node(name; ...)

Declare one complete-frame global-shutter CMOS acquisition. The node consumes
a cell-integrated detector-plane photon-rate mosaic and writes one completed
frame. Independent, shared-column, and shared-row read-noise components are
configured separately. `gain` is a linear post-readout gain, not decibels.
When `bits` is present, the internal detector readout uses the smallest
unsigned integer type that contains the configured ADC range; the graph port
remains `T` and therefore carries integer-valued samples in its floating-point
buffer.
Its RNG is explicit persistent state and is restored by `reset_graph!`.
"""
function cmos_detector_acquisition_node(
    name::Symbol;
    rows::Integer,
    columns::Integer,
    pixel_scale_arcsec::Real,
    wavelength_m::Real,
    exposure_duration_s::Real,
    quantum_efficiency::Real,
    rng_seed::Integer,
    photon_rate_schema::AbstractString,
    frame_schema::AbstractString,
    binning::Integer=1,
    gain::Real=1,
    dark_current_e_per_pixel_s::Real=0,
    bits::Union{Nothing,Integer}=nothing,
    full_well_e::Union{Nothing,Real}=nothing,
    photon_noise::Bool=true,
    readout_noise::Bool=false,
    readout_noise_e::Real=0,
    column_readout_noise_e::Real=0,
    row_readout_noise_e::Real=0,
    T::Type{<:AbstractFloat}=Float32,
)
    config = _cmos_detector_acquisition_config(
        T;
        rows,
        columns,
        binning,
        pixel_scale_arcsec,
        wavelength_m,
        exposure_duration_s,
        quantum_efficiency,
        gain,
        dark_current_e_per_pixel_s,
        bits,
        full_well_e,
        photon_noise,
        readout_noise,
        readout_noise_e,
        column_readout_noise_e,
        row_readout_noise_e,
        rng_seed,
        photon_rate_schema,
        frame_schema,
    )
    return algorithm_node(
        name,
        CMOSDetectorAcquisitionNode{T},
        config;
        props=NamedTuple(),
    )
end

function graph_node_ports(
    ::Type{CMOSDetectorAcquisitionNode{T}},
    config::CMOSDetectorAcquisitionNodeConfig{T},
) where {T}
    return (
        graph_port_contract(
            :photon_rate,
            :input,
            :data,
            T,
            (config.rows, config.columns),
            config.photon_rate_schema,
            :column_major,
        ),
        graph_port_contract(
            :frame,
            :output,
            :data,
            T,
            (div(config.rows, config.binning),
                div(config.columns, config.binning)),
            config.frame_schema,
            :column_major,
        ),
    )
end

function prepare_graph_node(
    ::Type{CMOSDetectorAcquisitionNode{T}},
    config::CMOSDetectorAcquisitionNodeConfig{T},
    ::NamedTuple{()},
    inputs::NamedTuple{(:photon_rate,)},
    outputs::NamedTuple{(:frame,)},
    ::NamedTuple{()},
    target,
) where {T}
    sampling = _arcsec_to_rad(config.pixel_scale_arcsec)
    metadata = OpticalPlaneMetadata(
        DetectorPlane(),
        inputs.photon_rate;
        coordinate_domain=AngularCoordinates(),
        sampling=(sampling, sampling),
        spectral=MonochromaticChannel(config.wavelength_m),
        normalization=PhotonRateNormalization(),
        spatial_measure=CellIntegratedMeasure(),
        coherence=IncoherentIntensityAddition(),
    )
    photon_rate = IntensityMap(metadata, inputs.photon_rate)
    backend = compute_device_backend(target)
    sensor = CMOSSensor(
        column_readout_sigma=config.column_readout_noise_e,
        row_readout_sigma=config.row_readout_noise_e,
        timing_model=GlobalShutter(),
        T=T,
        backend=backend,
    )
    detector = Detector(
        exposure_duration=config.exposure_duration_s,
        qe=config.quantum_efficiency,
        psf_sampling=1,
        binning=config.binning,
        gain=config.gain,
        dark_current=config.dark_current_e_per_pixel_s,
        bits=config.bits,
        full_well=config.full_well_e,
        output_type=_graph_adc_output_type(config.bits),
        noise=config.noise,
        sensor=sensor,
        response_model=NullFrameResponse(),
        T=T,
        backend=backend,
    )
    prepared = prepare_detector_acquisition(detector, photon_rate)
    size(output_frame(detector)) == size(outputs.frame) || throw(
        AlgorithmGraphError(
            "prepared CMOS output shape does not match its graph frame port",
        ),
    )
    rng = _prepare_graph_rng(target, config.rng_seed)
    state = detector_acquisition_state(prepared)
    return _FrameDetectorAcquisitionOwner(
        prepared,
        rng,
        outputs.frame,
        state.latent_buffer,
        config.rng_seed,
    )
end

struct EMCCDDetectorAcquisitionNode{T<:AbstractFloat} end

"""Construction values for one complete-frame linear-mode EMCCD acquisition."""
struct EMCCDDetectorAcquisitionNodeConfig{
    T<:AbstractFloat,
    N<:AbstractNoiseModel,
}
    rows::Int
    columns::Int
    binning::Int
    normalized_pupil_sampling::T
    wavelength_m::T
    exposure_duration_s::T
    quantum_efficiency::T
    gain::T
    dark_current_e_per_pixel_s::T
    bits::Union{Nothing,Int}
    full_well_e::Union{Nothing,T}
    noise::N
    excess_noise_factor::T
    clock_induced_charge_e_per_pixel_frame::T
    register_full_well_e::Union{Nothing,T}
    em_gain_range::Tuple{T,T}
    rng_seed::UInt64
    photon_rate_schema::String
    frame_schema::String
end

function _emccd_detector_acquisition_config(
    ::Type{T};
    rows::Integer,
    columns::Integer,
    binning::Integer,
    normalized_pupil_sampling::Real,
    wavelength_m::Real,
    exposure_duration_s::Real,
    quantum_efficiency::Real,
    gain::Real,
    dark_current_e_per_pixel_s::Real,
    bits::Union{Nothing,Integer},
    full_well_e::Union{Nothing,Real},
    photon_noise::Bool,
    readout_noise::Bool,
    readout_noise_e::Real,
    excess_noise_factor::Real,
    clock_induced_charge_e_per_pixel_frame::Real,
    register_full_well_e::Union{Nothing,Real},
    em_gain_min::Real,
    em_gain_max::Real,
    rng_seed::Integer,
    photon_rate_schema::AbstractString,
    frame_schema::AbstractString,
) where {T<:AbstractFloat}
    n_rows = Int(rows)
    n_columns = Int(columns)
    bin = Int(binning)
    output_bits = isnothing(bits) ? nothing : Int(bits)
    n_rows > 0 && n_columns > 0 || throw(AlgorithmGraphError(
        "EMCCD photon-rate dimensions must be positive",
    ))
    bin > 0 || throw(AlgorithmGraphError(
        "EMCCD binning must be positive",
    ))
    n_rows % bin == 0 && n_columns % bin == 0 || throw(
        AlgorithmGraphError(
            "EMCCD photon-rate dimensions must be divisible by binning",
        ),
    )
    isnothing(output_bits) || 1 <= output_bits <= 64 || throw(
        AlgorithmGraphError("EMCCD bits must lie in 1:64"),
    )
    isnothing(output_bits) || !isnothing(full_well_e) || throw(
        AlgorithmGraphError("EMCCD bits requires full_well_e"),
    )

    sampling = T(normalized_pupil_sampling)
    wavelength = T(wavelength_m)
    exposure = T(exposure_duration_s)
    qe = T(quantum_efficiency)
    em_gain = T(gain)
    dark_current = T(dark_current_e_per_pixel_s)
    full_well = isnothing(full_well_e) ? nothing : T(full_well_e)
    excess_noise = T(excess_noise_factor)
    cic = T(clock_induced_charge_e_per_pixel_frame)
    register_full_well = isnothing(register_full_well_e) ? nothing :
        T(register_full_well_e)
    gain_range = (T(em_gain_min), T(em_gain_max))

    isfinite(sampling) && sampling > zero(T) || throw(AlgorithmGraphError(
        "EMCCD normalized_pupil_sampling must be finite and positive",
    ))
    isfinite(wavelength) && wavelength > zero(T) || throw(
        AlgorithmGraphError(
            "EMCCD wavelength_m must be finite and positive",
        ),
    )
    isfinite(exposure) && exposure > zero(T) || throw(AlgorithmGraphError(
        "EMCCD exposure_duration_s must be finite and positive",
    ))
    isfinite(qe) && zero(T) <= qe <= one(T) || throw(AlgorithmGraphError(
        "EMCCD quantum_efficiency must lie in [0, 1]",
    ))
    isfinite(em_gain) && em_gain > zero(T) || throw(AlgorithmGraphError(
        "EMCCD gain must be finite and positive",
    ))
    isfinite(dark_current) && dark_current >= zero(T) || throw(
        AlgorithmGraphError(
            "EMCCD dark_current_e_per_pixel_s must be finite and nonnegative",
        ),
    )
    isnothing(full_well) || isfinite(full_well) && full_well > zero(T) ||
        throw(AlgorithmGraphError(
            "EMCCD full_well_e must be finite and positive",
        ))
    isfinite(excess_noise) && excess_noise >= one(T) || throw(
        AlgorithmGraphError(
            "EMCCD excess_noise_factor must be finite and at least one",
        ),
    )
    isfinite(cic) && cic >= zero(T) || throw(AlgorithmGraphError(
        "EMCCD clock-induced charge must be finite and nonnegative",
    ))
    isnothing(register_full_well) ||
        isfinite(register_full_well) && register_full_well > zero(T) ||
        throw(AlgorithmGraphError(
            "EMCCD register_full_well_e must be finite and positive",
        ))
    isfinite(gain_range[1]) && gain_range[1] > zero(T) || throw(
        AlgorithmGraphError(
            "EMCCD em_gain_min must be finite and positive",
        ),
    )
    !isnan(gain_range[2]) && gain_range[2] >= gain_range[1] || throw(
        AlgorithmGraphError(
            "EMCCD em_gain_max must be at least em_gain_min",
        ),
    )
    gain_range[1] <= em_gain <= gain_range[2] || throw(
        AlgorithmGraphError("EMCCD gain must lie in its EM gain range"),
    )
    rng_seed >= 0 || throw(AlgorithmGraphError(
        "EMCCD rng_seed must be nonnegative",
    ))
    rng_seed <= typemax(UInt64) || throw(AlgorithmGraphError(
        "EMCCD rng_seed exceeds UInt64",
    ))
    isempty(photon_rate_schema) && throw(AlgorithmGraphError(
        "EMCCD photon_rate_schema must not be empty",
    ))
    isempty(frame_schema) && throw(AlgorithmGraphError(
        "EMCCD frame_schema must not be empty",
    ))

    noise = _frame_detector_noise(
        T,
        "EMCCD",
        photon_noise,
        readout_noise,
        readout_noise_e,
    )
    return EMCCDDetectorAcquisitionNodeConfig(
        n_rows,
        n_columns,
        bin,
        sampling,
        wavelength,
        exposure,
        qe,
        em_gain,
        dark_current,
        output_bits,
        full_well,
        noise,
        excess_noise,
        cic,
        register_full_well,
        gain_range,
        UInt64(rng_seed),
        String(photon_rate_schema),
        String(frame_schema),
    )
end

"""
    emccd_detector_acquisition_node(name; ...)

Declare one complete-frame linear-mode EMCCD acquisition. The node consumes a
cell-integrated four-pupil photon-rate frame and writes a detector frame. Its
RNG is explicit persistent state and is restored by `reset_graph!`.

Frame-transfer timing and readout readiness are outside the complete-frame
graph contract; this node performs one complete sequential acquisition per
graph step.
"""
function emccd_detector_acquisition_node(
    name::Symbol;
    rows::Integer,
    columns::Integer,
    normalized_pupil_sampling::Real,
    wavelength_m::Real,
    exposure_duration_s::Real,
    quantum_efficiency::Real,
    rng_seed::Integer,
    photon_rate_schema::AbstractString,
    frame_schema::AbstractString,
    binning::Integer=1,
    gain::Real=1,
    dark_current_e_per_pixel_s::Real=0,
    bits::Union{Nothing,Integer}=nothing,
    full_well_e::Union{Nothing,Real}=nothing,
    photon_noise::Bool=true,
    readout_noise::Bool=false,
    readout_noise_e::Real=0,
    excess_noise_factor::Real=1,
    clock_induced_charge_e_per_pixel_frame::Real=0,
    register_full_well_e::Union{Nothing,Real}=nothing,
    em_gain_min::Real=1,
    em_gain_max::Real=Inf,
    T::Type{<:AbstractFloat}=Float32,
)
    config = _emccd_detector_acquisition_config(
        T;
        rows,
        columns,
        binning,
        normalized_pupil_sampling,
        wavelength_m,
        exposure_duration_s,
        quantum_efficiency,
        gain,
        dark_current_e_per_pixel_s,
        bits,
        full_well_e,
        photon_noise,
        readout_noise,
        readout_noise_e,
        excess_noise_factor,
        clock_induced_charge_e_per_pixel_frame,
        register_full_well_e,
        em_gain_min,
        em_gain_max,
        rng_seed,
        photon_rate_schema,
        frame_schema,
    )
    return algorithm_node(
        name,
        EMCCDDetectorAcquisitionNode{T},
        config;
        props=NamedTuple(),
    )
end

function graph_node_ports(
    ::Type{EMCCDDetectorAcquisitionNode{T}},
    config::EMCCDDetectorAcquisitionNodeConfig{T},
) where {T}
    return (
        graph_port_contract(
            :photon_rate,
            :input,
            :data,
            T,
            (config.rows, config.columns),
            config.photon_rate_schema,
            :column_major,
        ),
        graph_port_contract(
            :frame,
            :output,
            :data,
            T,
            (div(config.rows, config.binning),
                div(config.columns, config.binning)),
            config.frame_schema,
            :column_major,
        ),
    )
end

function prepare_graph_node(
    ::Type{EMCCDDetectorAcquisitionNode{T}},
    config::EMCCDDetectorAcquisitionNodeConfig{T},
    ::NamedTuple{()},
    inputs::NamedTuple{(:photon_rate,)},
    outputs::NamedTuple{(:frame,)},
    ::NamedTuple{()},
    target,
) where {T}
    metadata = OpticalPlaneMetadata(
        DetectorPlane(),
        inputs.photon_rate;
        coordinate_domain=NormalizedPupilCoordinates(),
        sampling=(config.normalized_pupil_sampling,
            config.normalized_pupil_sampling),
        spectral=MonochromaticChannel(config.wavelength_m),
        normalization=PhotonRateNormalization(),
        spatial_measure=CellIntegratedMeasure(),
        coherence=IncoherentIntensityAddition(),
    )
    photon_rate = IntensityMap(metadata, inputs.photon_rate)
    sensor = EMCCDSensor(
        excess_noise_factor=config.excess_noise_factor,
        clock_induced_charge_per_frame=
            config.clock_induced_charge_e_per_pixel_frame,
        register_full_well=config.register_full_well_e,
        em_gain_range=config.em_gain_range,
        T=T,
    )
    detector = Detector(
        exposure_duration=config.exposure_duration_s,
        qe=config.quantum_efficiency,
        psf_sampling=1,
        binning=config.binning,
        noise=config.noise,
        gain=config.gain,
        dark_current=config.dark_current_e_per_pixel_s,
        bits=config.bits,
        full_well=config.full_well_e,
        sensor=sensor,
        response_model=NullFrameResponse(),
        T=T,
        backend=compute_device_backend(target),
    )
    prepared = prepare_detector_acquisition(detector, photon_rate)
    size(output_frame(detector)) == size(outputs.frame) || throw(
        AlgorithmGraphError(
            "prepared EMCCD output shape does not match its graph frame port",
        ),
    )
    rng = _prepare_graph_rng(target, config.rng_seed)
    state = detector_acquisition_state(prepared)
    return _FrameDetectorAcquisitionOwner(
        prepared,
        rng,
        outputs.frame,
        state.latent_buffer,
        config.rng_seed,
    )
end
