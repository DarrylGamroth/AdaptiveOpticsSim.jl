"""Model of stochastic electron multiplication in an EMCCD."""
abstract type AbstractEMGainModel end
abstract type AbstractEMCCDOperatingMode end
abstract type AbstractEMCCDOutputPath end
abstract type AbstractEMCCDAcquisitionMode end

"""Approximate conditional EMCCD multiplication with a Gaussian draw clipped at zero."""
struct ClippedGaussianMultiplicationApproximation{T<:AbstractFloat} <:
    AbstractEMGainModel
    minimum_conditional_noise_factor::T
end

function ClippedGaussianMultiplicationApproximation(;
    minimum_conditional_noise_factor::Real=0.0,
    T::Type{<:AbstractFloat}=Float64)
    factor = T(minimum_conditional_noise_factor)
    isfinite(factor) && factor >= zero(T) || throw(InvalidConfiguration(
        "ClippedGaussianMultiplicationApproximation " *
        "minimum_conditional_noise_factor must be finite and >= 0"))
    return ClippedGaussianMultiplicationApproximation{T}(factor)
end

"""
Sample EMCCD multiplication using a gamma distribution conditional on the input charge.
"""
struct ConditionalGammaMultiplication{T<:AbstractFloat} <:
    AbstractEMGainModel
    minimum_conditional_noise_factor::T
end

function ConditionalGammaMultiplication(;
    minimum_conditional_noise_factor::Real=0.0,
    T::Type{<:AbstractFloat}=Float64)
    factor = T(minimum_conditional_noise_factor)
    isfinite(factor) && factor >= zero(T) || throw(InvalidConfiguration(
        "ConditionalGammaMultiplication minimum_conditional_noise_factor " *
        "must be finite and >= 0"))
    return ConditionalGammaMultiplication{T}(factor)
end

"""Read the EMCCD's amplified signal in linear mode."""
struct LinearEMMode <: AbstractEMCCDOperatingMode end
"""Select the electron-multiplying output path of an EMCCD."""
struct EMOutput <: AbstractEMCCDOutputPath end
"""
Select the conventional EMCCD output path, bypassing the electron multiplication
register.
"""
struct ConventionalOutput <: AbstractEMCCDOutputPath end
"""
Complete EMCCD integration and readout sequentially without overlapping the next
exposure.
"""
struct SequentialAcquisition <: AbstractEMCCDAcquisitionMode end

"""
    FrameTransferAcquisition(; transfer_duration=0, T=Float64)

EMCCD acquisition timing in which the image area is rapidly shifted into a
storage area and storage readout overlaps the next integration. This affects
latency and steady-state frame period only; it does not alter detector optical
response, charge multiplication, or noise.
"""
struct FrameTransferAcquisition{T<:AbstractFloat} <:
    AbstractEMCCDAcquisitionMode
    transfer_duration::T
end

FrameTransferAcquisition(transfer_duration::Real) =
    validate_emccd_acquisition_mode(
        FrameTransferAcquisition{Float64}(float(transfer_duration)))
FrameTransferAcquisition(; transfer_duration::Real=0.0,
    T::Type{<:AbstractFloat}=Float64) =
    validate_emccd_acquisition_mode(FrameTransferAcquisition{T}(T(transfer_duration)))

"""Threshold EMCCD signal for photon-counting readout."""
struct PhotonCountingEMMode{T<:AbstractFloat} <: AbstractEMCCDOperatingMode
    threshold::T
    detection_efficiency::T
end

function PhotonCountingEMMode(; threshold::Real, detection_efficiency::Real=1.0,
    T::Type{<:AbstractFloat}=Float64)
    threshold_t = T(threshold)
    efficiency = T(detection_efficiency)
    isfinite(threshold_t) && threshold_t >= zero(T) ||
        throw(InvalidConfiguration(
            "PhotonCountingEMMode threshold must be finite and >= 0"))
    isfinite(efficiency) && zero(T) <= efficiency <= one(T) ||
        throw(InvalidConfiguration(
            "PhotonCountingEMMode detection_efficiency must be finite and in [0, 1]"))
    return PhotonCountingEMMode{T}(threshold_t, efficiency)
end

"""
Model electron-multiplying CCD acquisition with configurable gain, output and readout
timing.
"""
struct EMCCDSensor{T<:AbstractFloat,M<:AbstractEMGainModel,
    O<:AbstractEMCCDOperatingMode,P<:AbstractEMCCDOutputPath,
    A<:AbstractEMCCDAcquisitionMode} <: AbstractAvalancheFrameSensor
    excess_noise_factor::T
    clock_induced_charge_per_frame::T
    multiplication_model::M
    register_full_well::Union{Nothing,T}
    operating_mode::O
    output_path::P
    acquisition_mode::A
    em_gain_range::Tuple{T,T}
    readout_rate_hz::Union{Nothing,T}
end

function EMCCDSensor(; excess_noise_factor::Real=1.0,
    clock_induced_charge_per_frame::Real=0.0,
    multiplication_model::AbstractEMGainModel=
        ClippedGaussianMultiplicationApproximation(),
    register_full_well::Union{Nothing,Real}=nothing,
    operating_mode::AbstractEMCCDOperatingMode=LinearEMMode(),
    output_path::AbstractEMCCDOutputPath=EMOutput(),
    acquisition_mode::AbstractEMCCDAcquisitionMode=SequentialAcquisition(),
    em_gain_range::Tuple{<:Real,<:Real}=(1.0, Inf),
    readout_rate_hz::Union{Nothing,Real}=nothing, T::Type{<:AbstractFloat}=Float64)
    excess_noise = T(excess_noise_factor)
    cic = T(clock_induced_charge_per_frame)
    isfinite(excess_noise) && excess_noise >= one(T) ||
        throw(InvalidConfiguration(
            "EMCCDSensor excess_noise_factor must be finite and >= 1"))
    isfinite(cic) && cic >= zero(T) || throw(InvalidConfiguration(
        "EMCCDSensor clock_induced_charge_per_frame must be finite and >= 0"))
    reg_full_well = register_full_well === nothing ? nothing : T(register_full_well)
    reg_full_well === nothing ||
        isfinite(reg_full_well) && reg_full_well > zero(reg_full_well) ||
        throw(InvalidConfiguration(
            "EMCCDSensor register_full_well must be finite and > 0"))
    em_range = (T(em_gain_range[1]), T(em_gain_range[2]))
    isfinite(em_range[1]) && em_range[1] > zero(T) ||
        throw(InvalidConfiguration(
            "EMCCDSensor em_gain_range lower bound must be finite and > 0"))
    !isnan(em_range[2]) && em_range[2] >= em_range[1] ||
        throw(InvalidConfiguration("EMCCDSensor em_gain_range upper bound must be >= lower bound"))
    readout_rate = readout_rate_hz === nothing ? nothing : T(readout_rate_hz)
    readout_rate === nothing ||
        isfinite(readout_rate) && readout_rate > zero(readout_rate) ||
        throw(InvalidConfiguration(
            "EMCCDSensor readout_rate_hz must be finite and > 0"))
    converted_model = convert_em_gain_model(multiplication_model, T)
    validated_model = validate_em_gain_model(converted_model)
    converted_mode = convert_emccd_operating_mode(operating_mode, T)
    validated_mode = validate_emccd_operating_mode(converted_mode)
    validated_output = validate_emccd_output_path(output_path)
    converted_acquisition = convert_emccd_acquisition_mode(acquisition_mode, T)
    validated_acquisition = validate_emccd_acquisition_mode(converted_acquisition)
    return EMCCDSensor{T,typeof(validated_model),typeof(validated_mode),
        typeof(validated_output),typeof(validated_acquisition)}(
        excess_noise, cic, validated_model,
        reg_full_well, validated_mode,
        validated_output, validated_acquisition, em_range, readout_rate)
end

function owned_frame_sensor(sensor::EMCCDSensor, ::Type{T},
    backend::AbstractArrayBackend) where {T<:AbstractFloat}
    owned = EMCCDSensor(
        excess_noise_factor=sensor.excess_noise_factor,
        clock_induced_charge_per_frame=sensor.clock_induced_charge_per_frame,
        multiplication_model=sensor.multiplication_model,
        register_full_well=sensor.register_full_well,
        operating_mode=sensor.operating_mode,
        output_path=sensor.output_path,
        acquisition_mode=sensor.acquisition_mode,
        em_gain_range=sensor.em_gain_range,
        readout_rate_hz=sensor.readout_rate_hz,
        T=T,
    )
    validate_em_gain_backend(
        owned.output_path, owned.multiplication_model, backend)
    return owned
end

validate_em_gain_backend(::ConventionalOutput, ::AbstractEMGainModel,
    ::AbstractArrayBackend) = nothing
validate_em_gain_backend(::EMOutput, model::AbstractEMGainModel,
    backend::AbstractArrayBackend) =
    validate_em_gain_backend(model, backend)
validate_em_gain_backend(::AbstractEMGainModel,
    ::AbstractArrayBackend) = nothing
validate_em_gain_backend(::ConditionalGammaMultiplication,
    ::CPUBackend) =
    nothing

function validate_em_gain_backend(::ConditionalGammaMultiplication,
    backend::AbstractArrayBackend)
    throw(InvalidConfiguration(
        "ConditionalGammaMultiplication is CPU-only; use " *
        "ClippedGaussianMultiplicationApproximation for backend " *
        "$(typeof(backend))"))
end

validate_sensor_gain(sensor::EMCCDSensor, gain) =
    validate_emccd_gain(sensor.output_path, sensor, gain)

function validate_emccd_gain(::EMOutput, sensor::EMCCDSensor, gain)
    lower, upper = sensor.em_gain_range
    isfinite(gain) && lower <= gain <= upper ||
        throw(InvalidConfiguration(
            "Detector gain must be finite and lie within " *
            "EMCCDSensor em_gain_range"))
    return nothing
end

validate_emccd_gain(::ConventionalOutput, ::EMCCDSensor, gain) = nothing

detector_sensor_symbol(::EMCCDSensor) = :emccd
supports_clock_induced_charge(::EMCCDSensor) = true
supports_photon_counting(sensor::EMCCDSensor) =
    supports_emccd_photon_counting(sensor.operating_mode)
supports_emccd_photon_counting(::AbstractEMCCDOperatingMode) = false
supports_emccd_photon_counting(::PhotonCountingEMMode) = true
configured_cic_per_frame(sensor::EMCCDSensor,
    ::Type{T}) where {T<:AbstractFloat} =
    T(sensor.clock_induced_charge_per_frame)
is_approximate_em_gain_model(::AbstractEMGainModel) = false
is_approximate_em_gain_model(
    ::ClippedGaussianMultiplicationApproximation) = true
em_gain_model_symbol(::ClippedGaussianMultiplicationApproximation) =
    :clipped_gaussian_approximation
em_gain_model_symbol(::ConditionalGammaMultiplication) = :conditional_gamma

acquisition_mode_symbol(sensor::EMCCDSensor) =
    emccd_acquisition_mode_symbol(sensor.acquisition_mode)
emccd_acquisition_mode_symbol(::SequentialAcquisition) = :sequential
emccd_acquisition_mode_symbol(::FrameTransferAcquisition) = :frame_transfer

frame_transfer_duration(sensor::EMCCDSensor, ::Type{T}) where {T<:AbstractFloat} =
    emccd_frame_transfer_duration(sensor.acquisition_mode, T)
emccd_frame_transfer_duration(::SequentialAcquisition,
    ::Type{T}) where {T<:AbstractFloat} = nothing
emccd_frame_transfer_duration(mode::FrameTransferAcquisition,
    ::Type{T}) where {T<:AbstractFloat} = T(mode.transfer_duration)

_emccd_readout_pixels(frame_size::Tuple{Int,Int}, ::Nothing) =
    frame_size[1] * frame_size[2]
_emccd_readout_pixels(frame_size::Tuple{Int,Int}, window::FrameWindow) =
    length(window.rows) * length(window.cols)

function sampling_read_duration(sensor::EMCCDSensor, frame_size::Tuple{Int,Int},
    window::Union{Nothing,FrameWindow}, ::Type{T}) where {T<:AbstractFloat}
    sensor.readout_rate_hz === nothing && return nothing
    return T(_emccd_readout_pixels(frame_size, window)) /
        T(sensor.readout_rate_hz)
end

sampling_read_duration(::EMCCDSensor, ::Type{T}) where {T<:AbstractFloat} = nothing

function sampling_acquisition_duration(sensor::EMCCDSensor, exposure_duration,
    frame_size::Tuple{Int,Int}, window::Union{Nothing,FrameWindow},
    ::Type{T}) where {T<:AbstractFloat}
    readout_duration = sampling_read_duration(sensor, frame_size, window, T)
    readout_duration === nothing && return nothing
    return emccd_first_frame_latency(sensor.acquisition_mode,
        T(exposure_duration), readout_duration)
end

sampling_acquisition_duration(::EMCCDSensor, exposure_duration,
    ::Type{T}) where {T<:AbstractFloat} = nothing

emccd_first_frame_latency(::SequentialAcquisition, exposure_duration,
    readout_duration) = exposure_duration + readout_duration
emccd_first_frame_latency(mode::FrameTransferAcquisition, exposure_duration,
    readout_duration) = exposure_duration + mode.transfer_duration + readout_duration

function steady_state_frame_period(sensor::EMCCDSensor, exposure_duration,
    frame_size::Tuple{Int,Int}, window::Union{Nothing,FrameWindow},
    ::Type{T}) where {T<:AbstractFloat}
    readout_duration = sampling_read_duration(sensor, frame_size, window, T)
    readout_duration === nothing && return nothing
    return emccd_steady_state_frame_period(sensor.acquisition_mode,
        T(exposure_duration), readout_duration)
end

emccd_steady_state_frame_period(::SequentialAcquisition, exposure_duration,
    readout_duration) = exposure_duration + readout_duration
emccd_steady_state_frame_period(mode::FrameTransferAcquisition,
    exposure_duration, readout_duration) =
    max(exposure_duration, readout_duration) + mode.transfer_duration

convert_em_gain_model(model::ClippedGaussianMultiplicationApproximation,
    ::Type{T}) where {T<:AbstractFloat} =
    ClippedGaussianMultiplicationApproximation(
        minimum_conditional_noise_factor=
            model.minimum_conditional_noise_factor,
        T=T)
convert_em_gain_model(model::ConditionalGammaMultiplication,
    ::Type{T}) where {T<:AbstractFloat} =
    ConditionalGammaMultiplication(
        minimum_conditional_noise_factor=
            model.minimum_conditional_noise_factor,
        T=T)
convert_em_gain_model(model::AbstractEMGainModel,
    ::Type{T}) where {T<:AbstractFloat} = model
convert_emccd_operating_mode(::LinearEMMode, ::Type{T}) where {T<:AbstractFloat} = LinearEMMode()
convert_emccd_operating_mode(mode::PhotonCountingEMMode, ::Type{T}) where {T<:AbstractFloat} =
    PhotonCountingEMMode(threshold=T(mode.threshold), detection_efficiency=T(mode.detection_efficiency), T=T)
convert_emccd_operating_mode(mode::AbstractEMCCDOperatingMode,
    ::Type{T}) where {T<:AbstractFloat} = mode
validate_em_gain_model(model::ClippedGaussianMultiplicationApproximation) =
    model
validate_em_gain_model(model::ConditionalGammaMultiplication) = model
validate_emccd_operating_mode(::LinearEMMode) = LinearEMMode()
validate_emccd_operating_mode(mode::PhotonCountingEMMode) = mode
validate_emccd_output_path(::EMOutput) = EMOutput()
validate_emccd_output_path(::ConventionalOutput) = ConventionalOutput()
convert_emccd_acquisition_mode(::SequentialAcquisition, ::Type{T}) where
    {T<:AbstractFloat} = SequentialAcquisition()
convert_emccd_acquisition_mode(mode::FrameTransferAcquisition,
    ::Type{T}) where {T<:AbstractFloat} =
    FrameTransferAcquisition{T}(T(mode.transfer_duration))
convert_emccd_acquisition_mode(mode::AbstractEMCCDAcquisitionMode,
    ::Type{T}) where {T<:AbstractFloat} = mode
validate_emccd_acquisition_mode(::SequentialAcquisition) = SequentialAcquisition()

validate_em_gain_model(model::AbstractEMGainModel) =
    throw(InvalidConfiguration(
        "unsupported EMCCD multiplication model $(typeof(model))"))
validate_emccd_operating_mode(mode::AbstractEMCCDOperatingMode) =
    throw(InvalidConfiguration(
        "unsupported EMCCD operating mode $(typeof(mode))"))
validate_emccd_output_path(path::AbstractEMCCDOutputPath) =
    throw(InvalidConfiguration(
        "unsupported EMCCD output path $(typeof(path))"))
validate_emccd_acquisition_mode(mode::AbstractEMCCDAcquisitionMode) =
    throw(InvalidConfiguration(
        "unsupported EMCCD acquisition mode $(typeof(mode))"))

function validate_emccd_acquisition_mode(mode::FrameTransferAcquisition)
    isfinite(mode.transfer_duration) &&
        mode.transfer_duration >= zero(mode.transfer_duration) ||
        throw(InvalidConfiguration(
            "FrameTransferAcquisition transfer_duration must be finite and >= 0"))
    return mode
end

function apply_sensor_statistics!(sensor::EMCCDSensor, det::Detector,
    rng::AbstractRNG, exposure_duration::Real)
    mean_per_frame = effective_cic_per_frame(det)
    add_poisson_rate!(det.products.frame, det, rng, mean_per_frame)
    return det.products.frame
end

function apply_pre_readout_gain!(sensor::EMCCDSensor, det::Detector, rng::AbstractRNG)
    return apply_pre_readout_gain!(sensor.output_path, sensor, det, rng)
end

function apply_pre_readout_gain!(::EMOutput, sensor::EMCCDSensor, det::Detector, rng::AbstractRNG)
    return apply_em_register_gain!(sensor.multiplication_model, sensor, det, rng)
end

apply_pre_readout_gain!(::ConventionalOutput, sensor::EMCCDSensor, det::Detector, rng::AbstractRNG) = det.products.frame

function apply_em_register_gain!(
    model::ClippedGaussianMultiplicationApproximation,
    sensor::EMCCDSensor, det::Detector, rng::AbstractRNG)
    return _apply_clipped_gaussian_em_register!(
        model, sensor, det.products.frame, det.workspace.noise_buffer,
        det.params.gain, rng)
end

function apply_em_register_gain!(model::ConditionalGammaMultiplication,
    sensor::EMCCDSensor, det::Detector, rng::AbstractRNG)
    return _apply_conditional_gamma_multiplication!(
        execution_style(det.products.frame), model, sensor,
        det.products.frame, det.workspace.noise_buffer, det.params.gain, rng)
end

function apply_post_readout_gain!(sensor::EMCCDSensor, det::Detector)
    return det.products.frame
end

@inline function em_conditional_noise_factor(
    model::Union{ClippedGaussianMultiplicationApproximation,
        ConditionalGammaMultiplication},
    sensor::EMCCDSensor)
    sensor.excess_noise_factor <= one(sensor.excess_noise_factor) &&
        return model.minimum_conditional_noise_factor
    return max(model.minimum_conditional_noise_factor,
        sqrt(sensor.excess_noise_factor^2 - one(sensor.excess_noise_factor)))
end

@inline function _clipped_gaussian_em(charge, gain, factor, noise)
    # The model includes its noise floor in factor. Apply gain after clipping.
    σ = factor * sqrt(max(charge, zero(charge)))
    return gain * max(charge + σ * noise, zero(charge))
end

function _apply_clipped_gaussian_em_register!(
    model::ClippedGaussianMultiplicationApproximation,
    sensor::EMCCDSensor, frame::AbstractArray{T},
    scratch::AbstractArray, gain, rng::AbstractRNG) where {T<:AbstractFloat}
    factor = T(em_conditional_noise_factor(model, sensor))
    gain_t = T(gain)
    if factor <= zero(T)
        frame .*= gain_t
        return frame
    end
    randn_backend!(rng, scratch)
    frame .= _clipped_gaussian_em.(frame, gain_t, factor, scratch)
    return frame
end

function _apply_conditional_gamma_multiplication!(::ScalarCPUStyle,
    model::ConditionalGammaMultiplication, sensor::EMCCDSensor,
    frame::AbstractArray{T}, scratch::AbstractArray, gain,
    rng::AbstractRNG) where {T<:AbstractFloat}
    factor = T(em_conditional_noise_factor(model, sensor))
    gain_t = T(gain)
    if factor <= zero(T)
        frame .*= gain_t
        return frame
    end
    factor2 = factor * factor
    @inbounds for i in eachindex(frame)
        charge = max(frame[i], zero(T))
        frame[i] = charge <= zero(T) ? zero(T) :
            gain_t * factor2 * _gamma_unit_scale(rng, charge / factor2)
    end
    return frame
end

function _apply_conditional_gamma_multiplication!(::AcceleratorStyle,
    model::ConditionalGammaMultiplication, sensor::EMCCDSensor,
    frame::AbstractArray{T}, scratch::AbstractArray, gain,
    rng::AbstractRNG) where {T<:AbstractFloat}
    throw(InvalidConfiguration(
        "ConditionalGammaMultiplication is CPU-only"))
end

apply_detection_output!(sensor::EMCCDSensor, det::Detector,
    rng::AbstractRNG) = apply_emccd_detection_output!(sensor.operating_mode,
    det, rng)

apply_emccd_detection_output!(::LinearEMMode, det::Detector,
    rng::AbstractRNG) = det.products.frame

function apply_emccd_detection_output!(mode::PhotonCountingEMMode,
    det::Detector, rng::AbstractRNG)
    threshold = eltype(det.products.frame)(mode.threshold)
    efficiency = eltype(det.products.frame)(mode.detection_efficiency)
    zero_t = zero(eltype(det.products.frame))
    one_t = one(eltype(det.products.frame))
    if efficiency <= zero_t
        fill!(det.products.frame, zero_t)
    elseif efficiency >= one_t
        @. det.products.frame = ifelse(det.products.frame >= threshold, one_t, zero_t)
    else
        rand_uniform_backend!(rng, det.workspace.noise_buffer)
        @. det.products.frame = ifelse(det.products.frame >= threshold,
            ifelse(det.workspace.noise_buffer <= efficiency, one_t, zero_t), zero_t)
    end
    return det.products.frame
end

function _batched_sensor_statistics!(sensor::EMCCDSensor, det::Detector,
    cube::AbstractArray, scratch::AbstractArray, rng::AbstractRNG,
    exposure_duration::Real)
    mean_per_frame = effective_cic_per_frame(det)
    if mean_per_frame > zero(mean_per_frame)
        fill!(scratch, mean_per_frame)
        poisson_noise_frame!(det, rng, scratch)
        cube .+= scratch
    end
    return cube
end

function _batched_pre_readout_gain!(sensor::EMCCDSensor, det::Detector, cube::AbstractArray,
    scratch::AbstractArray, rng::AbstractRNG)
    return _batched_pre_readout_gain!(sensor.output_path, sensor, det, cube, scratch, rng)
end

function _batched_pre_readout_gain!(::EMOutput, sensor::EMCCDSensor, det::Detector,
    cube::AbstractArray, scratch::AbstractArray, rng::AbstractRNG)
    if is_approximate_em_gain_model(sensor.multiplication_model)
        return _apply_clipped_gaussian_em_register!(
            sensor.multiplication_model, sensor, cube, scratch,
            det.params.gain, rng)
    end
    return _apply_conditional_gamma_multiplication!(
        execution_style(cube), sensor.multiplication_model, sensor,
        cube, scratch, det.params.gain, rng)
end

_batched_pre_readout_gain!(::ConventionalOutput, sensor::EMCCDSensor, det::Detector,
    cube::AbstractArray, scratch::AbstractArray, rng::AbstractRNG) = cube

function _batched_post_readout_gain!(sensor::EMCCDSensor, det::Detector, cube::AbstractArray)
    return cube
end

_batched_detection_output!(sensor::EMCCDSensor, det::Detector,
    cube::AbstractArray, scratch::AbstractArray, rng::AbstractRNG) =
    _batched_emccd_detection_output!(sensor.operating_mode, cube, scratch, rng)

_batched_emccd_detection_output!(::LinearEMMode, cube::AbstractArray,
    scratch::AbstractArray, rng::AbstractRNG) = cube

function _batched_emccd_detection_output!(mode::PhotonCountingEMMode,
    cube::AbstractArray, scratch::AbstractArray, rng::AbstractRNG)
    threshold = eltype(cube)(mode.threshold)
    efficiency = eltype(cube)(mode.detection_efficiency)
    zero_t = zero(eltype(cube))
    one_t = one(eltype(cube))
    if efficiency <= zero_t
        fill!(cube, zero_t)
    elseif efficiency >= one_t
        @. cube = ifelse(cube >= threshold, one_t, zero_t)
    else
        rand_uniform_backend!(rng, scratch)
        @. cube = ifelse(cube >= threshold,
            ifelse(scratch <= efficiency, one_t, zero_t), zero_t)
    end
    return cube
end

function sensor_saturation_limit(sensor::EMCCDSensor, det::Detector)
    return sensor_saturation_limit(sensor.output_path, sensor, det)
end

function sensor_saturation_limit(::EMOutput, sensor::EMCCDSensor, det::Detector)
    input_limit = det.params.full_well
    sensor.register_full_well === nothing && return input_limit
    register_referred_limit = sensor.register_full_well / det.params.gain
    input_limit === nothing && return register_referred_limit
    return min(input_limit, register_referred_limit)
end

sensor_saturation_limit(::ConventionalOutput, sensor::EMCCDSensor, det::Detector) = det.params.full_well

"""
Calculate EMCCD signal-to-noise ratio for the specified signal and noise contributions
in electrons.
"""
function emccd_snr(signal_electrons::Real; dark_electrons::Real=0, cic_electrons::Real=0,
    readout_noise::Real=0, gain::Real=1, excess_noise_factor::Real=sqrt(2),
    operating_mode::AbstractEMCCDOperatingMode=LinearEMMode(),
    output_path::AbstractEMCCDOutputPath=EMOutput(), T::Type{<:AbstractFloat}=Float64)
    signal = T(signal_electrons)
    dark = T(dark_electrons)
    cic = T(cic_electrons)
    read_noise = T(readout_noise)
    em_gain = T(gain)
    enf = T(excess_noise_factor)
    signal >= zero(T) || throw(InvalidConfiguration("emccd_snr signal_electrons must be >= 0"))
    dark >= zero(T) || throw(InvalidConfiguration("emccd_snr dark_electrons must be >= 0"))
    cic >= zero(T) || throw(InvalidConfiguration("emccd_snr cic_electrons must be >= 0"))
    read_noise >= zero(T) || throw(InvalidConfiguration("emccd_snr readout_noise must be >= 0"))
    em_gain > zero(T) || throw(InvalidConfiguration("emccd_snr gain must be > 0"))
    enf >= one(T) || throw(InvalidConfiguration("emccd_snr excess_noise_factor must be >= 1"))
    mode = convert_emccd_operating_mode(operating_mode, T)
    return _emccd_snr(mode, output_path, signal, dark, cic, read_noise, em_gain, enf)
end

function _emccd_snr(::LinearEMMode, ::EMOutput, signal, dark, cic, readout_noise, gain, excess_noise_factor)
    variance = excess_noise_factor^2 * (signal + dark + cic) + (readout_noise / gain)^2
    return _snr_ratio(signal, variance)
end

function _emccd_snr(::LinearEMMode, ::ConventionalOutput, signal, dark, cic, readout_noise, gain, excess_noise_factor)
    variance = signal + dark + cic + readout_noise^2
    return _snr_ratio(signal, variance)
end

function _emccd_snr(mode::PhotonCountingEMMode, ::AbstractEMCCDOutputPath, signal, dark, cic, readout_noise, gain, excess_noise_factor)
    detected_signal = mode.detection_efficiency * signal
    detected_background = mode.detection_efficiency * (dark + cic)
    return _snr_ratio(detected_signal, detected_signal + detected_background)
end

function _snr_ratio(signal, variance)
    variance > zero(variance) && return signal / sqrt(variance)
    return signal > zero(signal) ? oftype(signal / one(signal), Inf) : zero(signal)
end

"""
    emccd_mean(signal_electrons, sensor::EMCCDSensor;
        dark_electrons=0, cic_electrons=sensor.clock_induced_charge_per_frame,
        gain=1, poisson_cutoff=64)

Return `(mean_electrons, truncation_bound_electrons)` as a named tuple for
one pixel's unsaturated, linear-mode output charge before read noise or ADC.
Signal, dark charge and CIC are independent Poisson expectations
in electrons per completed exposure. `gain` is the electron-multiplication gain;
the conventional output path bypasses it, as in acquisition.
`cic_electrons` defaults to the sensor's configured expectation; an explicit
value can represent a separately computed effective Poisson mean.

Conditional-Gamma multiplication and zero conditional noise factor have exact
mean `gain * (signal + dark + CIC)`. For clipped-Gaussian multiplication, sum
the positive clipping bias through `poisson_cutoff`, retaining the exact linear
mean separately. If `K ~ Poisson(λ)` and the configured conditional factor is
`f`, the conditional bias at integer `k > 0` is
`f*sqrt(k)*φ(sqrt(k)/f) - k*Φ(-sqrt(k)/f)`.

The nonnegative truncation bound covers the omitted mathematical Poisson sum,
not floating-point evaluation, native RNG distributions, readout, quantization,
or hardware error. Arithmetic uses Float64; the conditional factor is obtained
from the supplied sensor in its configured precision. The expectation assumes
ideal independent Poisson and standard-normal/Gamma draws represented by the
simulator's RNG. Photon counting and EM-register saturation are unsupported.
Input full-well saturation, defects, persistence, response and binning must be
handled separately by the caller.
"""
function emccd_mean(signal_electrons::Real, sensor::EMCCDSensor;
    dark_electrons::Real=0,
    cic_electrons::Real=sensor.clock_induced_charge_per_frame,
    gain::Real=1, poisson_cutoff::Int=64)
    signal, dark, cic, em_gain = Float64.((signal_electrons, dark_electrons,
        cic_electrons, gain))
    all(x -> isfinite(x) && x >= 0, (signal, dark, cic)) ||
        throw(InvalidConfiguration("emccd_mean charge expectations must be finite and >= 0"))
    isfinite(em_gain) && em_gain > 0 ||
        throw(InvalidConfiguration("emccd_mean gain must be finite and > 0"))
    poisson_cutoff > 0 ||
        throw(InvalidConfiguration("emccd_mean poisson_cutoff must be positive"))
    λ = signal + dark + cic
    isfinite(λ) || throw(InvalidConfiguration("emccd_mean total charge must be finite"))
    _require_emccd_mean(sensor.operating_mode)
    validate_emccd_gain(sensor.output_path, sensor, em_gain)
    result = _emccd_mean(sensor.output_path, sensor, λ, em_gain, poisson_cutoff)
    isfinite(result.mean_electrons) ||
        throw(InvalidConfiguration("emccd_mean output charge exceeds Float64 range"))
    return result
end

_require_emccd_mean(::LinearEMMode) = nothing
_require_emccd_mean(::AbstractEMCCDOperatingMode) =
    throw(InvalidConfiguration("emccd_mean supports LinearEMMode only"))

_emccd_mean(::ConventionalOutput, ::EMCCDSensor, λ, gain, cutoff) =
    (; mean_electrons=λ, truncation_bound_electrons=0.0)

function _emccd_mean(::EMOutput, sensor::EMCCDSensor, λ, gain, cutoff)
    sensor.register_full_well === nothing || throw(InvalidConfiguration(
        "emccd_mean does not include EM-register saturation"))
    f = Float64(em_conditional_noise_factor(sensor.multiplication_model, sensor))
    isfinite(f) || throw(InvalidConfiguration("emccd_mean conditional factor must be finite"))
    return _emccd_mean(sensor.multiplication_model, λ, gain, f, cutoff)
end

_emccd_mean(::ConditionalGammaMultiplication, λ, gain, f, cutoff) =
    (; mean_electrons=gain * λ, truncation_bound_electrons=0.0)

function _emccd_clipping_bias(k, f)
    k == 0 && return 0.0
    z = sqrt(k) / f
    # Rounding can make the difference slightly negative in the negligible tail.
    return max(0.0, f * sqrt(k) * exp(-z^2 / 2) / sqrt(2π) -
        k * erfc(z / sqrt(2)) / 2)
end

function _emccd_mean(::ClippedGaussianMultiplicationApproximation, λ, gain, f, cutoff)
    (λ == 0 || f == 0) && return (
        mean_electrons=gain * λ, truncation_bound_electrons=0.0)
    # Start near the largest retained probability; p(0) can underflow for large λ.
    mode = λ >= cutoff ? cutoff : floor(Int, λ)
    p = exp(-λ + mode * log(λ) - loggamma(Float64(mode) + 1))
    bias = p * _emccd_clipping_bias(mode, f)
    probability = p
    if mode < cutoff
        for k in (mode + 1):cutoff
            probability *= λ / k
            bias += probability * _emccd_clipping_bias(k, f)
        end
    end
    probability = p
    for k in (mode - 1):-1:1
        probability *= (k + 1) / λ
        bias += probability * _emccd_clipping_bias(k, f)
    end
    # b(k) ≤ f*k*a^k/sqrt(2π), a=exp(-1/(2f²)). Exponential tilting
    # gives E[K*a^K; K>cutoff] = λ*a*exp(λ*(a-1))*P(Pois(λ*a)≥cutoff).
    loga = -inv(f)^2 / 2
    tilted_mean = λ * exp(loga)
    logtail = tilted_mean < cutoff && tilted_mean > 0 ?
        -tilted_mean + cutoff * (1 + log(tilted_mean) - log(cutoff)) : 0.0
    logbound = log(gain) + log(f) - log(2π) / 2 + log(λ) + loga +
        λ * expm1(loga) + logtail
    # Keep a positive upper envelope when the evaluated exponential underflows.
    bound = max(floatmin(Float64), exp(logbound))
    return (; mean_electrons=gain * (λ + bias), truncation_bound_electrons=bound)
end
