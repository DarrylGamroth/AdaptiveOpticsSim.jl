@kernel function _add_detector_poisson_rate_kernel!(frame, rate, seed, draw_sequence)
    index = @index(Global, Linear)
    if index <= length(frame)
        @inbounds frame[index] += _counter_poisson_sample(rate, seed, draw_sequence, index)
    end
end

@kernel function _sample_detector_photons_kernel!(frame, rate, scale, seed, draw_sequence)
    index = @index(Global, Linear)
    @inbounds begin
        expected = eltype(frame)(rate[index] * scale)
        frame[index] = _counter_poisson_sample(expected, seed, draw_sequence, index)
    end
end

@kernel function _add_detector_readout_noise_kernel!(frame, sigma, seed, draw_sequence)
    index = @index(Global, Linear)
    sample = _counter_normal_sample(eltype(frame), seed, draw_sequence, index)
    @inbounds frame[index] += sigma * sample
end

@kernel function _clamp_enqueued_detector_frame_kernel!(
    frame,
    lower,
    upper,
    count::Int,
)
    index = @index(Global, Linear)
    if index <= count
        @inbounds frame[index] = clamp(frame[index], lower, upper)
    end
end

@kernel function _multiply_enqueued_emccd_frame_kernel!(frame, gain, factor, seed, draw_sequence)
    index = @index(Global, Linear)
    noise = _counter_normal_sample(eltype(frame), seed, draw_sequence, index)
    @inbounds frame[index] = _clipped_gaussian_em(frame[index], gain, factor, noise)
end

@kernel function _write_detector_frame_kernel!(output, frame, integer_output, gain, adc)
    index = @index(Global, Linear)
    @inbounds begin
        # Keep the gain and ADC multiplications in the same order as capture!.
        value = frame[index] * gain
        if adc !== nothing
            value = clamp(value * adc.scale, zero(value), adc.upper)
        end
        frame[index] = value
        if integer_output === nothing
            output[index] = value
        else
            # Admission proves that the ADC range fits both output types.
            sample = unsafe_trunc(eltype(integer_output), round(value))
            integer_output[index] = sample
            output[index] = sample
        end
    end
end

@inline _supports_enqueued_detector_sensor(::AbstractFrameSensor) = false

@inline _supports_enqueued_detector_sensor(
    ::InGaAsSensor{T,NullPersistence},
) where {T<:AbstractFloat} = true

@inline _supports_enqueued_detector_sensor(
    ::CCDSensor{T,SingleRead},
) where {T<:AbstractFloat} = true

@inline _supports_enqueued_detector_sensor(
    ::CMOSSensor{
        T,
        NullCMOSReadNoise,
        NullCMOSOutputModel,
        GlobalShutter,
    },
) where {T<:AbstractFloat} = true

@inline _supports_enqueued_detector_sensor(
    ::EMCCDSensor{
        T,
        M,
        LinearEMMode,
        EMOutput,
        SequentialAcquisition,
    },
) where {
    T<:AbstractFloat,
    M<:ClippedGaussianMultiplicationApproximation,
} = true

# Only correlated CMOS readout consumes the detector's random scratch.
_supports_detector_scratch(sensor, scratch, frame) = true
function _supports_detector_scratch(sensor::CMOSSensor, scratch, frame)
    iszero(sensor.column_readout_sigma) && iszero(sensor.row_readout_sigma) && return true
    return size(scratch) == size(frame) && eltype(scratch) === eltype(frame) &&
        compute_device(scratch) == compute_device(frame)
end

@inline _supports_enqueued_detector_models(args...) = false

@inline function _supports_enqueued_detector_models(
    ::NullFrameResponse,
    ::NullChargeCoupling,
    ::NullDetectorDefectModel,
    ::GlobalShutter,
    ::NullFrameReadoutCorrection,
    ::NullFrameNonlinearity,
    ::NullDetectorThermalModel,
    ::NoBackground,
    ::NoBackground,
    ::NoFrameReadoutProducts,
)
    return true
end

@inline _supports_enqueued_detector_output(
    ::Nothing,
    bits::Union{Nothing,Int},
    ::Type{<:AbstractFloat},
) = true
# The fused store converts with unsafe_trunc after rounding. Every ADC
# code must be representable both in the frame and in the destination.
@inline _supports_enqueued_detector_output(
    ::AbstractMatrix{T},
    bits::Int,
    ::Type{F},
) where {T<:Integer,F<:AbstractFloat} =
    0 < bits <= precision(F) && typemax(T) >= (UInt64(1) << bits) - 1
@inline _supports_enqueued_detector_output(output, bits, frame_type) = false

@inline function _supports_enqueued_detector_acquisition(
    prepared::PreparedDetectorAcquisition,
    rng::AbstractRNG,
    output,
)
    return false
end

@inline function _supports_enqueued_detector_acquisition(
    prepared::PreparedDetectorAcquisition,
    rng::_PreparedCounterRNG,
    output,
)
    frame = prepared.detector.products.frame
    sequence = rng.state.draw_sequence
    length(sequence) == 1 && compute_device(sequence) == compute_device(frame) || return false
    return _supports_enqueued_detector_acquisition(
        execution_style(frame),
        prepared,
        output,
    )
end

@inline function _supports_enqueued_detector_acquisition(
    ::AbstractExecutionStyle,
    prepared::PreparedDetectorAcquisition,
    output,
)
    return false
end

@inline function _supports_enqueued_detector_acquisition(
    ::AcceleratorStyle,
    prepared::PreparedDetectorAcquisition,
    output,
)
    detector = prepared.detector
    params = detector.params
    frame = detector.products.frame
    input = prepared.input.values
    detector_output = detector.products.output_buffer
    return params.psf_sampling == 1 &&
        params.binning == 1 &&
        params.readout_window === nothing &&
        size(input) == size(frame) == size(output) &&
        eltype(input) === eltype(frame) === eltype(output) &&
        compute_device(input) == compute_device(frame) ==
            compute_device(output) &&
        _supports_detector_scratch(params.sensor, detector.workspace.noise_buffer, frame) &&
        _supports_enqueued_detector_sensor(params.sensor) &&
        _supports_enqueued_detector_models(
            params.response_model,
            params.charge_coupling_model,
            params.defect_model,
            params.timing_model,
            params.correction_model,
            params.nonlinearity_model,
            params.thermal_model,
            detector.background_flux,
            detector.background_map,
            detector.products.readout,
        ) &&
        _supports_enqueued_detector_output(
            detector_output,
            params.bits,
            eltype(frame),
        ) &&
        (detector_output === nothing ||
            (size(detector_output) == size(frame) &&
                compute_device(detector_output) == compute_device(frame)))
end

@inline function _enqueue_detector_poisson_rate!(
    style::AcceleratorStyle,
    detector::Detector,
    rng::_PreparedCounterRNG,
    rate,
)
    frame = detector.products.frame
    value = eltype(frame)(rate)
    (value <= zero(value) || isempty(frame)) && return frame
    _queue_counter_draw!(style, rng)
    launch_kernel_async!(
        style,
        _add_detector_poisson_rate_kernel!,
        frame,
        value,
        rng.plan.seed,
        rng.state.draw_sequence;
        ndrange=length(frame),
    )
    return frame
end

@inline function _enqueue_detector_signal!(style, detector, rng, rate, scale)
    frame = detector.products.frame
    isempty(frame) && return frame
    if photon_noise_enabled(detector)
        _queue_counter_draw!(style, rng)
        launch_kernel_async!(style, _sample_detector_photons_kernel!, frame, rate,
            scale, rng.plan.seed, rng.state.draw_sequence; ndrange=length(frame))
    else
        launch_kernel_async!(style, _copy_scaled_frame_kernel!, frame, rate,
            scale, length(frame); ndrange=length(frame))
    end
    return frame
end

@inline function _enqueue_detector_sensor_statistics!(
    style::AcceleratorStyle,
    sensor::InGaAsSensor,
    detector::Detector,
    rng::_PreparedCounterRNG,
)
    return _enqueue_detector_poisson_rate!(style, detector, rng,
        effective_glow_rate(detector) * effective_sensor_glow_duration(
            sensor, detector.params.exposure_duration))
end

@inline function _enqueue_detector_sensor_statistics!(
    style::AcceleratorStyle,
    sensor::CCDSensor,
    detector::Detector,
    rng::_PreparedCounterRNG,
)
    return _enqueue_detector_poisson_rate!(
        style,
        detector,
        rng,
        effective_cic_per_frame(detector),
    )
end

@inline _enqueue_detector_sensor_statistics!(
    style::AcceleratorStyle,
    sensor::CMOSSensor,
    detector::Detector,
    rng::_PreparedCounterRNG,
) = detector.products.frame

@inline function _enqueue_detector_sensor_statistics!(
    style::AcceleratorStyle,
    sensor::EMCCDSensor,
    detector::Detector,
    rng::_PreparedCounterRNG,
)
    return _enqueue_detector_poisson_rate!(
        style,
        detector,
        rng,
        effective_cic_per_frame(detector),
    )
end

@inline function _enqueue_detector_clamp!(
    style::AcceleratorStyle,
    detector::Detector,
)
    frame = detector.products.frame
    upper = sensor_saturation_limit(detector)
    upper === nothing && return frame
    launch_kernel_async!(
        style,
        _clamp_enqueued_detector_frame_kernel!,
        frame,
        zero(eltype(frame)),
        eltype(frame)(upper),
        length(frame);
        ndrange=length(frame),
    )
    return frame
end

@inline function _enqueue_detector_scale!(
    style::AcceleratorStyle,
    detector::Detector,
    scale,
)
    frame = detector.products.frame
    value = eltype(frame)(scale)
    isone(value) && return frame
    launch_kernel_async!(
        style,
        _scale_packed_array_kernel!,
        frame,
        value,
        length(frame);
        ndrange=length(frame),
    )
    return frame
end

@inline _enqueue_detector_pre_readout_gain!(
    style::AcceleratorStyle,
    sensor::Union{CCDSensor,CMOSSensor,InGaAsSensor},
    detector::Detector,
    rng::_PreparedCounterRNG,
) = detector.products.frame

@inline function _enqueue_detector_pre_readout_gain!(
    style::AcceleratorStyle,
    sensor::EMCCDSensor{
        T,
        M,
        LinearEMMode,
        EMOutput,
        SequentialAcquisition,
    },
    detector::Detector,
    rng::_PreparedCounterRNG,
) where {
    T<:AbstractFloat,
    M<:ClippedGaussianMultiplicationApproximation,
}
    frame = detector.products.frame
    gain = eltype(frame)(detector.params.gain)
    factor = eltype(frame)(em_conditional_noise_factor(
        sensor.multiplication_model,
        sensor,
    ))
    factor <= zero(factor) &&
        return _enqueue_detector_scale!(style, detector, gain)
    isempty(frame) && return frame
    _queue_counter_draw!(style, rng)
    launch_kernel_async!(style, _multiply_enqueued_emccd_frame_kernel!, frame,
        gain, factor, rng.plan.seed, rng.state.draw_sequence; ndrange=length(frame))
    return frame
end

@inline _enqueue_detector_readout_noise!(style::AcceleratorStyle,
    detector::Detector{<:Union{NoiseNone,NoisePhoton}}, rng::_PreparedCounterRNG) =
    detector.products.frame

@inline function _enqueue_detector_readout_noise!(style::AcceleratorStyle,
    detector::Detector{<:Union{NoiseReadout,NoisePhotonReadout}}, rng::_PreparedCounterRNG)
    frame = detector.products.frame
    sigma = eltype(frame)(effective_readout_sigma(detector.params.sensor, detector.noise.sigma))
    (sigma <= zero(sigma) || isempty(frame)) && return frame
    _queue_counter_draw!(style, rng)
    launch_kernel_async!(style, _add_detector_readout_noise_kernel!, frame,
        sigma, rng.plan.seed, rng.state.draw_sequence; ndrange=length(frame))
    return frame
end

@inline _enqueue_detector_sensor_readout_noise!(
    style::AcceleratorStyle,
    sensor::Union{CCDSensor,EMCCDSensor,InGaAsSensor},
    detector::Detector,
    rng::_PreparedCounterRNG,
) = detector.products.frame

@inline function _enqueue_detector_sensor_readout_noise!(
    style::AcceleratorStyle,
    sensor::CMOSSensor,
    detector::Detector,
    rng::_PreparedCounterRNG,
)
    frame = detector.products.frame
    scratch = detector.workspace.noise_buffer
    n, m = size(frame)
    if sensor.column_readout_sigma > zero(sensor.column_readout_sigma)
        randn_backend_async!(style, rng, scratch)
        launch_kernel_async!(
            style,
            add_column_noise_kernel!,
            frame,
            scratch,
            sensor.column_readout_sigma,
            n,
            m;
            ndrange=(n, m),
        )
    end
    if sensor.row_readout_sigma > zero(sensor.row_readout_sigma)
        randn_backend_async!(style, rng, scratch)
        launch_kernel_async!(
            style,
            add_row_noise_kernel!,
            frame,
            scratch,
            sensor.row_readout_sigma,
            n,
            m;
            ndrange=(n, m),
        )
    end
    return frame
end

# EM gain has already been applied before readout.
@inline _post_readout_gain(::EMCCDSensor, gain) = one(gain)
@inline _post_readout_gain(::Union{CCDSensor,CMOSSensor,InGaAsSensor}, gain) = gain

@inline function _enqueue_detector_output!(style::AcceleratorStyle, detector::Detector, output)
    params = detector.params
    frame = detector.products.frame
    T = eltype(frame)
    gain = T(_post_readout_gain(params.sensor, params.gain))
    if params.bits === nothing && isone(gain)
        copyto_backend_async!(output, frame)
        return output
    end
    adc = if params.bits !== nothing
        upper = exp2(T(params.bits)) - one(T)
        (; scale=upper / something(params.full_well), upper)
    end
    launch_kernel_async!(style, _write_detector_frame_kernel!, output, frame,
        detector.products.output_buffer, gain, adc; ndrange=length(frame))
    return output
end

"""
Queue one admitted, fixed-address frame-detector acquisition without a device
completion boundary or host-state publication. This internal seam is narrower
than `capture!`: callers must first establish
`_supports_enqueued_detector_acquisition` and must publish completion only
after the owning device context reports success.
"""
function _enqueue_detector_acquisition!(
    prepared::PreparedDetectorAcquisition,
    rng::_PreparedCounterRNG,
    output,
)
    detector = prepared.detector
    params = detector.params
    frame = detector.products.frame
    style = execution_style(frame)
    scale = prepared.plan.quantum_efficiency * prepared.plan.rate_scale *
        params.exposure_duration
    _enqueue_detector_signal!(style, detector, rng, prepared.input.values, scale)
    dark_signal = effective_dark_current(detector) *
        effective_dark_current_duration(
            params.sensor,
            params.exposure_duration,
        )
    _enqueue_detector_poisson_rate!(style, detector, rng, dark_signal)
    _enqueue_detector_sensor_statistics!(style, params.sensor, detector, rng)
    _enqueue_detector_clamp!(style, detector)
    _enqueue_detector_pre_readout_gain!(style, params.sensor, detector, rng)
    _enqueue_detector_readout_noise!(style, detector, rng)
    _enqueue_detector_sensor_readout_noise!(
        style,
        params.sensor,
        detector,
        rng,
    )
    return _enqueue_detector_output!(style, detector, output)
end

@inline function _preflight_enqueued_detector_acquisition!(
    prepared::PreparedDetectorAcquisition,
)
    _require_prepared_whole_acquisition(prepared)
    return nothing
end

@inline function _complete_enqueued_detector_acquisition!(
    prepared::PreparedDetectorAcquisition,
)
    state = prepared.detector.state
    state.integrated_time = zero(state.integrated_time)
    state.readout_ready = true
    return nothing
end
