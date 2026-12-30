function ensure_latent_buffer!(det::Detector)
    if size(det.state.latent_buffer) != size(det.products.frame)
        det.state.latent_buffer = similar(det.products.frame, size(det.products.frame)...)
        fill!(det.state.latent_buffer, zero(eltype(det.state.latent_buffer)))
    end
    return det.state.latent_buffer
end

apply_signal_defects!(::NullDetectorDefectModel, det::Detector, exposure_duration::Real) = det.products.frame
apply_dark_defects!(::NullDetectorDefectModel, det::Detector, exposure_duration) = det.products.frame

function apply_signal_defects!(model::PixelResponseNonuniformity, det::Detector, exposure_duration::Real)
    _require_detector_defect_shape(model, size(det.products.frame))
    det.products.frame .*= model.gain_map
    return det.products.frame
end

apply_dark_defects!(::PixelResponseNonuniformity, det::Detector, exposure_duration) = det.products.frame
apply_signal_defects!(::DarkSignalNonuniformity, det::Detector, exposure_duration::Real) = det.products.frame

function apply_dark_defects!(model::DarkSignalNonuniformity, det::Detector, exposure_duration)
    _require_detector_defect_shape(model, size(det.products.frame))
    det.products.frame .+= model.dark_map .* exposure_duration
    return det.products.frame
end

function apply_signal_defects!(model::BadPixelMask, det::Detector, exposure_duration::Real)
    _require_detector_defect_shape(model, size(det.products.frame))
    throughput = model.throughput
    throughput == one(throughput) && return det.products.frame
    det.products.frame .= ifelse.(model.mask, throughput .* det.products.frame, det.products.frame)
    return det.products.frame
end

apply_dark_defects!(::BadPixelMask, det::Detector, exposure_duration) = det.products.frame

function apply_signal_defects!(model::CompositeDetectorDefectModel, det::Detector, exposure_duration::Real)
    foreach(stage -> apply_signal_defects!(stage, det, exposure_duration), model.stages)
    return det.products.frame
end

function apply_dark_defects!(model::CompositeDetectorDefectModel, det::Detector, exposure_duration)
    foreach(stage -> apply_dark_defects!(stage, det, exposure_duration), model.stages)
    return det.products.frame
end

apply_frame_nonlinearity!(::NullFrameNonlinearity, det::Detector) = det.products.frame

function apply_frame_nonlinearity!(model::SaturatingFrameNonlinearity, det::Detector)
    coeff = model.coefficient
    coeff <= zero(coeff) && return det.products.frame
    @. det.products.frame = det.products.frame / (1 + coeff * det.products.frame)
    return det.products.frame
end

apply_sensor_persistence!(::AbstractFrameSensor, det::Detector, exposure_duration::Real) = det.products.frame
update_sensor_persistence!(::AbstractFrameSensor, det::Detector, exposure_duration::Real) = det.products.frame

function detector_host_buffer!(det::Detector, ::Type{T}, dims::Tuple{Int,Int}) where {T<:AbstractFloat}
    host = det.workspace.noise_buffer_host
    if size(host) != dims
        host = Matrix{T}(undef, dims...)
        det.workspace.noise_buffer_host = host
    end
    return host
end

function detector_host_frame!(det::Detector, frame::AbstractMatrix{T}) where {T<:AbstractFloat}
    host = detector_host_buffer!(det, T, size(frame))
    copyto!(host, frame)
    return host
end

function poisson_noise_frame!(det::Detector, rng::AbstractRNG, img::AbstractArray{<:AbstractFloat})
    strategy = _frame_noise_strategy(execution_style(img), poisson_noise!, rng, img)
    return _poisson_noise_frame!(strategy, det, rng, img)
end

_poisson_noise_frame!(::DetectorDirectStrategy, det, rng, img) = poisson_noise!(rng, img)
_poisson_noise_frame!(::DetectorEnqueuedNoise, det, rng::_PreparedCounterRNG, img) =
    poisson_noise_async!(execution_style(img), rng, img)

function _poisson_noise_frame!(::DetectorHostMirrorStrategy, det, rng, img)
    host = _host_noise_buffer!(det, img)
    copyto!(host, img)
    _poisson_noise!(ScalarCPUStyle(), rng, host)
    return copyto!(img, host)
end

function randn_frame_noise!(det::Detector, rng::AbstractRNG, out::AbstractArray{<:AbstractFloat})
    strategy = _frame_noise_strategy(execution_style(out), randn!, rng, out)
    return _randn_frame_noise!(strategy, det, rng, out)
end

_randn_frame_noise!(::DetectorDirectStrategy, det, rng, out) = randn_backend!(rng, out)
_randn_frame_noise!(::DetectorEnqueuedNoise, det, rng::_PreparedCounterRNG, out) =
    randn_backend_async!(execution_style(out), rng, out)

function _randn_frame_noise!(::DetectorHostMirrorStrategy, det, rng, out)
    host = _host_noise_buffer!(det, out)
    randn!(rng, host)
    return copyto!(out, host)
end

_host_noise_buffer!(det, img::AbstractMatrix{T}) where {T} =
    detector_host_buffer!(det, T, size(img))

function capture_signal!(det::Detector{NoiseNone},
    photon_arrival_rate::AbstractMatrix{T}, rng::AbstractRNG,
    exposure_duration::Real) where {T}
    capture_signal_pipeline!(det, photon_arrival_rate, rng, exposure_duration)
    return nothing
end
function capture_signal!(det::Detector{NoiseNone},
    photon_arrival_rate::AbstractMatrix{T}, rng::AbstractRNG,
    exposure_duration::Real, qe) where {T}
    capture_signal_pipeline!(det, photon_arrival_rate, rng, exposure_duration,
        qe)
    return nothing
end

function capture_signal!(det::Detector{NoisePhoton},
    photon_arrival_rate::AbstractMatrix{T}, rng::AbstractRNG,
    exposure_duration::Real) where {T}
    capture_signal_pipeline!(det, photon_arrival_rate, rng, exposure_duration)
    return nothing
end
function capture_signal!(det::Detector{NoisePhoton},
    photon_arrival_rate::AbstractMatrix{T}, rng::AbstractRNG,
    exposure_duration::Real, qe) where {T}
    capture_signal_pipeline!(det, photon_arrival_rate, rng, exposure_duration,
        qe)
    return nothing
end

function capture_signal!(det::Detector{<:NoiseReadout},
    photon_arrival_rate::AbstractMatrix{T}, rng::AbstractRNG,
    exposure_duration::Real) where {T}
    capture_signal_pipeline!(det, photon_arrival_rate, rng, exposure_duration)
    return nothing
end
function capture_signal!(det::Detector{<:NoiseReadout},
    photon_arrival_rate::AbstractMatrix{T}, rng::AbstractRNG,
    exposure_duration::Real, qe) where {T}
    capture_signal_pipeline!(det, photon_arrival_rate, rng, exposure_duration,
        qe)
    return nothing
end

function capture_signal!(det::Detector{<:NoisePhotonReadout},
    photon_arrival_rate::AbstractMatrix{T}, rng::AbstractRNG,
    exposure_duration::Real) where {T}
    capture_signal_pipeline!(det, photon_arrival_rate, rng, exposure_duration)
    return nothing
end
function capture_signal!(det::Detector{<:NoisePhotonReadout},
    photon_arrival_rate::AbstractMatrix{T}, rng::AbstractRNG,
    exposure_duration::Real, qe) where {T}
    capture_signal_pipeline!(det, photon_arrival_rate, rng, exposure_duration,
        qe)
    return nothing
end

apply_background_flux!(::NoBackground, det::Detector, rng::AbstractRNG, exposure_duration::Real) = det.products.frame

function apply_background_flux!(background::ScalarBackground, det::Detector, rng::AbstractRNG, exposure_duration::Real)
    return add_poisson_rate!(det.products.frame, det, rng, background.level * exposure_duration)
end

function apply_background_flux!(background::BackgroundFrame, det::Detector, rng::AbstractRNG, exposure_duration::Real)
    _require_background_flux_shape(background, size(det.products.frame))
    copyto!(det.workspace.noise_buffer, background.map)
    det.workspace.noise_buffer .*= exposure_duration
    poisson_noise_frame!(det, rng, det.workspace.noise_buffer)
    det.products.frame .+= det.workspace.noise_buffer
    return det.products.frame
end

function apply_dark_current!(det::Detector, rng::AbstractRNG, exposure_duration::Real)
    dark_signal = effective_dark_current(det) * effective_dark_current_duration(det.params.sensor, exposure_duration)
    return add_poisson_rate!(det.products.frame, det, rng, dark_signal)
end

sensor_saturation_limit(det::Detector) = sensor_saturation_limit(det.params.sensor, det)
sensor_saturation_limit(::AbstractFrameSensor, det::Detector) = det.params.full_well

function apply_saturation!(det::Detector)
    frame = det.products.frame
    full_well = sensor_saturation_limit(det)
    isnothing(full_well) && return frame
    return clamp_array!(frame, zero(eltype(frame)), full_well)
end

apply_sensor_statistics!(sensor::AbstractFrameSensor, det::Detector,
    rng::AbstractRNG, exposure_duration::Real) = det.products.frame

apply_pre_readout_gain!(::AbstractFrameSensor, det::Detector, rng::AbstractRNG) = det.products.frame
apply_post_readout_gain!(::AbstractFrameSensor, det::Detector) = det.products.frame
apply_detection_output!(::AbstractFrameSensor, det::Detector,
    rng::AbstractRNG) = det.products.frame
apply_charge_transfer!(::AbstractFrameSensor, det::Detector) = det.products.frame
reset_readout_products!(det::Detector) = (det.products.readout = NoFrameReadoutProducts(); det)

apply_readout_noise!(det::Detector{NoiseNone}, rng::AbstractRNG) = det.products.frame
apply_readout_noise!(det::Detector{NoisePhoton}, rng::AbstractRNG) = det.products.frame

function apply_readout_noise!(det::Detector{<:NoiseReadout}, rng::AbstractRNG)
    sigma = effective_readout_sigma(det.params.sensor, det.noise.sigma)
    return add_gaussian_noise!(det.products.frame, det, rng, sigma)
end

function apply_readout_noise!(det::Detector{<:NoisePhotonReadout}, rng::AbstractRNG)
    sigma = effective_readout_sigma(det.params.sensor, det.noise.sigma)
    return add_gaussian_noise!(det.products.frame, det, rng, sigma)
end

apply_sensor_readout_noise!(::AbstractFrameSensor, det::Detector,
    rng::AbstractRNG) = det.products.frame

@inline function _adc_parameters(::Type{T}, params) where {T}
    bits = params.bits
    bits === nothing && return nothing
    upper = T(_adc_max_code(bits))
    full_well = something(params.full_well)
    return (; full_well, upper, scale=upper / full_well)
end

@inline function _adc_value(value, adc)
    # Multiplication by the rounded conversion gain can miss the top code.
    return ifelse(value >= adc.full_well, adc.upper,
        clamp(value * adc.scale, zero(value), adc.upper))
end

function apply_quantization!(det::Detector, frame=det.products.frame)
    adc = _adc_parameters(eltype(frame), det.params)
    adc === nothing && return frame
    frame .= _adc_value.(frame, Ref(adc))
    return frame
end

subtract_background_map!(::NoBackground, det::Detector) = det.products.frame

function subtract_background_map!(background::ScalarBackground, det::Detector)
    det.products.frame .-= background.level
    return det.products.frame
end

function subtract_background_map!(background::BackgroundFrame, det::Detector)
    _require_background_map_shape(background, size(det.products.frame))
    det.products.frame .-= background.map
    return det.products.frame
end

readout_product_shape(det::Detector) = det.params.readout_window === nothing ?
    size(det.products.frame) :
    (length(det.params.readout_window.rows), length(det.params.readout_window.cols))

apply_readout_correction!(::NullFrameReadoutCorrection, frame::AbstractMatrix) = frame

function _reference_pixel_bias(model::ReferencePixelCommonModeCorrection, frame::AbstractMatrix{T}) where {T}
    n, m = size(frame)
    n_edge_rows = min(model.edge_rows, n)
    n_edge_cols = min(model.edge_cols, m)
    total = zero(T)
    count = 0
    if n_edge_rows > 0
        total += sum(@view(frame[1:n_edge_rows, :]))
        count += n_edge_rows * m
        if n > n_edge_rows
            total += sum(@view(frame[n - n_edge_rows + 1:n, :]))
            count += n_edge_rows * m
        end
    end
    row_lo = n_edge_rows + 1
    row_hi = n - n_edge_rows
    if n_edge_cols > 0 && row_lo <= row_hi
        total += sum(@view(frame[row_lo:row_hi, 1:n_edge_cols]))
        count += (row_hi - row_lo + 1) * n_edge_cols
        if m > n_edge_cols
            total += sum(@view(frame[row_lo:row_hi, m - n_edge_cols + 1:m]))
            count += (row_hi - row_lo + 1) * n_edge_cols
        end
    end
    count > 0 || return zero(T)
    return total / T(count)
end

function _row_reference_bias(edge_cols::Int, row::AbstractVector{T}) where {T}
    n = length(row)
    n_edge = min(edge_cols, n)
    total = zero(T)
    count = 0
    if n_edge > 0
        total += sum(@view(row[1:n_edge]))
        count += n_edge
        if n > n_edge
            total += sum(@view(row[n - n_edge + 1:n]))
            count += n_edge
        end
    end
    count > 0 || return zero(T)
    return total / T(count)
end

function _column_reference_bias(edge_rows::Int, col::AbstractVector{T}) where {T}
    n = length(col)
    n_edge = min(edge_rows, n)
    total = zero(T)
    count = 0
    if n_edge > 0
        total += sum(@view(col[1:n_edge]))
        count += n_edge
        if n > n_edge
            total += sum(@view(col[n - n_edge + 1:n]))
            count += n_edge
        end
    end
    count > 0 || return zero(T)
    return total / T(count)
end

function _output_reference_bias(model::ReferenceOutputCommonModeCorrection, block::AbstractMatrix{T}) where {T}
    n, m = size(block)
    n_edge_rows = min(model.edge_rows, n)
    n_edge_cols = min(model.edge_cols, m)
    total = zero(T)
    count = 0
    if n_edge_rows > 0
        total += sum(@view(block[1:n_edge_rows, :]))
        count += n_edge_rows * m
        if n > n_edge_rows
            total += sum(@view(block[n - n_edge_rows + 1:n, :]))
            count += n_edge_rows * m
        end
    end
    row_lo = n_edge_rows + 1
    row_hi = n - n_edge_rows
    if n_edge_cols > 0 && row_lo <= row_hi
        total += sum(@view(block[row_lo:row_hi, 1:n_edge_cols]))
        count += (row_hi - row_lo + 1) * n_edge_cols
        if m > n_edge_cols
            total += sum(@view(block[row_lo:row_hi, m - n_edge_cols + 1:m]))
            count += (row_hi - row_lo + 1) * n_edge_cols
        end
    end
    count > 0 || return zero(T)
    return total / T(count)
end

function apply_readout_correction!(model::ReferencePixelCommonModeCorrection, frame::AbstractMatrix)
    frame .-= _reference_pixel_bias(model, frame)
    return frame
end

function apply_readout_correction!(model::ReferenceRowCommonModeCorrection, frame::AbstractMatrix)
    for row_idx in axes(frame, 1)
        row = @view(frame[row_idx, :])
        row .-= _row_reference_bias(model.edge_cols, row)
    end
    return frame
end

function apply_readout_correction!(model::ReferenceColumnCommonModeCorrection, frame::AbstractMatrix)
    for col_idx in axes(frame, 2)
        col = @view(frame[:, col_idx])
        col .-= _column_reference_bias(model.edge_rows, col)
    end
    return frame
end

function apply_readout_correction!(model::ReferenceOutputCommonModeCorrection, frame::AbstractMatrix)
    n_cols = size(frame, 2)
    for col_lo in 1:model.output_cols:n_cols
        col_hi = min(col_lo + model.output_cols - 1, n_cols)
        block = @view(frame[:, col_lo:col_hi])
        block .-= _output_reference_bias(model, block)
    end
    return frame
end

function apply_readout_correction!(model::CompositeFrameReadoutCorrection, frame::AbstractMatrix)
    for stage in model.stages
        apply_readout_correction!(stage, frame)
    end
    return frame
end

function apply_readout_correction!(model::AbstractFrameReadoutCorrectionModel, cube::AbstractArray{T,3}) where {T}
    for k in axes(cube, 3)
        apply_readout_correction!(model, @view(cube[:, :, k]))
    end
    return cube
end

function _apply_readout_correction!(::DetectorDirectStrategy, model::AbstractFrameReadoutCorrectionModel,
    frame::AbstractMatrix{T}, det::Detector) where {T<:AbstractFloat}
    return _apply_readout_correction!(execution_style(frame), model, frame, det)
end

function _apply_readout_correction!(::DetectorDirectStrategy, model::AbstractFrameReadoutCorrectionModel,
    cube::AbstractArray{T,3}, det::Detector) where {T<:AbstractFloat}
    return apply_readout_correction!(model, cube)
end

function _detector_readout_scratch!(det::Detector, frame::AbstractMatrix{T}) where {T<:AbstractFloat}
    if size(det.workspace.noise_buffer) != size(frame)
        det.workspace.noise_buffer = similar(det.workspace.noise_buffer, size(frame)...)
        fill!(det.workspace.noise_buffer, zero(eltype(det.workspace.noise_buffer)))
    end
    return det.workspace.noise_buffer
end

function _apply_readout_correction!(::ScalarCPUStyle, model::AbstractFrameReadoutCorrectionModel,
    frame::AbstractMatrix{T}, det::Detector) where {T<:AbstractFloat}
    return apply_readout_correction!(model, frame)
end

function _apply_readout_correction!(style::AcceleratorStyle, model::AbstractFrameReadoutCorrectionModel,
    frame::AbstractMatrix{T}, det::Detector) where {T<:AbstractFloat}
    if supports_batched_readout_correction(model)
        scratch = _detector_readout_scratch!(det, frame)
        frame_cube = reshape(frame, 1, size(frame, 1), size(frame, 2))
        scratch_cube = reshape(scratch, 1, size(scratch, 1), size(scratch, 2))
        _batched_apply_readout_correction!(style, model, frame_cube, scratch_cube)
        return frame
    end
    return apply_readout_correction!(model, frame)
end

function _apply_readout_correction!(::DetectorHostMirrorStrategy, model::AbstractFrameReadoutCorrectionModel,
    frame::AbstractMatrix{T}, det::Detector) where {T<:AbstractFloat}
    host = detector_host_frame!(det, frame)
    apply_readout_correction!(model, host)
    copyto!(frame, host)
    return frame
end

function _apply_readout_correction!(strategy::DetectorHostMirrorStrategy, model::AbstractFrameReadoutCorrectionModel,
    cube::AbstractArray{T,3}, det::Detector) where {T<:AbstractFloat}
    for b in axes(cube, 1)
        _apply_readout_correction!(strategy, model, @view(cube[b, :, :]), det)
    end
    return cube
end

function apply_readout_correction!(model::AbstractFrameReadoutCorrectionModel, frame::AbstractArray{T}, det::Detector) where {T<:AbstractFloat}
    strategy = _readout_correction_strategy(execution_style(frame), model)
    return _apply_readout_correction!(strategy, model, frame, det)
end

apply_readout_correction!(::NullFrameReadoutCorrection, frame::AbstractArray{T},
    ::Detector) where {T<:AbstractFloat} = frame

finalize_readout_products!(::AbstractFrameSensor, det::Detector, rng::AbstractRNG, exposure_duration::Real) =
    reset_readout_products!(det)

function _finalize_capture!(::AbstractFrameSensor, det::Detector, rng::AbstractRNG,
    exposure_duration::Real)
    return finalize_readout_pipeline!(det, rng, exposure_duration)
end

function finalize_capture!(det::Detector, rng::AbstractRNG, exposure_duration::Real)
    return _finalize_capture!(det.params.sensor, det, rng, exposure_duration)
end

function _finalize_incremental_capture!(::AbstractFrameSensor, det::Detector,
    rng::AbstractRNG, exposure_duration::Real)
    return finalize_readout_pipeline!(det, rng, exposure_duration,
        zero(exposure_duration))
end

function finalize_incremental_capture!(det::Detector, rng::AbstractRNG,
    exposure_duration::Real)
    return _finalize_incremental_capture!(det.params.sensor, det, rng,
        exposure_duration)
end

validated_temporal_frame(frame::AbstractMatrix) = frame
validated_temporal_frame(frame) =
    throw(InvalidConfiguration("FunctionFrameSource must return an AbstractMatrix"))

function initial_temporal_frame(source::FunctionFrameSource, det::Detector,
    sample_offset_s, exposure_duration)
    return validated_temporal_frame(source.f(sample_offset_s))
end

function initial_temporal_frame(source::InPlaceFrameSource, det::Detector,
    sample_offset_s, exposure_duration)
    frame = ensure_temporal_buffer!(det, source.frame_size)
    sample_frame!(frame, source, sample_offset_s)
    return frame
end

function initial_temporal_frame(source::FunctionExposureFrameSource,
    det::Detector, start_offset_s, exposure_duration)
    return validated_temporal_frame(source.f(start_offset_s,
        exposure_duration))
end

function initial_temporal_frame(source::InPlaceExposureFrameSource,
    det::Detector, start_offset_s, exposure_duration)
    frame = ensure_temporal_buffer!(det, source.frame_size)
    sample_exposure_frame!(frame, source, start_offset_s,
        exposure_duration)
    return frame
end

function ensure_temporal_buffer!(det::Detector, dims::Tuple{Int,Int})
    if size(det.workspace.temporal_buffer) != dims
        det.workspace.temporal_buffer = similar(det.workspace.temporal_buffer, dims...)
    end
    return det.workspace.temporal_buffer
end

function capture_temporal_signal!(det::Detector, source::AbstractTemporalFrameSource, first_frame::AbstractMatrix,
    rng::AbstractRNG, exposure_duration::Real, ::GlobalShutter)
    capture_signal_pipeline!(det, first_frame, rng, exposure_duration)
    return det.products.frame
end

rolling_exposure_start_offset_s(::RollingExposure, line_index, line_duration, exposure_duration, ::Type{T}) where {T<:AbstractFloat} =
    T(line_index) * T(line_duration)
rolling_exposure_duration(::RollingExposure, line_index, line_duration, exposure_duration, ::Type{T}) where {T<:AbstractFloat} =
    T(exposure_duration)
rolling_exposure_start_offset_s(::GlobalResetExposure, line_index, line_duration, exposure_duration, ::Type{T}) where {T<:AbstractFloat} =
    zero(T)
rolling_exposure_duration(::GlobalResetExposure, line_index, line_duration, exposure_duration, ::Type{T}) where {T<:AbstractFloat} =
    T(exposure_duration) + T(line_index) * T(line_duration)

function capture_temporal_signal!(det::Detector, source::AbstractTemporalFrameSource, first_frame::AbstractMatrix,
    rng::AbstractRNG, exposure_duration::Real, timing::RollingShutter)
    fill_frame!(det, first_frame, exposure_duration)
    det.state.accum_buffer .= det.products.frame

    scratch = ensure_temporal_buffer!(det, size(first_frame))
    n_rows = size(det.products.frame, 1)
    group_size = timing.row_group_size
    value_type = eltype(det.products.frame)
    for row_lo in (firstindex(det.products.frame, 1) + group_size):group_size:n_rows
        row_hi = min(row_lo + group_size - 1, n_rows)
        line_index = div(row_lo - 1, group_size)
        sample_offset_s = rolling_exposure_start_offset_s(timing.exposure_mode, line_index, timing.line_duration, exposure_duration, value_type)
        group_exposure = rolling_exposure_duration(timing.exposure_mode, line_index, timing.line_duration, exposure_duration, value_type)
        sample_exposure_frame!(scratch, source, sample_offset_s, group_exposure)
        fill_frame!(det, scratch, group_exposure)
        @views det.state.accum_buffer[row_lo:row_hi, :] .= det.products.frame[row_lo:row_hi, :]
    end

    return _finish_rolling_signal!(det, det.state.accum_buffer, rng, exposure_duration)
end

function _finish_rolling_signal!(det, charge, rng, exposure_duration)
    det.products.frame .= charge
    apply_signal_defects!(det.params.defect_model, det, exposure_duration)
    apply_sensor_persistence!(det.params.sensor, det, exposure_duration)
    photon_noise_enabled(det) && poisson_noise_frame!(det, rng, det.products.frame)
    return det.products.frame
end

_finalize_temporal!(det, rng, duration, ::GlobalShutter) =
    finalize_capture!(det, rng, duration)

function _finalize_temporal!(det, rng, duration, ::RollingShutter{T,RollingExposure}) where {T}
    apply_background_flux!(det.background_flux, det, rng, duration)
    return finalize_capture!(det, rng, duration)
end

_add_band_charge!(det, rng, ::NoBackground, durations) = nothing
_add_band_charge!(det, rng, background::ScalarBackground, durations) =
    _add_band_charge!(det, rng, background.level, durations)

function _add_band_charge!(det, rng, background::BackgroundFrame, durations)
    _require_background_flux_shape(background, size(durations))
    return _add_band_charge!(det, rng, background.map, durations)
end

function _add_band_charge!(det, rng, rate::Union{Real,AbstractMatrix}, durations)
    rate isa Real && rate <= zero(rate) && return nothing
    buffer = det.workspace.noise_buffer
    buffer .= rate .* durations
    poisson_noise_frame!(det, rng, buffer)
    det.products.frame .+= buffer
    return nothing
end

function _finalize_temporal!(det, rng, duration,
    timing::RollingShutter{T,GlobalResetExposure}) where {T}
    # CMOS alone supports rolling timing. The integrated signal has already
    # been copied out, so reuse its buffer for per-pixel exposure seconds.
    durations = det.state.accum_buffer
    rows = timing.row_group_size
    for lo in 1:rows:size(durations, 1)
        hi = min(lo + rows - 1, size(durations, 1))
        dt = rolling_exposure_duration(timing.exposure_mode, div(lo - 1, rows),
            timing.line_duration, duration, eltype(durations))
        fill!(view(durations, lo:hi, :), dt)
    end
    _add_band_charge!(det, rng, det.background_flux, durations)
    _add_band_charge!(det, rng, effective_dark_current(det), durations)
    apply_dark_defects!(det.params.defect_model, det, durations)
    apply_sensor_statistics!(det.params.sensor, det, rng, duration)
    finalize_charge_transport!(det, rng)
    return finalize_electronics!(det, rng, duration)
end

# A wide ADC endpoint can round up to 2^bits in the floating frame. Clamp
# the final integer store to the code width, even in a wider container.
@inline function _integer_output_limit(::Type{U}, bits) where {U<:Integer}
    bits === nothing && return typemax(U)
    return U(min(typemax(U), _adc_max_code(bits)))
end

_write_output!(::DetectorDirectStrategy, det::Detector, output::AbstractMatrix,
    source::AbstractMatrix) = copyto!(output, source)

function _write_output!(::DetectorDirectStrategy, det::Detector,
    output::AbstractMatrix{U}, source::AbstractMatrix) where {U<:Integer}
    upper = _integer_output_limit(U, det.params.bits)
    return _write_integer_output!(execution_style(output), output, source, upper)
end

function _write_output!(::DetectorHostMirrorStrategy, det::Detector,
    output::AbstractMatrix, source::AbstractMatrix)
    frame_host = detector_host_frame!(det, det.products.frame)
    window = det.params.readout_window
    source_host = window === nothing ? frame_host :
        @view(frame_host[window.rows, window.cols])
    output_host = det.workspace.output_buffer_host
    output_host === nothing && throw(InvalidConfiguration(
        "Detector host-mirror output requires a host output buffer"))
    _write_output!(DetectorDirectStrategy(), det, output_host, source_host)
    copyto!(output, output_host)
    return output
end

function write_output!(det::Detector)
    window = det.params.readout_window
    output = det.products.output_buffer
    if output === nothing
        window === nothing && return det.products.frame
        throw(InvalidConfiguration("Detector readout_window requires an allocated output buffer"))
    end
    strategy = _frame_output_strategy(execution_style(output), output, det.params, det.products.frame)
    if window === nothing
        return _write_output!(strategy, det, output, det.products.frame)
    end
    return _write_output!(strategy, det, output,
        @view(det.products.frame[window.rows, window.cols]))
end

@inline function require_whole_capture_idle(det::Detector)
    iszero(det.state.integrated_time) && det.state.readout_ready ||
        throw(InvalidConfiguration(
            "cannot start a whole detector exposure while an incremental " *
            "exposure is pending; complete it with integration_duration or call " *
            "reset_integration!"))
    return nothing
end

@inline function completed_whole_capture_output!(det::Detector)
    output = write_output!(det)
    det.state.integrated_time = zero(det.state.integrated_time)
    det.state.readout_ready = true
    return output
end

function capture_with_quantum_efficiency!(det::Detector,
    photon_arrival_rate::AbstractMatrix{T}, quantum_efficiency::Real,
    rng::AbstractRNG) where {T}
    require_whole_capture_idle(det)
    exposure_duration = det.params.exposure_duration
    capture_signal!(det, photon_arrival_rate, rng, exposure_duration,
        quantum_efficiency)
    finalize_capture!(det, rng, exposure_duration)
    advance_thermal!(det, exposure_duration)
    return completed_whole_capture_output!(det)
end

"""
    capture!(detector, photon_arrival_rate, rng)
    capture!(detector, photon_arrival_rate; rng)

Omitting `rng` advances the detector's own stream, initially seeded with zero.
Pass a retained generator for an independent seed or to control replay.
Explicit draws leave the detector's default stream unchanged.

Legacy matrix acquisition path. Each matrix value is interpreted as a
cell-integrated photon-arrival rate on the input optical grid. The detector
applies its configured exposure duration exactly once. Use
`prepare_detector_acquisition` with an `IntensityMap` when geometry,
radiometry, backend, and device contracts must be checked explicitly.
"""
function capture!(det::Detector, photon_arrival_rate::AbstractMatrix{T},
    rng::AbstractRNG) where {T}
    return capture_with_quantum_efficiency!(det, photon_arrival_rate,
        det.params.qe, rng)
end

function capture!(det::Detector, photon_arrival_rate::AbstractMatrix{T},
    src::AbstractSource, rng::AbstractRNG) where {T}
    require_whole_capture_idle(det)
    return capture_with_quantum_efficiency!(det, photon_arrival_rate,
        effective_qe(det, src, eltype(det.products.frame)), rng)
end

function capture!(det::Detector, photon_arrival_rate::AbstractMatrix{T},
    src::AbstractSource;
    rng::AbstractRNG=det.state.rng) where {T}
    return capture!(det, photon_arrival_rate, src, rng)
end

function capture!(det::Detector, source::AbstractTemporalFrameSource, rng::AbstractRNG)
    require_whole_capture_idle(det)
    exposure_duration = det.params.exposure_duration
    first_frame = initial_temporal_frame(source, det,
        zero(eltype(det.products.frame)), exposure_duration)
    capture_temporal_signal!(det, source, first_frame, rng, exposure_duration,
        det.params.timing_model)
    _finalize_temporal!(det, rng, exposure_duration, det.params.timing_model)
    advance_thermal!(det, exposure_duration)
    return completed_whole_capture_output!(det)
end

function capture!(det::Detector, source::AbstractTemporalFrameSource;
    rng::AbstractRNG=det.state.rng)
    return capture!(det, source, rng)
end

"""
    capture_incremental!(detector, photon_arrival_rate, rng, integration_duration,
        quantum_efficiency=detector.params.qe)

Accumulate one positive `integration_duration` in seconds from a cell-integrated
photon-arrival-rate matrix. This frame-step convenience finalizes automatically
when the configured exposure duration is reached. `integration_duration`
is neither an absolute timestamp nor the period between consecutive samples;
scheduled detector events own their timestamps and completion semantics.
"""
function capture_incremental!(det::Detector, photon_arrival_rate::AbstractMatrix,
    rng::AbstractRNG, integration_duration::Real, qe=det.params.qe)
    if !iszero(det.state.integrated_time) || !det.state.readout_ready
        size(photon_arrival_rate) == size(det.workspace.presampling_buffer) ||
            throw(DimensionMismatchError(
                "incremental detector input dimensions cannot change while " *
                "an exposure is pending"))
    end
    prepare_detector_buffers!(det, size(photon_arrival_rate))
    T = eltype(det.products.frame)
    dt = T(integration_duration)
    isfinite(dt) && dt > zero(T) || throw(InvalidConfiguration(
        "integration_duration must be finite and > 0"))
    remaining = det.params.exposure_duration - det.state.integrated_time
    tolerance = T(8) * eps(det.params.exposure_duration)
    dt <= remaining + tolerance || throw(InvalidConfiguration(
        "integration_duration exceeds the remaining detector exposure " *
        "duration"))
    dt = min(dt, remaining)

    exposure_start = iszero(det.state.integrated_time)
    exposure_start && fill!(det.state.accum_buffer,
        zero(eltype(det.state.accum_buffer)))
    capture_signal_pipeline!(det, photon_arrival_rate, rng, dt, qe, exposure_start,
        det.params.exposure_duration)
    accumulate_incremental_charge_generation!(det, rng, dt)
    det.state.accum_buffer .+= det.products.frame
    det.state.integrated_time += dt
    advance_thermal!(det, dt)
    det.state.readout_ready = false
    if det.state.integrated_time + tolerance >= det.params.exposure_duration
        det.products.frame .= det.state.accum_buffer
        finalize_incremental_capture!(det, rng, det.state.integrated_time)
        fill!(det.state.accum_buffer, zero(eltype(det.state.accum_buffer)))
        det.state.integrated_time = zero(det.state.integrated_time)
        det.state.readout_ready = true
    end
    return write_output!(det)
end

function capture!(det::Detector, photon_arrival_rate::AbstractMatrix{T};
    rng::AbstractRNG=det.state.rng,
    integration_duration::Union{Nothing,Real}=nothing) where {T}
    if integration_duration === nothing
        return capture!(det, photon_arrival_rate, rng)
    end
    return capture_incremental!(det, photon_arrival_rate, rng,
        integration_duration)
end
