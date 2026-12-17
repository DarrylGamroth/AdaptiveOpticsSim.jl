"""Execution of a single detector stage on its supplied storage."""
abstract type AbstractDetectorExecutionStrategy end

"""Pass storage directly to the backend operation."""
struct DetectorDirectStrategy <: AbstractDetectorExecutionStrategy end
"""Use detector-owned host scratch for this stage."""
struct DetectorHostMirrorStrategy <: AbstractDetectorExecutionStrategy end
"""Queue counter noise on the current stream without a standalone wait."""
struct DetectorEnqueuedNoise <: AbstractDetectorExecutionStrategy end

# Marsaglia-Tsang unit-scale Gamma sampler shared by detector multiplication
# models. Shape values below one use the standard boosting identity.
@inline function _gamma_unit_scale(
    rng::AbstractRNG, shape::T) where {T<:AbstractFloat}
    if shape < one(T)
        return _gamma_unit_scale(rng, shape + one(T)) *
            rand(rng, T)^inv(shape)
    end

    d = shape - one(T) / T(3)
    c = inv(sqrt(T(9) * d))
    while true
        x = randn(rng, T)
        base = one(T) + c * x
        base <= zero(T) && continue
        v = base^3
        u = rand(rng, T)
        if u < one(T) - T(0.0331) * x^4 ||
            log(u) < T(0.5) * x^2 + d * (one(T) - v + log(v))
            return d * v
        end
    end
end

# Standalone stages may have different placement on the same detector.
# Captured acquisitions have their own stricter fixed-storage contract.
_frame_noise_strategy(style, sampler, rng, storage) = DetectorDirectStrategy()
_frame_output_strategy(style, output, params, frame) = DetectorDirectStrategy()
_readout_correction_strategy(::ScalarCPUStyle, model) = DetectorDirectStrategy()
_readout_correction_strategy(::AcceleratorStyle, model) =
    supports_batched_readout_correction(model) ? DetectorDirectStrategy() :
    DetectorHostMirrorStrategy()

@inline photon_noise_enabled(::Detector{NoiseNone}) = false
@inline photon_noise_enabled(::Detector{NoisePhoton}) = true
@inline photon_noise_enabled(::Detector{<:NoiseReadout}) = false
@inline photon_noise_enabled(::Detector{<:NoisePhotonReadout}) = true

@inline function prepare_signal_frame!(det::Detector,
    photon_arrival_rate::AbstractMatrix,
    exposure_duration::Real, qe, apply_persistence::Bool,
    persistence_exposure_duration::Real)
    fill_frame!(det, photon_arrival_rate, exposure_duration, qe)
    apply_signal_defects!(det.params.defect_model, det, exposure_duration)
    apply_persistence &&
        apply_sensor_persistence!(det.params.sensor, det,
            persistence_exposure_duration)
    return det.products.frame
end

@inline prepare_signal_frame!(det::Detector,
    photon_arrival_rate::AbstractMatrix,
    exposure_duration::Real, qe=det.params.qe) =
    prepare_signal_frame!(det, photon_arrival_rate, exposure_duration, qe,
        true, exposure_duration)

function add_poisson_rate!(dest::AbstractMatrix{T}, det::Detector, rng::AbstractRNG, rate) where {T<:AbstractFloat}
    rate_t = T(rate)
    rate_t <= zero(T) && return dest
    fill!(det.workspace.noise_buffer, rate_t)
    poisson_noise_frame!(det, rng, det.workspace.noise_buffer)
    dest .+= det.workspace.noise_buffer
    return dest
end

function add_gaussian_noise!(dest::AbstractMatrix{T}, det::Detector, rng::AbstractRNG, sigma) where {T<:AbstractFloat}
    sigma_t = T(sigma)
    sigma_t <= zero(T) && return dest
    randn_frame_noise!(det, rng, det.workspace.noise_buffer)
    dest .+= sigma_t .* det.workspace.noise_buffer
    return dest
end

function capture_signal_pipeline!(det::Detector,
    photon_arrival_rate::AbstractMatrix,
    rng::AbstractRNG, exposure_duration::Real, qe, apply_persistence::Bool,
    persistence_exposure_duration::Real)
    prepare_signal_frame!(det, photon_arrival_rate, exposure_duration, qe,
        apply_persistence, persistence_exposure_duration)
    photon_noise_enabled(det) && poisson_noise_frame!(det, rng, det.products.frame)
    apply_background_flux!(det.background_flux, det, rng, exposure_duration)
    return det.products.frame
end

capture_signal_pipeline!(det::Detector, photon_arrival_rate::AbstractMatrix,
    rng::AbstractRNG, exposure_duration::Real, qe=det.params.qe) =
    capture_signal_pipeline!(det, photon_arrival_rate, rng, exposure_duration,
        qe, true,
        exposure_duration)

@inline function apply_incremental_dark_current!(det::Detector,
    rng::AbstractRNG, exposure_duration::Real)
    rate = effective_dark_current(det) * exposure_duration
    return add_poisson_rate!(det.products.frame, det, rng, rate)
end

@inline apply_incremental_sensor_statistics!(::AbstractFrameSensor,
    det::Detector, rng::AbstractRNG, exposure_duration::Real) = det.products.frame

@inline function accumulate_incremental_charge_generation!(det::Detector,
    rng::AbstractRNG, exposure_duration::Real)
    # The current thermal state represents the start of this interval. Thermal
    # Evolution occurs after the interval is accumulated, so the elapsed
    # integration duration is the quadrature interval for temperature-dependent
    # generated charge.
    apply_incremental_dark_current!(det, rng, exposure_duration)
    apply_dark_defects!(det.params.defect_model, det, exposure_duration)
    apply_incremental_sensor_statistics!(det.params.sensor, det, rng,
        exposure_duration)
    return det.products.frame
end

function finalize_charge_generation!(det::Detector, rng::AbstractRNG,
    exposure_duration::Real)
    apply_dark_current!(det, rng, exposure_duration)
    apply_dark_defects!(det.params.defect_model, det, exposure_duration)
    apply_sensor_statistics!(det.params.sensor, det, rng, exposure_duration)
    return det.products.frame
end

function finalize_charge_transport!(det::Detector, rng::AbstractRNG)
    apply_frame_nonlinearity!(det.params.nonlinearity_model, det)
    apply_saturation!(det)
    apply_charge_transfer!(det.params.sensor, det)
    apply_pre_readout_gain!(det.params.sensor, det, rng)
    apply_charge_coupling!(det.params.charge_coupling_model, det)
    return det.products.frame
end

function finalize_electronics_without_persistence!(det::Detector,
    rng::AbstractRNG,
    exposure_duration::Real)
    apply_readout_noise!(det, rng)
    apply_sensor_readout_noise!(det.params.sensor, det, rng)
    apply_post_readout_gain!(det.params.sensor, det)
    apply_detection_output!(det.params.sensor, det, rng)
    finalize_readout_products!(det.params.sensor, det, rng, exposure_duration)
    apply_readout_correction!(det.params.correction_model, det.products.frame, det)
    apply_quantization!(det)
    subtract_background_map!(det.background_map, det)
    return det.products.frame
end

function finalize_electronics!(det::Detector, rng::AbstractRNG,
    exposure_duration::Real)
    finalize_electronics_without_persistence!(det, rng, exposure_duration)
    update_sensor_persistence!(det.params.sensor, det, exposure_duration)
    return det.products.frame
end

function finalize_readout_pipeline!(det::Detector, rng::AbstractRNG,
    exposure_duration::Real, charge_exposure_duration::Real)
    finalize_charge_generation!(det, rng, charge_exposure_duration)
    finalize_charge_transport!(det, rng)
    return finalize_electronics!(det, rng, exposure_duration)
end

finalize_readout_pipeline!(det::Detector, rng::AbstractRNG,
    exposure_duration::Real) =
    finalize_readout_pipeline!(det, rng, exposure_duration, exposure_duration)
