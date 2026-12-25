# The open bands are contiguous for both supported readout orders. Store one
# range per interval, independent of the number of overlapping bands or samples.
struct _RollingInterval
    rows::UnitRange{Int}
    start_s::Float64
    step_s::Float64
end

"""
    PreparedRollingExposure

A chronological shutter schedule bound to one prepared acquisition. Construct
with [`prepare_rolling_exposure`](@ref). The acquisition owns all frame storage.
"""
struct PreparedRollingExposure{A<:PreparedDetectorAcquisition}
    acquisition::A
    intervals::FixedSizeVectorDefault{_RollingInterval}
    samples_per_interval::Int

    function PreparedRollingExposure(acquisition::A, samples::Int) where {
        A<:PreparedDetectorAcquisition,
    }
        _require_prepared_whole_acquisition(acquisition)
        samples > 0 || throw(InvalidConfiguration("samples_per_interval must be positive"))
        det = acquisition.detector
        backend(det) == CPUBackend() || throw(UnsupportedAlgorithm(
            "prepared rolling exposures require a CPU detector"))
        Base.require_one_based_indexing(acquisition.input.values)
        intervals = _rolling_intervals(det.params.timing_model,
            acquisition.plan.frame_shape[1], det.params.exposure_duration, samples)
        return new{A}(acquisition, intervals, samples)
    end
end

_rolling_intervals(::AbstractFrameTimingModel, rows, duration, samples) =
    throw(InvalidConfiguration("prepared rolling exposures require RollingShutter"))

function _rolling_intervals(timing::RollingShutter{T}, rows, duration, samples) where {T}
    group = min(rows, timing.row_group_size)
    bands = cld(rows, group)
    line = Float64(timing.line_duration)
    exposure = Float64(duration)
    mode = timing.exposure_mode
    # A duration specified as a whole number of line periods can round
    # differently from a product (e.g. 0.3 and 3 * 0.1). Use a common clock
    # for coincident edges within one unit of the detector's time precision.
    periods = iszero(line) ? 0.0 : round(exposure / line)
    aligned = mode == RollingExposure() && 1 <= periods < bands &&
        abs(periods * line - exposure) <= eps(duration)
    last_close = exposure + (bands - 1) * line
    isfinite(T(last_close)) || throw(InvalidConfiguration(
        "rolling shutter end time must be finite"))

    intervals = _RollingInterval[]
    opened = closed = 0
    previous = 0.0
    while closed < bands
        # Merge the sorted opening and closing events. Both shutter modes
        # close band k at exposure + k * line (zero-based).
        opening = opened == bands ? Inf :
            rolling_exposure_start_offset_s(mode, opened, line, exposure, Float64)
        closing = aligned ? (closed + periods) * line : exposure + closed * line
        boundary = min(opening, closing)
        if previous < boundary && closed < opened
            step = (boundary - previous) / samples
            step > eps(boundary) && T(step) > zero(T) || throw(InvalidConfiguration(
                "rolling exposure time step is too small to resolve"))
            active = (closed * group + 1):min(opened * group, rows)
            push!(intervals, _RollingInterval(active, previous, step))
        end
        if closing == boundary
            closed < opened || throw(InvalidConfiguration(
                "rolling exposure end must follow its start"))
            closed += 1
        end
        opening == boundary && (opened += 1)
        previous = boundary
    end
    return FixedSizeVectorDefault(intervals)
end

"""
    prepare_rolling_exposure(acquisition; samples_per_interval=1)

Prepare CPU integration of time-varying optical rates for an existing
[`prepare_detector_acquisition`](@ref) with a `RollingShutter`. Row groups
refer to the full detector after spatial sampling and binning, before cropping.
Both `RollingExposure` and `GlobalResetExposure` are supported. For staggered
starts, if the exposure duration is within `eps(duration)` of a whole number
of line periods, coincident opening and closing events share one boundary.

Each interval between shutter events with at least one exposed group gets
`samples_per_interval` equally weighted midpoint samples. One sample is exact
for rates linear in time. Refine for motion or flicker and check convergence.
Preparation does not sample the optics or advance the detector.
"""
function prepare_rolling_exposure(acquisition::PreparedDetectorAcquisition;
    samples_per_interval::Integer=1)
    return PreparedRollingExposure(acquisition, Int(samples_per_interval))
end

@inline function _accumulate_rolling_sample!(charge, acquisition, rows, step_s)
    det = acquisition.detector
    plan = acquisition.plan
    T = eltype(charge)
    rate = presampling_response_input!(det.params.response_model, det,
        acquisition.input.values)
    weight = plan.quantum_efficiency * plan.rate_scale * T(step_s)
    sampling, binning = det.params.psf_sampling, det.params.binning
    if sampling > 1 || binning > 1
        rate = _bin_frame!(det.workspace.response_buffer, det.workspace.bin_buffer,
            rate, sampling, binning, weight)
        weight = one(T)
    end
    @views charge[rows, :] .+= rate[rows, :] .* weight
    return nothing
end

"""
    capture!(render!, exposure::PreparedRollingExposure, rng)
    capture!(render!, exposure::PreparedRollingExposure; rng)

Call `render!(values, offset_s)` in chronological order. Fully overwrite the
bound intensity matrix with finite nonnegative instantaneous samples in its
declared units. Offsets are Float64 seconds from the start of this frame.
The caller owns the optical clock and must account for elapsed time between
samples, including gaps. Do not reenter the detector or replace bound storage.

All open row groups share each optical evaluation. Readout and detector noise
run once after integration. Return the detector's borrowed complete output.
If rendering throws, the previous output, detector state and detector RNG
are unchanged. The caller's optical state and input matrix are not restored.
"""
function capture!(render!::F, exposure::PreparedRollingExposure, rng::AbstractRNG) where {F}
    acquisition = exposure.acquisition
    _require_prepared_whole_acquisition(acquisition)
    det = acquisition.detector
    # This scratch is first needed for noise after the integrated charge has
    # been copied to the product. No partial frame is visible to the renderer.
    charge = det.workspace.noise_buffer
    fill!(charge, zero(eltype(charge)))
    for interval in exposure.intervals
        for i in 1:exposure.samples_per_interval
            offset_s = interval.start_s + (i - 0.5) * interval.step_s
            render!(acquisition.input.values, offset_s)
            _accumulate_rolling_sample!(charge, acquisition, interval.rows, interval.step_s)
        end
    end
    duration = det.params.exposure_duration
    _finish_rolling_signal!(det, charge, rng, duration)
    _finalize_temporal!(det, rng, duration, det.params.timing_model)
    advance_thermal!(det, duration)
    return completed_whole_capture_output!(det)
end

function capture!(render!::F, exposure::PreparedRollingExposure;
    rng::AbstractRNG=exposure.acquisition.state.rng) where {F}
    return capture!(render!, exposure, rng)
end
