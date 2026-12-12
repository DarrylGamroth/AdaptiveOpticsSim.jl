#
# Wavefront-sensor interface accessors
#
# This file defines the maintained subsystem-level accessors for `AbstractWFS`.
# The goal is to keep runtime, calibration, and tests off direct `state` field
# access when the accessed quantity is part of the supported WFS contract.
#

"""
    valid_subaperture_mask(wfs::AbstractWFS)

Return the maintained valid-subaperture/support mask when the WFS exposes one.
Returns `nothing` for sensor families that do not export a stable valid-mask
surface.
"""
@inline valid_subaperture_mask(::AbstractWFS) = nothing

"""
    reference_signal(wfs::AbstractWFS)

Return the stored reference signal surface used by the WFS calibration path, or
`nothing` when the family does not expose one as part of the maintained
interface.
"""
@inline reference_signal(::AbstractWFS) = nothing

"""
    wfs_detector_image(wfs, det)

Return the current two-dimensional output storage of a detector compatible
with `wfs`. The caller must first perform detector-coupled acquisition. Use
`Detectors.output_frame(det)` directly for non-image detector products.
"""
function wfs_detector_image(wfs::AbstractWFS, det::AbstractDetector)
    supports_detector_output(wfs, det) ||
        throw(InvalidConfiguration(
            "WFS of type $(typeof(wfs)) does not support detector output " *
            "from $(typeof(det))"))
    frame = output_frame(det)
    ndims(frame) == 2 ||
        throw(InvalidConfiguration(
            "detector output for WFS of type $(typeof(wfs)) is not a " *
            "two-dimensional image; use Detectors.output_frame(det)"))
    return frame
end

@inline supports_valid_subaperture_mask(wfs::AbstractWFS) = !isnothing(valid_subaperture_mask(wfs))
@inline supports_reference_signal(wfs::AbstractWFS) = !isnothing(reference_signal(wfs))
@inline wfs_output_metadata(::AbstractWFS) = nothing

"""
    supports_sensor_preparation(wfs, source)

Return whether `prepare_sensor!` has sensor-specific setup for this source.
This is independent of whether `prepare_wfs_optics` can bind a prepared stage.
"""
@inline supports_sensor_preparation(::AbstractWFS, ::Any) = false

"""Return whether `wfs` supports detector-coupled measurement with `detector`."""
@inline supports_detector_output(::AbstractWFS, ::AbstractDetector) = false

"""Return whether `wfs` supports a source represented by stacked components."""
@inline supports_stacked_sources(::AbstractWFS, ::Any) = false

"""Return whether `wfs` provides grouped execution for `source`."""
@inline supports_grouped_execution(::AbstractWFS, ::Any) = false

"""
    prepare_sensor!(wfs, pupil, source)

Configure sensor sampling or validate pupil geometry for this source.
Return the sensor unchanged when no setup is required.
"""
@inline prepare_sensor!(wfs::AbstractWFS, ::PupilFunction, source) = wfs
