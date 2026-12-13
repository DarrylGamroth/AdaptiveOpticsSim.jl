"""
    CircularOcculter(radius_rad; center_xy_rad=(0, 0))

An opaque circular focal-plane mask in angular coordinates. The radius and
physical (x, y) center are measured in radians. The transmission outside
the circle is unity.
"""
struct CircularOcculter
    radius_rad::Float64
    center_xy_rad::NTuple{2,Float64}

    function CircularOcculter(radius_rad::Real; center_xy_rad::Tuple{Real,Real}=(0, 0))
        radius = Float64(radius_rad)
        isfinite(radius) && radius >= 0 || throw(
            InvalidConfiguration("occulter radius must be finite and nonnegative"))
        return new(radius, _mask_center(center_xy_rad))
    end
end

"""
    ScalarVortexMask(charge; center_xy_rad=(0, 0), rotation_rad=0,
                    design_wavelength_m=nothing)

A scalar phase mask of signed integer charge. The ideal model transmits
`exp(i charge θ)`, where θ increases from physical x toward physical y.
`rotation_rad` rotates the mask anticlockwise. For nonzero charge, samples
within coordinate roundoff of the singularity have zero transmission.

Supply the design wavelength in metres to model a phase-wrapped scalar
relief with wavelength-independent OPD. This model scales the optical phase
of the wrapped relief by `design_wavelength_m / λ`.
"""
struct ScalarVortexMask
    charge::Int
    center_xy_rad::NTuple{2,Float64}
    rotation_rad::Float64
    design_wavelength_m::Union{Nothing,Float64}

    function ScalarVortexMask(charge::Integer; center_xy_rad::Tuple{Real,Real}=(0, 0),
        rotation_rad::Real=0, design_wavelength_m::Union{Nothing,Real}=nothing)
        angle = _finite_mask_parameter(rotation_rad, "mask rotation")
        λ = isnothing(design_wavelength_m) ? nothing :
            _finite_mask_parameter(design_wavelength_m, "vortex design wavelength")
        isnothing(λ) || λ > 0 || throw(
            InvalidConfiguration("vortex design wavelength must be positive"))
        return new(Int(charge), _mask_center(center_xy_rad), angle, λ)
    end
end

"""
    FourQuadrantPhaseMask(; center_xy_rad=(0, 0), rotation_rad=0, step_opd_m=nothing)

A focal-plane phase step between alternating quadrants. Quadrants with equal
signs of the local x and y coordinates have transmission one. The other
quadrants have transmission −1 by default, or `exp(2πi step_opd_m / λ)` for a
physical OPD step in metres. A boundary sample averages the two complex
transmissions, with allowance for coordinate and rotation roundoff.
Positive rotation is from physical x toward y.
"""
struct FourQuadrantPhaseMask
    center_xy_rad::NTuple{2,Float64}
    rotation_rad::Float64
    step_opd_m::Union{Nothing,Float64}

    function FourQuadrantPhaseMask(; center_xy_rad::Tuple{Real,Real}=(0, 0),
        rotation_rad::Real=0, step_opd_m::Union{Nothing,Real}=nothing)
        opd = isnothing(step_opd_m) ? nothing :
            _finite_mask_parameter(step_opd_m, "phase-step OPD")
        return new(_mask_center(center_xy_rad),
            _finite_mask_parameter(rotation_rad, "mask rotation"), opd)
    end
end

const _AnalyticalFocalMask = Union{CircularOcculter,ScalarVortexMask,FourQuadrantPhaseMask}

function _finite_mask_parameter(value, label)
    converted = Float64(value)
    isfinite(converted) || throw(InvalidConfiguration("$label must be finite"))
    return converted
end

_mask_center(center) = map(x -> _finite_mask_parameter(x, "mask center"), center)
_mask_exterior(::CircularOcculter) = 1
_mask_exterior(::Union{ScalarVortexMask,FourQuadrantPhaseMask}) = 0

function _mask_sampler(mask::CircularOcculter, wavelength)
    radius = mask.radius_rad
    return (x, y, x_roundoff, y_roundoff) -> iszero(radius) || hypot(x, y) > radius ? 1.0 : 0.0
end

function _mask_sampler(mask::ScalarVortexMask, wavelength)
    charge = mask.charge
    iszero(charge) && return (x, y, x_roundoff, y_roundoff) -> 1.0
    angle = mask.rotation_rad
    λ₀ = mask.design_wavelength_m
    return function (x, y, x_roundoff, y_roundoff)
        abs(x) <= x_roundoff && abs(y) <= y_roundoff && return 0.0 + 0.0im
        phase = charge * (atan(y, x) - angle)
        isnothing(λ₀) && return cis(phase)
        return cispi(2 * mod(phase / (2π), 1) * (λ₀ / wavelength))
    end
end

function _mask_sampler(mask::FourQuadrantPhaseMask, wavelength)
    s, c = sincos(mask.rotation_rad)
    step = isnothing(mask.step_opd_m) ? -1.0 + 0.0im :
        cispi(2 * mask.step_opd_m / wavelength)
    return function (x, y, x_roundoff, y_roundoff)
        # The angular uncertainty follows the rotated coordinates. Allow for
        # rounding of sincos and of the two products and their sum.
        rotation_roundoff = 4eps(max(abs(x), abs(y)))
        x_error = abs(c) * x_roundoff + abs(s) * y_roundoff + rotation_roundoff
        y_error = abs(s) * x_roundoff + abs(c) * y_roundoff + rotation_roundoff
        x_sign = _boundary_sign(c * x + s * y, x_error)
        y_sign = _boundary_sign(-s * x + c * y, y_error)
        quadrant = x_sign * y_sign
        return (1 + step + quadrant * (1 - step)) / 2
    end
end

_boundary_sign(value, roundoff) = abs(value) <= roundoff ? zero(value) : sign(value)

function _require_lyot_relay(input, relay)
    _require_transmission_plane(input)
    _require_coronagraph_pupil(input.kind)
    _require_plan_match(input, relay)
    return propagation_output_metadata(relay)
end

function _lyot_pupil_mask(input, mask::SampledTransmissionPlan)
    return _require_plan_match(input, mask)
end

_lyot_pupil_mask(input, ::Nothing) = nothing
_lyot_pupil_mask(input, mask::AbstractMatrix) = SampledTransmissionPlan(input, mask)

struct _FocalMaskTerm{P<:MatrixFourierPlan,C<:AbstractMatrix}
    forward::P
    correction::C
end

"""
    LyotCoronagraphPlan(relay, mask; apodizer=nothing, lyot_stop=nothing,
                       exterior=1, supersampling=1)

Plan a scalar Lyot coronagraph using a pupil-to-focus `MatrixFourierPlan`.
Supply a sampled real or complex field transmission on the relay's focal
grid, or a `CircularOcculter`, `ScalarVortexMask` or `FourQuadrantPhaseMask`.
An analytical mask uses midpoint cell averaging with `supersampling` points
per focal axis per cell. A sampled mask is already in the focal grid's
storage orientation.

The output is the post-stop Lyot pupil, with the input pupil grid and
normalization. Supply pupil-grid matrices or `SampledTransmissionPlan` stages
as the optional apodizer and Lyot stop. For a finite occulting mask the
default exterior field transmission is one. The coarse relay's focal cells
must cover the entire circular occulter in this case. An opaque exterior
uses zero.
The analytical phase masks default to zero exterior, so their modeled
angular extent is the complete relay Fourier quadrature. Propagation does
not extrapolate phase masks outside that sampled extent.

Use `prepare_optical_train` to allocate independent workspaces and append
any image-forming propagation.
"""
struct LyotCoronagraphPlan{M<:OpticalPlaneMetadata,A,R<:Tuple,L,E<:Complex} <:
        AbstractPropagationPlan
    input_metadata::M
    apodizer::A
    focal_terms::R
    lyot_stop::L
    exterior::E

    function LyotCoronagraphPlan(input::M, apodizer::A, terms::R, lyot_stop::L,
        exterior::E) where {M<:OpticalPlaneMetadata,A,R<:Tuple,L,E<:Complex}
        return new{M,A,R,L,E}(input, apodizer, terms, lyot_stop, exterior)
    end
end

propagation_output_metadata(plan::LyotCoronagraphPlan) = plan.input_metadata

function LyotCoronagraphPlan(relay::MatrixFourierPlan, mask::AbstractMatrix;
    apodizer=nothing, lyot_stop=nothing, exterior::Number=1)
    input = propagation_input_metadata(relay)
    focal = _require_lyot_relay(input, relay)
    _require_host_samples(mask, focal, "sampled focal transmission")
    E = input.numeric_type
    outside = _passive_transmission(real(E), exterior)
    values = Matrix{E}(undef, focal.dimensions)
    for i in eachindex(values, mask)
        values[i] = _passive_transmission(real(E), mask[i]) - outside
    end
    term = _FocalMaskTerm(relay, _optical_coefficients(input.device, values))
    return _lyot_plan(input, apodizer, (term,), lyot_stop, outside)
end

function LyotCoronagraphPlan(relay::MatrixFourierPlan, mask::_AnalyticalFocalMask;
    apodizer=nothing, lyot_stop=nothing, exterior::Number=_mask_exterior(mask),
    supersampling::Int=1)
    return LyotCoronagraphPlan((relay,), mask; apodizer, lyot_stop, exterior,
        supersampling, transitions_rad=())
end

"""
    LyotCoronagraphPlan(relays::Tuple, mask; transitions_rad, kwargs...)

Use multiple Fourier quadratures of the same apodized pupil. List relays from
coarse to fine with decreasing angular pitches in both axes. For each
coarse/fine transition, supply a pair of inner and outer window radii in
radians about the mask center. A raised cosine transfers weight from the
fine quadrature to the coarser one between those radii. Each finer field
of view must cover its full smooth window. Successive windows must nest.

This is a partition of the focal-plane integral. Every level sees the same
incident pupil and accumulates its correction into the same Lyot pupil.
The finest level resolves the vortex center. Discontinuities extending
across the field, such as quadrant boundaries, still require adequate
sampling outside the center.
"""
function LyotCoronagraphPlan(relays::Tuple{Vararg{MatrixFourierPlan}}, mask::_AnalyticalFocalMask;
    transitions_rad::Tuple{Vararg{Tuple{Real,Real}}}, apodizer=nothing, lyot_stop=nothing,
    exterior::Number=_mask_exterior(mask), supersampling::Int=1)
    isempty(relays) && throw(InvalidConfiguration("a Lyot plan requires a Fourier relay"))
    1 <= supersampling <= isqrt(typemax(Int)) || throw(
        InvalidConfiguration("mask supersampling must have a positive representable squared count"))
    length(transitions_rad) + 1 == length(relays) || throw(
        DimensionMismatchError("each pair of Lyot levels requires one window transition"))
    input = propagation_input_metadata(first(relays))
    outside = _passive_transmission(real(input.numeric_type), exterior)
    focals = map(relay -> _require_lyot_relay(input, relay), relays)
    _require_compact_mask_support(first(focals), mask, outside)
    windows = _lyot_windows(focals, mask.center_xy_rad, transitions_rad)
    sampler = _mask_sampler(mask, electric_field_wavelength(input.spectral))
    terms = map(relays, focals, windows) do relay, focal, window
        values = _sample_focal_correction(focal, mask.center_xy_rad, sampler,
            supersampling, window, outside)
        _FocalMaskTerm(relay, _optical_coefficients(input.device, values))
    end
    return _lyot_plan(input, apodizer, terms, lyot_stop, outside)
end

function _lyot_plan(input, apodizer, terms, lyot_stop, exterior)
    return LyotCoronagraphPlan(input, _lyot_pupil_mask(input, apodizer), terms,
        _lyot_pupil_mask(input, lyot_stop), exterior)
end

function _mask_coordinate_map(focal)
    orientation = focal.orientation
    x_axis = findfirst(==(:x), orientation.axes)
    y_axis = findfirst(==(:y), orientation.axes)
    (isnothing(x_axis) || isnothing(y_axis)) && throw(
        InvalidConfiguration("analytical masks require named x/y axes"))
    return (x_axis, y_axis)
end

function _oriented_sample(focal, index, axis, center)
    sign = focal.orientation.signs[axis]
    pitch = focal.sampling[axis]
    offset = focal.origin[axis] - sign * center
    return sign * (offset + (index - 1) * pitch)
end

function _angular_roundoff(focal, index, axis, center)
    pitch = focal.sampling[axis]
    # The origin, sample displacement, and mask offset can nearly cancel.
    # Bound rounding at their scale rather than that of the residual. The
    # pitch also bounds rounding from the subcell displacement.
    return 4eps(max(abs(focal.origin[axis]), abs(center), (index - 1) * pitch, pitch))
end

function _require_focal_disk(focal, center, radius, label)
    for (coordinate, axis) in zip(center, _mask_coordinate_map(focal))
        pitch = focal.sampling[axis]
        a = _oriented_sample(focal, 1, axis, coordinate)
        b = _oriented_sample(focal, focal.dimensions[axis], axis, coordinate)
        min(a, b) - pitch / 2 <= -radius &&
            max(a, b) + pitch / 2 >= radius || throw(
            InvalidConfiguration("focal grid must cover the full $label"))
    end
    return nothing
end

_require_compact_mask_support(focal, mask, outside) = nothing
function _require_compact_mask_support(focal, mask::CircularOcculter, outside)
    if isone(outside) && !iszero(mask.radius_rad)
        _require_focal_disk(focal, mask.center_xy_rad, mask.radius_rad, "circular occulter")
    end
    return nothing
end

_inside_window(r, ::Nothing) = 0.0
function _inside_window(r, transition::Tuple)
    inner, outer = transition
    r <= inner && return 1.0
    r >= outer && return 0.0
    return (1 + cospi((r - inner) / (outer - inner))) / 2
end

_window_exterior(r, window::Nothing) = 1.0
_window_exterior(r, window::Tuple) = _inside_window(r, window)

function _lyot_windows(focals, center, transitions)
    valid = map(transitions) do transition
        inner, outer = _finite_mask_parameter.(transition, "multiscale window radius")
        0 <= inner < outer || throw(
            InvalidConfiguration("multiscale windows require 0 ≤ inner < outer radius"))
        (inner, outer)
    end
    for i in eachindex(valid)
        i > 1 && valid[i][2] > valid[i-1][1] && throw(
            InvalidConfiguration("multiscale windows must nest"))
        coarse, fine = focals[i], focals[i+1]
        for focal in (coarse, fine)
            _require_focal_disk(focal, center, valid[i][2], "multiscale window")
        end
        all(fine.sampling .< coarse.sampling) || throw(
            InvalidConfiguration("each multiscale relay must have finer angular sampling"))
    end
    return ntuple(length(focals)) do i
        previous = i == 1 ? nothing : valid[i-1]
        next = i > length(valid) ? nothing : valid[i]
        (previous, next)
    end
end

function _sample_focal_correction(focal, center, sample, supersampling, window, outside)
    x_axis, y_axis = _mask_coordinate_map(focal)
    du, dv = focal.sampling[x_axis], focal.sampling[y_axis]
    previous, next = window
    values = Matrix{focal.numeric_type}(undef, focal.dimensions)
    shifts = ((1:supersampling) .- (supersampling + 1) / 2) ./ supersampling
    for index in CartesianIndices(values)
        u = _oriented_sample(focal, index[x_axis], x_axis, center[1])
        v = _oriented_sample(focal, index[y_axis], y_axis, center[2])
        x_roundoff = _angular_roundoff(focal, index[x_axis], x_axis, center[1])
        y_roundoff = _angular_roundoff(focal, index[y_axis], y_axis, center[2])
        total = 0.0 + 0.0im
        for dv_cell in shifts, du_cell in shifts
            x, y = u + du_cell * du, v + dv_cell * dv
            r = hypot(x, y)
            weight = _window_exterior(r, previous) - _inside_window(r, next)
            total += weight * (sample(x, y, x_roundoff, y_roundoff) - outside)
        end
        values[index] = total / supersampling^2
    end
    return values
end

struct _PreparedLyotTerm{F,B,U<:ElectricField,C<:AbstractMatrix}
    forward::F
    backward::B
    focal::U
    correction::C
end

struct _PreparedLyot{P<:LyotCoronagraphPlan,W} <: AbstractPropagationModel
    plan::P
    workspace::W
end

function _prepare_optical_stage(field, plan::LyotCoronagraphPlan)
    _require_plan_match(field, plan)
    apodized = isnothing(plan.apodizer) ? nothing :
        _allocate_propagation_output(field, plan.input_metadata)
    relayed = _allocate_propagation_output(field, plan.input_metadata)
    terms = map(plan.focal_terms) do term
        forward = MatrixFourierPropagation(field, term.forward)
        focal = _allocate_propagation_output(field, propagation_output_metadata(forward))
        _PreparedLyotTerm(forward, adjoint(forward), focal, term.correction)
    end
    return _PreparedLyot(plan, (; apodized, relayed, terms))
end

function _propagate_lyot_terms!(out, field, relayed, terms)
    for term in terms
        _enqueue_fourier!(term.focal.values, field.values, term.forward)
        _enqueue_transmission!(execution_style(term.focal.values), term.focal.values,
            term.focal.values, term.correction)
        _enqueue_fourier!(relayed.values, term.focal.values, term.backward)
        out .+= relayed.values
    end
    return out
end

_lyot_apodized_input(field, ::Nothing, scratch) = field
function _lyot_apodized_input(field, apodizer::SampledTransmissionPlan, scratch)
    _enqueue_transmission!(execution_style(scratch.values), scratch.values,
        field.values, apodizer.transmission)
    return scratch
end

_lyot_apply_stop!(out, ::Nothing) = out
function _lyot_apply_stop!(out, stop::SampledTransmissionPlan)
    return _enqueue_transmission!(execution_style(out), out, out, stop.transmission)
end

function propagate!(out::AbstractMatrix{<:Complex}, field::ElectricField,
    plan::LyotCoronagraphPlan, workspace)
    _require_local_propagation(out, field, plan)
    Base.mightalias(out, field.values) && throw(
        InvalidConfiguration("Lyot propagation requires a separate output field"))
    return _with_compute_device(plan.input_metadata.device) do
        apodized = _lyot_apodized_input(field, plan.apodizer, workspace.apodized)
        out .= plan.exterior .* apodized.values
        _propagate_lyot_terms!(out, apodized, workspace.relayed, workspace.terms)
        _lyot_apply_stop!(out, plan.lyot_stop)
        synchronize_backend!(execution_style(out))
        out
    end
end
