"""Base type for a sampled optical quantity carrying plane metadata."""
abstract type AbstractOpticalProduct end

"""
Identify the optical location of a sampled product independently of the quantity stored
there.
"""
abstract type AbstractOpticalPlaneKind end
"""Identify a plane conjugate to the pupil."""
struct PupilPlane <: AbstractOpticalPlaneKind end
"""Identify samples in a focal plane. The coordinate domain specifies their units."""
struct FocalPlane <: AbstractOpticalPlaneKind end
"""
Identify an intermediate propagation plane distinct from the entrance pupil and
detector.
"""
struct IntermediatePlane <: AbstractOpticalPlaneKind end
"""
Identify a sampled plane at the detector. This tag does not perform detector
acquisition.
"""
struct DetectorPlane <: AbstractOpticalPlaneKind end

"""
Describe how a plane's sampling coordinates are interpreted, for example in metres or
angles.
"""
abstract type AbstractPlaneCoordinateDomain end

"""Metric plane coordinates whose sampling and origin are expressed in metres."""
struct MetricCoordinates <: AbstractPlaneCoordinateDomain end

"""Angular plane coordinates whose sampling and origin are expressed in radians."""
struct AngularCoordinates <: AbstractPlaneCoordinateDomain end

"""
Coordinates on a re-imaged pupil mosaic, normalized by the entrance-pupil
diameter. These are neither focal-plane angles nor physical detector metres.
"""
struct NormalizedPupilCoordinates <: AbstractPlaneCoordinateDomain end

"""Specify the registration of the plane origin relative to sample centres."""
@enum PlaneCentering begin
    SampleCentered
    InterSampleCentered
end

"""Describe how stored array axes map to oriented optical coordinates."""
struct PlaneAxisOrientation
    axes::NTuple{2,Symbol}
    signs::NTuple{2,Int8}

    function PlaneAxisOrientation(axes::NTuple{2,Symbol}=(:x, :y),
        signs::NTuple{2,<:Integer}=(1, 1))
        axes[1] != axes[2] || throw(InvalidConfiguration(
            "optical-plane axes must be distinct"))
        all(sign -> sign == -1 || sign == 1, signs) ||
            throw(InvalidConfiguration(
                "optical-plane axis signs must be -1 or 1"))
        return new(axes, (Int8(signs[1]), Int8(signs[2])))
    end
end

abstract type AbstractSpectralCoordinate end
"""Indicate that the product does not declare a spectral coordinate."""
struct UnspecifiedSpectralCoordinate <: AbstractSpectralCoordinate end

"""The product is explicitly independent of wavelength."""
struct AchromaticSpectralCoordinate <: AbstractSpectralCoordinate end

"""Identify a single wavelength in the spectral metadata of a plane."""
struct MonochromaticChannel{T<:AbstractFloat} <: AbstractSpectralCoordinate
    wavelength_m::T

    function MonochromaticChannel{T}(wavelength_m::T) where {T<:AbstractFloat}
        isfinite(wavelength_m) && wavelength_m > zero(T) ||
            throw(InvalidConfiguration(
                "optical-plane wavelength must be finite and positive"))
        return new{T}(wavelength_m)
    end
end

MonochromaticChannel(wavelength_m::T) where {T<:AbstractFloat} =
    MonochromaticChannel{T}(wavelength_m)

"""
    IntegratedSpectralChannel(identifier)

Declare that a product has already been integrated over an application-defined
spectral channel. Products are compatible only when their identifiers match.
The identifier names a passband contract owned by the application; it does not
make a wavelength-dependent detector response safe to apply after integration.
"""
struct IntegratedSpectralChannel <: AbstractSpectralCoordinate
    identifier::Symbol

    function IntegratedSpectralChannel(identifier::Symbol)
        isempty(String(identifier)) && throw(InvalidConfiguration(
            "integrated spectral-channel identifier must not be empty"))
        return new(identifier)
    end
end

"""
Describe the scale of an optical product, such as physical photon rate or a
dimensionless quantity.
"""
abstract type AbstractOpticalNormalization end

"""Radiometry has not been declared and cannot enter physical acquisition."""
struct UnspecifiedNormalization <: AbstractOpticalNormalization end

"""Values, or `abs2` of field values, carry physical photon-arrival rate."""
struct PhotonRateNormalization <: AbstractOpticalNormalization end

"""Values carry explicitly dimensionless relative optical power."""
struct DimensionlessNormalization <: AbstractOpticalNormalization end

"""Describe whether a sample is a point value, a density or an integral over a cell."""
abstract type AbstractSpatialMeasure end

"""The spatial interpretation of each sample has not been declared."""
struct UnspecifiedSpatialMeasure <: AbstractSpatialMeasure end

"""Samples are point values and do not include a represented cell measure."""
struct PointSampledMeasure <: AbstractSpatialMeasure end

"""Each value is a density per unit area of its declared coordinate domain."""
struct SpatialDensityMeasure <: AbstractSpatialMeasure end

"""Each value is integrated over its represented spatial cell."""
struct CellIntegratedMeasure <: AbstractSpatialMeasure end

"""
Describe whether optical samples may be combined coherently, added as intensities or
kept separate.
"""
abstract type AbstractCombinationPolicy end

"""The product's coherent or incoherent combination policy is undeclared."""
struct UnspecifiedCoherence <: AbstractCombinationPolicy end

"""Complex fields may be combined coherently when all field contracts match."""
struct CoherentFieldCombination <: AbstractCombinationPolicy end

"""Intensity products may be accumulated elementwise after compatibility checks."""
struct IncoherentIntensityAddition <: AbstractCombinationPolicy end

"""The product must remain separate unless an explicit mapping is prepared."""
struct NonCombinableProduct <: AbstractCombinationPolicy end

"""
Describe the grid, coordinates, spectral interpretation, normalization and combination
policy of a sampled optical product.
"""
struct OpticalPlaneMetadata{
    T<:AbstractFloat,
    E,
    K<:AbstractOpticalPlaneKind,
    Q<:AbstractPlaneCoordinateDomain,
    S<:AbstractSpectralCoordinate,
    N<:AbstractOpticalNormalization,
    M<:AbstractSpatialMeasure,
    C<:AbstractCombinationPolicy,
    B<:AbstractArrayBackend,
    D<:AbstractComputeDevice,
}
    kind::K
    coordinate_domain::Q
    dimensions::NTuple{2,Int}
    sampling::NTuple{2,T}
    origin::NTuple{2,T}
    centering::NTuple{2,PlaneCentering}
    orientation::PlaneAxisOrientation
    spectral::S
    numeric_type::Type{E}
    normalization::N
    spatial_measure::M
    coherence::C
    backend::B
    device::D
end

@inline axis_centering(n::Int) =
    isodd(n) ? SampleCentered : InterSampleCentered

# Twice the zero-based index of the optical axis. Integer padding puts any
# extra cell on the high side, so a padded on-sample axis stays on the lower
# of the two middle samples of an even grid.
@inline _twice_axis_center(n::Int, centering::PlaneCentering) =
    centering == SampleCentered ? 2fld(n - 1, 2) : n - 1

@inline function centered_grid_origin(dimensions::NTuple{2,Int},
    sampling::NTuple{2,T}, centering=map(axis_centering, dimensions)) where {T<:AbstractFloat}
    return map(dimensions, sampling, centering) do n, pitch, alignment
        -T(_twice_axis_center(n, alignment)) * pitch / T(2)
    end
end

# Storage coordinates are expressed in the increasing array axes. The sign
# and permutation map them to the physical +x and +y coordinates.
function _require_cartesian_axes(metadata)
    axes = metadata.orientation.axes
    axes in ((:x, :y), (:y, :x)) ||
        throw(InvalidConfiguration("optical map requires physical x and y axes"))
    return metadata
end

@inline function _optical_xy(metadata, i, j)
    a = metadata.orientation.signs[1] * (metadata.origin[1] + (i - 1) * metadata.sampling[1])
    b = metadata.orientation.signs[2] * (metadata.origin[2] + (j - 1) * metadata.sampling[2])
    return metadata.orientation.axes[1] === :x ? (a, b) : (b, a)
end

function _mask_coordinate_map(metadata)
    _require_cartesian_axes(metadata)
    return metadata.orientation.axes[1] === :x ? (1, 2) : (2, 1)
end

function _oriented_sample(metadata, index, axis, center)
    sign = metadata.orientation.signs[axis]
    pitch = metadata.sampling[axis]
    offset = metadata.origin[axis] - sign * center
    return sign * (offset + (index - 1) * pitch)
end

function _coordinate_roundoff(metadata, index, axis, center)
    pitch = metadata.sampling[axis]
    # The origin, sample displacement, and mask offset can nearly cancel.
    # Bound rounding at their scale rather than that of the residual. The
    # pitch also bounds rounding from the subcell displacement.
    return 4 * max(eps(metadata.origin[axis]), eps(float(center)),
        eps((index - 1) * pitch), eps(pitch))
end

function _vortex_offset(metadata, index, axes, center)
    a, b = axes
    dx = _oriented_sample(metadata, index[a], a, center[1])
    dy = _oriented_sample(metadata, index[b], b, center[2])
    if abs(dx) <= _coordinate_roundoff(metadata, index[a], a, center[1]) &&
            abs(dy) <= _coordinate_roundoff(metadata, index[b], b, center[2])
        return zero(dx), zero(dy)
    end
    return dx, dy
end

function OpticalPlaneMetadata(kind::AbstractOpticalPlaneKind,
    storage::AbstractMatrix; device::AbstractComputeDevice=compute_device(storage), kwargs...)
    return _plane_metadata(kind, size(storage), eltype(storage), backend(storage), device; kwargs...)
end

# Plans can describe an output plane before it has storage. Apply the same
# geometry checks and centering defaults used by materialized products.
function _plane_metadata(kind::AbstractOpticalPlaneKind, dimensions::NTuple{2,Int},
    ::Type{E}, selector::AbstractArrayBackend, device::AbstractComputeDevice;
    coordinate_domain::AbstractPlaneCoordinateDomain,
    sampling::NTuple{2,T},
    centering::NTuple{2,PlaneCentering}=map(axis_centering, dimensions),
    origin::NTuple{2,T}=centered_grid_origin(dimensions, sampling, centering),
    orientation::PlaneAxisOrientation=PlaneAxisOrientation(),
    spectral::AbstractSpectralCoordinate=UnspecifiedSpectralCoordinate(),
    normalization::AbstractOpticalNormalization=UnspecifiedNormalization(),
    spatial_measure::AbstractSpatialMeasure=UnspecifiedSpatialMeasure(),
    coherence::AbstractCombinationPolicy=UnspecifiedCoherence(),
) where {T<:AbstractFloat,E}
    all(value -> isfinite(value) && value > zero(T), sampling) ||
        throw(InvalidConfiguration(
            "optical-plane sampling must be finite and positive"))
    all(isfinite, origin) || throw(InvalidConfiguration(
        "optical-plane origin must be finite"))
    return OpticalPlaneMetadata{
        T,E,typeof(kind),typeof(coordinate_domain),typeof(spectral),typeof(normalization),
        typeof(spatial_measure),typeof(coherence),typeof(selector),
        typeof(device),
    }(
        kind,
        coordinate_domain,
        dimensions,
        sampling,
        origin,
        centering,
        orientation,
        spectral,
        E,
        normalization,
        spatial_measure,
        coherence,
        selector,
        device,
    )
end

"""
Return the existing metadata describing a product's sampled plane and physical
interpretation.
"""
@inline plane_metadata(product::AbstractOpticalProduct) = product.metadata

function validate_plane_storage(metadata::OpticalPlaneMetadata,
    storage::AbstractMatrix; label::AbstractString="optical plane")
    size(storage) == metadata.dimensions || throw(DimensionMismatchError(
        "$label storage dimensions $(size(storage)) do not match declared dimensions $(metadata.dimensions)"))
    eltype(storage) === metadata.numeric_type || throw(InvalidConfiguration(
        "$label storage element type $(eltype(storage)) does not match declared numeric type $(metadata.numeric_type)"))
    typeof(backend(storage)) === typeof(metadata.backend) ||
        throw(InvalidConfiguration(
            "$label storage backend does not match declared backend"))
    compute_device(storage) == metadata.device || throw(InvalidConfiguration(
        "$label storage device does not match declared device"))
    return metadata
end

function require_same_plane_grid(a::OpticalPlaneMetadata,
    b::OpticalPlaneMetadata; label::AbstractString="optical planes",
    require_kind::Bool=true, require_spectral::Bool=true,
    require_numeric_type::Bool=true)
    (!require_kind || typeof(a.kind) === typeof(b.kind)) ||
        throw(InvalidConfiguration("$label have incompatible plane kinds"))
    typeof(a.coordinate_domain) === typeof(b.coordinate_domain) ||
        throw(InvalidConfiguration(
            "$label have incompatible coordinate domains"))
    a.dimensions == b.dimensions || throw(DimensionMismatchError(
        "$label have incompatible dimensions $(a.dimensions) and $(b.dimensions)"))
    a.sampling == b.sampling || throw(InvalidConfiguration(
        "$label have incompatible physical sampling"))
    a.origin == b.origin || throw(InvalidConfiguration(
        "$label have incompatible origins"))
    a.centering == b.centering || throw(InvalidConfiguration(
        "$label have incompatible centering"))
    a.orientation == b.orientation || throw(InvalidConfiguration(
        "$label have incompatible axis orientation"))
    (!require_spectral || a.spectral == b.spectral) ||
        throw(InvalidConfiguration(
            "$label have incompatible spectral coordinates"))
    (!require_numeric_type || a.numeric_type === b.numeric_type) ||
        throw(InvalidConfiguration("$label have incompatible numeric types"))
    typeof(a.backend) === typeof(b.backend) || throw(InvalidConfiguration(
        "$label have incompatible backends"))
    a.device == b.device || throw(InvalidConfiguration(
        "$label are on different compute devices"))
    return nothing
end

function require_compatible_radiometry(a::OpticalPlaneMetadata,
    b::OpticalPlaneMetadata; label::AbstractString="optical products")
    typeof(a.normalization) === typeof(b.normalization) ||
        throw(InvalidConfiguration(
            "$label have incompatible radiometric normalizations"))
    typeof(a.spatial_measure) === typeof(b.spatial_measure) ||
        throw(InvalidConfiguration(
            "$label have incompatible spatial measures"))
    return nothing
end

function require_incoherent_addition(a::OpticalPlaneMetadata,
    b::OpticalPlaneMetadata; label::AbstractString="intensity products")
    require_same_plane_grid(a, b; label=label)
    require_compatible_radiometry(a, b; label=label)
    _require_incoherent_policy(a.coherence, label)
    _require_incoherent_policy(b.coherence, label)
    return nothing
end

@inline _require_incoherent_policy(::IncoherentIntensityAddition,
    ::AbstractString) = nothing

function _require_incoherent_policy(::AbstractCombinationPolicy,
    label::AbstractString)
    throw(InvalidConfiguration(
        "$label must declare incoherent intensity addition"))
end

function require_centered_plane_geometry(metadata::OpticalPlaneMetadata;
    centering=map(axis_centering, metadata.dimensions),
    label::AbstractString="optical plane")
    metadata.centering == centering ||
        throw(InvalidConfiguration(
            "$label centering is incompatible with its dimensions"))
    expected_origin = centered_grid_origin(metadata.dimensions,
        metadata.sampling, centering)
    metadata.origin == expected_origin || throw(InvalidConfiguration(
        "$label origin is incompatible with centered-grid propagation"))
    return metadata
end

@inline require_metric_coordinates(metadata::OpticalPlaneMetadata;
    label::AbstractString="optical plane") =
    require_metric_coordinates(metadata.coordinate_domain, label)

@inline require_metric_coordinates(::MetricCoordinates, ::AbstractString) =
    nothing

function require_metric_coordinates(::AbstractPlaneCoordinateDomain,
    label::AbstractString)
    throw(InvalidConfiguration("$label must use metric coordinates"))
end

"""
    PupilFunction

Caller-owned pupil-plane amplitude and optical-path-difference representation.
It is converted to a wavelength-specific scalar `ElectricField` by a prepared
field-formation plan.
"""
struct PupilFunction{
    M<:OpticalPlaneMetadata,
    S<:AbstractMatrix{Bool},
    A<:AbstractMatrix,
    O<:AbstractMatrix,
    B<:AbstractArrayBackend,
} <: AbstractOpticalProduct
    metadata::M
    support::S
    amplitude::A
    opd::O
    aperture_revision::UInt
end

@inline backend(::PupilFunction{<:Any,<:Any,<:Any,<:Any,B}) where {B} = B()
"""Return the support of the pupil function on its sampled grid."""
@inline pupil_support(pupil::PupilFunction) = pupil.support
"""Return the pupil's field amplitude array, before applying the optical path phase."""
@inline pupil_amplitude(pupil::PupilFunction) = pupil.amplitude
"""
Return the pupil optical path difference array in metres. Mutating it changes the live
pupil.
"""
@inline opd_map(pupil::PupilFunction) = pupil.opd
@inline aperture_revision(pupil::PupilFunction) = pupil.aperture_revision

"""
    on_axis_strehl(pupil::PupilFunction, wavelength_m::Real)

Return the coherent phase-only nominal-axis intensity ratio
`abs2(Σ a cis(2π OPD / λ)) / abs2(Σ a)` for the pupil's current amplitude and
OPD in metres. The reference has the same transmitting amplitude and zero OPD.
Piston leaves the ratio unchanged; residual tip and tilt reduce it without
recentering. This quantity does not use a sampled focal-plane pixel.

The wavelength must remain finite and positive in the pupil's OPD numeric type;
a zero transmitting amplitude has no defined Strehl ratio. Neither the pupil
nor any prepared optical state is changed. GPU reductions return a host scalar
and can synchronize and allocate reduction storage; use this analysis quantity
at an explicitly selected cadence outside allocation-bounded transport steps.
"""
function on_axis_strehl(pupil::PupilFunction, wavelength_m::Real)
    T = eltype(pupil.opd)
    λ = _converted_positive_finite(wavelength_m, T, "Strehl wavelength")
    axes(pupil.amplitude) == axes(pupil.opd) || throw(DimensionMismatchError(
        "on-axis Strehl requires matching amplitude and OPD axes"))
    reference = abs2(sum(pupil.amplitude))
    isfinite(reference) && reference > zero(reference) || throw(InvalidConfiguration(
        "on-axis Strehl requires a finite non-zero transmitting amplitude"))
    phase_scale = T(2π)
    field = _on_axis_field_sum(execution_style(pupil.amplitude),
        pupil.amplitude, pupil.opd, phase_scale, λ)
    return abs2(field) / reference
end

# Base's multi-array mapreduce materializes a mapped array on the CPU. A zipped
# iterator fuses the same paired reduction without intermediate storage.
function _on_axis_field_sum(::ScalarCPUStyle, amplitude, opd, phase_scale, λ)
    return mapreduce(pair -> pair[1] * cis(phase_scale * (pair[2] / λ)), +,
        zip(amplitude, opd))
end

function _on_axis_field_sum(::AcceleratorStyle, amplitude, opd, phase_scale, λ)
    return mapreduce((a, d) -> a * cis(phase_scale * (d / λ)), +, amplitude, opd)
end

@inline _pupil_resolution(pupil::PupilFunction) =
    pupil.metadata.dimensions[1]
@inline _pupil_cell_area(pupil::PupilFunction) =
    pupil.metadata.sampling[1] * pupil.metadata.sampling[2]
@inline _pupil_diameter_m(pupil::PupilFunction) =
    pupil.metadata.sampling[1] * _pupil_resolution(pupil)

function PupilFunction(tel::Telescope;
    T::Type{<:AbstractFloat}=eltype(pupil_reflectivity(tel)),
    backend::AbstractArrayBackend=backend(tel))
    require_same_backend(tel, _resolve_backend_selector(backend))
    opd = similar(pupil_reflectivity(tel), T, tel.params.resolution,
        tel.params.resolution)
    fill!(opd, zero(T))
    return PupilFunction(tel, opd)
end

"""
    PupilFunction(telescope, opd; amplitude=nothing)

Bind caller-owned OPD in metres to the telescope pupil. By default the field
amplitude is the square root of the telescope's intensity reflectivity.
Supply `amplitude` to bind a live dimensionless field amplitude instead. Both
supplied matrices retain their identity and must use one-based axes, matching
element types and telescope dimensions, and the same backend and device.
The pupil owns a copy of the telescope support.
"""
function PupilFunction(tel::Telescope, opd::AbstractMatrix{T};
    amplitude::Union{Nothing,AbstractMatrix}=nothing) where {T<:AbstractFloat}
    Base.require_one_based_indexing(opd)
    expected = (tel.params.resolution, tel.params.resolution)
    size(opd) == expected || throw(DimensionMismatchError(
        "pupil OPD storage must match the telescope resolution"))
    compute_device(opd) == compute_device(pupil_reflectivity(tel)) || throw(
        InvalidConfiguration(
            "pupil OPD storage and telescope occupy different compute devices"))
    selector = require_same_backend(tel, backend(opd))
    if isnothing(amplitude)
        reflectivity = pupil_reflectivity(tel)
        amplitude = similar(reflectivity, T, expected)
        @. amplitude = sqrt(reflectivity)
    else
        Base.require_one_based_indexing(amplitude)
    end
    # The telescope defines the grid independently of the OPD storage type.
    metadata = OpticalPlaneMetadata(PupilPlane(), opd;
        coordinate_domain=MetricCoordinates(), sampling=tel.aperture.sampling_m,
        origin=tel.aperture.origin_m,
        spectral=AchromaticSpectralCoordinate(),
        normalization=DimensionlessNormalization(),
        spatial_measure=PointSampledMeasure(),
        coherence=CoherentFieldCombination())
    validate_plane_storage(metadata, amplitude; label="pupil amplitude")
    support = copy(pupil_mask(tel))
    return PupilFunction{
        typeof(metadata),typeof(support),typeof(amplitude),typeof(opd),
        typeof(selector),
    }(metadata, support, amplitude, opd, aperture_revision(tel))
end

"""Create an independent optical-path product on the same prepared pupil grid."""
function PupilFunction(pupil::PupilFunction)
    support = copy(pupil.support)
    amplitude = copy(pupil.amplitude)
    opd = copy(pupil.opd)
    return PupilFunction{
        typeof(pupil.metadata),typeof(support),typeof(amplitude),typeof(opd),
        typeof(backend(pupil)),
    }(pupil.metadata, support, amplitude, opd, pupil.aperture_revision)
end

"""Set the pupil optical path difference to zero in place."""
function reset_opd!(pupil::PupilFunction)
    fill!(pupil.opd, zero(eltype(pupil.opd)))
    return pupil
end

"""
    apply_opd!(pupil, opd)

Replace the pupil optical path difference in metres by copying a matching array on the
same backend.
"""
function apply_opd!(pupil::PupilFunction, opd::AbstractMatrix)
    size(opd) == size(pupil.opd) || throw(DimensionMismatchError(
        "OPD size does not match pupil-function dimensions"))
    require_same_backend(pupil, opd)
    copyto!(pupil.opd, opd)
    return pupil
end

function _validate_surface_application(pupil::PupilFunction,
    surface)
    opd = surface_opd(surface)
    size(opd) == pupil.metadata.dimensions ||
        throw(DimensionMismatchError(
            "optical-surface OPD dimensions do not match PupilFunction"))
    require_same_backend(pupil, opd)
    compute_device(opd) == pupil.metadata.device ||
        throw(InvalidConfiguration(
            "optical surface and PupilFunction occupy different compute devices"))
    return opd
end

"""
    apply_surface!(pupil, surface, mode)

Apply an already formed optical-surface OPD to an explicit caller-owned pupil
function. Controllable surfaces must first be formed with `update_surface!`;
this operation never mutates telescope aperture geometry or another path.
"""
function apply_surface!(pupil::PupilFunction, surface, ::DMAdditive)
    surface_values = _validate_surface_application(pupil, surface)
    @. pupil.opd += surface_values
    return pupil
end

function apply_surface!(pupil::PupilFunction, surface, ::DMReplace)
    surface_values = _validate_surface_application(pupil, surface)
    copyto!(pupil.opd, surface_values)
    return pupil
end

struct ElectricField{
    M<:OpticalPlaneMetadata,
    A<:AbstractMatrix,
    B<:AbstractArrayBackend,
} <: AbstractOpticalProduct
    metadata::M
    values::A
end

@inline backend(::ElectricField{<:Any,<:Any,B}) where {B} = B()
"""Return the underlying complex sample array of an electric field without copying."""
@inline field_values(field::ElectricField) = field.values

function ElectricField(metadata::OpticalPlaneMetadata,
    values::AbstractMatrix{<:Complex})
    validate_plane_storage(metadata, values; label="electric field")
    metadata.numeric_type <: Complex || throw(InvalidConfiguration(
        "ElectricField storage must use a complex numeric type"))
    selector = backend(values)
    return ElectricField{typeof(metadata),typeof(values),typeof(selector)}(
        metadata, values)
end

"""
    IntensityMap

Caller-owned real-valued samples of computational optical intensity (`abs2` of
a scalar `ElectricField`). The plane location, coordinate domain, and physical
normalization are properties of `metadata`; this type alone does not claim SI
irradiance units.
"""
struct IntensityMap{
    M<:OpticalPlaneMetadata,
    A<:AbstractMatrix,
    B<:AbstractArrayBackend,
} <: AbstractOpticalProduct
    metadata::M
    values::A
end

@inline backend(::IntensityMap{<:Any,<:Any,B}) where {B} = B()
"""
Return the underlying real sample array of an intensity map. Consult its metadata for
units and spatial measure.
"""
@inline intensity_values(map::IntensityMap) = map.values

function IntensityMap(metadata::OpticalPlaneMetadata,
    values::AbstractMatrix{<:AbstractFloat})
    validate_plane_storage(metadata, values; label="intensity map")
    selector = backend(values)
    return IntensityMap{typeof(metadata),typeof(values),typeof(selector)}(
        metadata, values)
end


function _fixed_concrete_vector(values::AbstractVector,
    label::AbstractString)
    if isempty(values)
        T = eltype(values)
        isconcretetype(T) || throw(InvalidConfiguration(
            "$label must declare a concrete element type when empty"))
        return FixedSizeVectorDefault{T}(undef, 0)
    end

    first_value = first(values)
    T = typeof(first_value)
    isconcretetype(T) || throw(InvalidConfiguration(
        "$label must contain concrete values"))
    owned = Vector{T}(undef, length(values))
    slot = 1
    for value in values
        typeof(value) === T || throw(InvalidConfiguration(
            "$label must contain one concrete element type; got $(T) and $(typeof(value))"))
        @inbounds owned[slot] = value
        slot += 1
    end
    return FixedSizeVectorDefault{T}(owned)
end

function _require_exact_fixed_membership(
    actual::FixedSizeVector,
    prepared::FixedSizeVector,
    label::AbstractString,
)
    length(actual) == length(prepared) || throw(DimensionMismatchError(
        "$label cardinality changed after preparation"))
    for (actual_member, prepared_member) in zip(actual, prepared)
        actual_member === prepared_member || throw(InvalidConfiguration(
            "$label membership changed after preparation"))
    end
    return actual
end

struct _OpticalProductBundleToken end
const _OPTICAL_PRODUCT_BUNDLE_TOKEN = _OpticalProductBundleToken()

"""
    OpticalProductBundle(products...)

Preserve prepared optical products that cannot be combined on one physical
grid. A bundle performs no implicit resampling or radiometric conversion. Its
cardinality is fixed at construction, while each product's caller-owned array
storage remains mutable. Prepared execution owners retain and validate their
exact ordered membership independently.
"""
struct OpticalProductBundle{P<:Union{Tuple,FixedSizeVector}}
    products::P

    function OpticalProductBundle(::_OpticalProductBundleToken,
        products::P) where {P<:Union{Tuple,FixedSizeVector}}
        return new{P}(products)
    end
end

OpticalProductBundle(products::Vararg{AbstractOpticalProduct,N}) where {N} =
    OpticalProductBundle(_OPTICAL_PRODUCT_BUNDLE_TOKEN, products)

function OpticalProductBundle(
    products::AbstractVector{<:AbstractOpticalProduct})
    fixed = _fixed_concrete_vector(products, "optical product bundle")
    return OpticalProductBundle(_OPTICAL_PRODUCT_BUNDLE_TOKEN, fixed)
end

Base.length(bundle::OpticalProductBundle) = length(bundle.products)
Base.getindex(bundle::OpticalProductBundle, index::Int) = bundle.products[index]
Base.iterate(bundle::OpticalProductBundle, state...) =
    iterate(bundle.products, state...)

struct _PreparedIncoherentSumToken end
const _PREPARED_INCOHERENT_SUM_TOKEN = _PreparedIncoherentSumToken()

struct PreparedIncoherentInputs{
    M<:Union{Tuple,FixedSizeVector},
    V<:Union{Tuple,FixedSizeVector},
}
    metadata::M
    values::V
end

"""
Reusable validation and combination data for summing compatible intensity maps with
`accumulate_intensity!`.
"""
struct PreparedIncoherentSum{O<:OpticalPlaneMetadata,I}
    output_metadata::O
    inputs::I

    function PreparedIncoherentSum(::_PreparedIncoherentSumToken,
        output_metadata::O, inputs::I) where {
        O<:OpticalPlaneMetadata,I,
    }
        return new{O,I}(output_metadata, inputs)
    end
end

"""
Validate the contributing intensity maps against the output and prepare their
incoherent combination.
"""
function prepare_incoherent_sum(output::IntensityMap,
    inputs::Vararg{IntensityMap,N}) where {N}
    N > 0 || throw(InvalidConfiguration(
        "incoherent accumulation requires at least one input"))
    _require_declared_intensity_spectral(output.metadata.spectral,
        "incoherent intensity output")
    _require_nonaliasing_intensity_inputs(output.values, inputs)
    metadata = ntuple(index -> begin
        input = inputs[index]
        _require_declared_intensity_spectral(input.metadata.spectral,
            "incoherent intensity input")
        require_incoherent_addition(output.metadata, input.metadata;
            label="incoherent intensity accumulation")
        input.metadata
    end, N)
    values = ntuple(index -> inputs[index].values, N)
    return PreparedIncoherentSum(_PREPARED_INCOHERENT_SUM_TOKEN,
        output.metadata, PreparedIncoherentInputs(metadata, values))
end

function prepare_incoherent_sum(output::IntensityMap,
    inputs::AbstractVector{<:IntensityMap})
    isempty(inputs) && throw(InvalidConfiguration(
        "incoherent accumulation requires at least one input"))
    _require_declared_intensity_spectral(output.metadata.spectral,
        "incoherent intensity output")
    _require_nonaliasing_intensity_inputs(output.values, inputs)

    first_input = first(inputs)
    first_metadata = first_input.metadata
    first_values = first_input.values
    metadata = Vector{typeof(first_metadata)}(undef, length(inputs))
    values = Vector{typeof(first_values)}(undef, length(inputs))
    slot = 1
    for input in inputs
        _require_homogeneous_prepared_input(typeof(first_metadata),
            typeof(input.metadata))
        _require_homogeneous_prepared_values(typeof(first_values),
            typeof(input.values))
        _require_declared_intensity_spectral(input.metadata.spectral,
            "incoherent intensity input")
        require_incoherent_addition(output.metadata, input.metadata;
            label="incoherent intensity accumulation")
        @inbounds metadata[slot] = input.metadata
        @inbounds values[slot] = input.values
        slot += 1
    end
    fixed_metadata = FixedSizeVectorDefault{typeof(first_metadata)}(metadata)
    fixed_values = FixedSizeVectorDefault{typeof(first_values)}(values)
    return PreparedIncoherentSum(_PREPARED_INCOHERENT_SUM_TOKEN,
        output.metadata,
        PreparedIncoherentInputs(fixed_metadata, fixed_values))
end

@inline function _require_homogeneous_prepared_input(
    ::Type{R}, ::Type{I}) where {
    R<:OpticalPlaneMetadata,I<:OpticalPlaneMetadata,
}
    R === I || throw(InvalidConfiguration(
        "vector incoherent inputs must have one concrete metadata type; got " *
        "$(R) and $(I)"))
    return nothing
end

@inline function _require_homogeneous_prepared_values(
    ::Type{R}, ::Type{I}) where {R<:AbstractArray,I<:AbstractArray}
    R === I || throw(InvalidConfiguration(
        "vector incoherent inputs must have one concrete storage type; got " *
        "$(R) and $(I)"))
    return nothing
end

@inline _require_declared_intensity_spectral(::MonochromaticChannel,
    ::AbstractString) = nothing

@inline _require_declared_intensity_spectral(::AchromaticSpectralCoordinate,
    ::AbstractString) = nothing

@inline _require_declared_intensity_spectral(::IntegratedSpectralChannel,
    ::AbstractString) = nothing

function _require_declared_intensity_spectral(::AbstractSpectralCoordinate,
    label::AbstractString)
    throw(InvalidConfiguration(
        "$label requires an explicit achromatic, monochromatic, or integrated spectral coordinate"))
end

"""
Combine the prepared input intensities into the destination map without adding coherent
field amplitudes.
"""
function accumulate_intensity!(output::IntensityMap,
    inputs::Tuple, plan::PreparedIncoherentSum)
    output.metadata === plan.output_metadata || throw(InvalidConfiguration(
        "intensity output does not match its prepared accumulation plan"))
    length(inputs) == length(plan.inputs.metadata) ||
        throw(DimensionMismatchError(
            "intensity input count does not match its prepared accumulation plan"))
    _require_prepared_intensity_inputs(output.values, inputs,
        plan.inputs.metadata, plan.inputs.values)
    fill!(output.values, zero(eltype(output.values)))
    _accumulate_prepared_intensity!(output.values, inputs)
    return output
end


function accumulate_intensity!(output::IntensityMap,
    inputs::AbstractVector{<:IntensityMap}, plan::PreparedIncoherentSum)
    output.metadata === plan.output_metadata || throw(InvalidConfiguration(
        "intensity output does not match its prepared accumulation plan"))
    length(inputs) == length(plan.inputs.metadata) ||
        throw(DimensionMismatchError(
            "intensity input count does not match its prepared accumulation plan"))
    _require_prepared_intensity_inputs(output.values, inputs,
        plan.inputs.metadata, plan.inputs.values)
    fill!(output.values, zero(eltype(output.values)))
    _accumulate_prepared_intensity!(output.values, inputs)
    return output
end

@inline _require_nonaliasing_intensity_inputs(::AbstractArray, ::Tuple{}) =
    nothing

@inline function _require_nonaliasing_intensity_inputs(output::AbstractArray,
    inputs::Tuple)
    input = first(inputs)
    Base.mightalias(output, input.values) && throw(InvalidConfiguration(
        "incoherent intensity output must not alias an input"))
    return _require_nonaliasing_intensity_inputs(output, Base.tail(inputs))
end


function _require_nonaliasing_intensity_inputs(output::AbstractArray,
    inputs::AbstractVector{<:IntensityMap})
    @inbounds for input in inputs
        Base.mightalias(output, input.values) && throw(InvalidConfiguration(
            "incoherent intensity output must not alias an input"))
    end
    return nothing
end

@inline _require_prepared_intensity_inputs(::AbstractArray, ::Tuple{},
    ::Tuple{}, ::Tuple{}) = nothing

@inline function _require_prepared_intensity_inputs(output::AbstractArray,
    inputs::Tuple, metadata::Tuple, values::Tuple)
    input = first(inputs)
    input.metadata === first(metadata) || throw(InvalidConfiguration(
        "intensity input does not match its prepared accumulation plan"))
    input.values === first(values) || throw(InvalidConfiguration(
        "intensity input storage does not match its prepared accumulation plan"))
    Base.mightalias(output, input.values) && throw(InvalidConfiguration(
        "incoherent intensity output must not alias an input"))
    return _require_prepared_intensity_inputs(output, Base.tail(inputs),
        Base.tail(metadata), Base.tail(values))
end


function _require_prepared_intensity_inputs(output::AbstractArray,
    inputs::AbstractVector{<:IntensityMap}, metadata::AbstractVector,
    values::AbstractVector)
    for (input, prepared_metadata, prepared_values) in
        zip(inputs, metadata, values)
        input.metadata === prepared_metadata || throw(InvalidConfiguration(
            "intensity input does not match its prepared accumulation plan"))
        input.values === prepared_values || throw(InvalidConfiguration(
            "intensity input storage does not match its prepared accumulation plan"))
        Base.mightalias(output, input.values) && throw(InvalidConfiguration(
            "incoherent intensity output must not alias an input"))
    end
    return nothing
end

@inline _accumulate_prepared_intensity!(output, ::Tuple{}) = output

@inline function _accumulate_prepared_intensity!(output, inputs::Tuple)
    output .+= first(inputs).values
    return _accumulate_prepared_intensity!(output, Base.tail(inputs))
end


function _accumulate_prepared_intensity!(output,
    inputs::AbstractVector{<:IntensityMap})
    @inbounds for input in inputs
        output .+= input.values
    end
    return output
end
