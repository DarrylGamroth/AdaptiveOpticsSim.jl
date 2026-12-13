"""Coherent transverse amplitudes along the physical x and y axes."""
struct JonesVector{T<:AbstractFloat}
    x::Complex{T}
    y::Complex{T}
end

function JonesVector(x::Number, y::Number)
    x, y = promote(float(complex(x)), float(complex(y)))
    return JonesVector(x, y)
end

"""A complex polarization transformation in physical Cartesian coordinates."""
struct JonesMatrix{T<:AbstractFloat}
    xx::Complex{T}
    xy::Complex{T}
    yx::Complex{T}
    yy::Complex{T}
end

function JonesMatrix(xx::Number, xy::Number, yx::Number, yy::Number)
    return JonesMatrix(promote(map(x -> float(complex(x)), (xx, xy, yx, yy))...)...)
end

@inline function Base.:*(j::JonesMatrix, e::JonesVector)
    return JonesVector(j.xx * e.x + j.xy * e.y, j.yx * e.x + j.yy * e.y)
end

@inline function Base.:*(a::JonesMatrix, b::JonesMatrix)
    x, y = a * JonesVector(b.xx, b.yx), a * JonesVector(b.xy, b.yy)
    return JonesMatrix(x.x, y.x, x.y, y.y)
end

Base.adjoint(j::JonesMatrix) = JonesMatrix(conj(j.xx), conj(j.yx), conj(j.xy), conj(j.yy))

"""Ideal linear polarizer transmitting along angle_rad measured from +x toward +y."""
function polarizer(angle_rad::Real)
    isfinite(angle_rad) || throw(InvalidConfiguration("polarizer angle must be finite"))
    s, c = sincos(float(angle_rad))
    return JonesMatrix(c * c, c * s, c * s, s * s)
end

"""
    retarder(angle_rad, retardance_rad)

Linear retarder with principal axis angle_rad from +x toward +y. Its phase
on that axis is −retardance_rad/2 and on the orthogonal axis +retardance_rad/2.
The common phase is zero. Positive retardance therefore denotes the phase of
the second axis relative to the first.
"""
function retarder(angle_rad::Real, retardance_rad::Real)
    isfinite(angle_rad) && isfinite(retardance_rad) ||
        throw(InvalidConfiguration("retarder angle and retardance must be finite"))
    angle, retardance = promote(float(angle_rad), float(retardance_rad))
    s, c = sincos(retardance / 2)
    return _geometric_jones(c, s, 2angle)
end

"""Ideal quarter-wave retarder along angle_rad."""
quarter_wave_plate(angle_rad::Real) = retarder(angle_rad, oftype(float(angle_rad), pi / 2))

"""Ideal half-wave retarder along angle_rad."""
half_wave_plate(angle_rad::Real) = retarder(angle_rad, oftype(float(angle_rad), pi))

@inline function _geometric_jones(c, s, phase)
    sn, cs = sincos(phase)
    diagonal = complex(c, -s * cs)
    cross = complex(zero(c), -s * sn)
    return JonesMatrix(diagonal, cross, cross, conj(diagonal))
end

"""Physical Stokes vector (I, Q, U, V) in the Cartesian Jones basis."""
struct StokesVector{T<:AbstractFloat}
    i::T
    q::T
    u::T
    v::T

    function StokesVector(i::T, q::T, u::T, v::T) where {T<:AbstractFloat}
        all(isfinite, (i, q, u, v)) && i >= 0 ||
            throw(InvalidConfiguration("Stokes values must be finite and intensity nonnegative"))
        polarized = hypot(q, u, v)
        isfinite(polarized) && polarized - i <= 8eps(T) * max(polarized, i) ||
            throw(InvalidConfiguration("polarized intensity exceeds total intensity"))
        return new{T}(i, q, u, v)
    end
end

StokesVector(i::Real, q::Real, u::Real, v::Real) =
    StokesVector(promote(float(i), float(q), float(u), float(v))...)

"""Hermitian positive semidefinite polarization coherency with Cxy = ⟨Ex conj(Ey)⟩."""
struct CoherencyMatrix{T<:AbstractFloat}
    xx::T
    yy::T
    xy::Complex{T}

    function CoherencyMatrix(xx::T, yy::T, xy::Complex{T}) where {T<:AbstractFloat}
        all(isfinite, (xx, yy, xy)) && xx >= 0 && yy >= 0 ||
            throw(InvalidConfiguration("coherency values must be finite with nonnegative diagonal"))
        limit = sqrt(xx) * sqrt(yy)
        magnitude = abs(xy)
        isfinite(magnitude) &&
            magnitude - limit <= 8eps(T) * max(magnitude, limit) ||
            throw(InvalidConfiguration("coherency matrix must be positive semidefinite"))
        return new{T}(xx, yy, xy)
    end
end

function CoherencyMatrix(xx::Real, yy::Real, xy::Number)
    xx, yy, re, im = promote(float(xx), float(yy), float(real(xy)), float(imag(xy)))
    return CoherencyMatrix(xx, yy, complex(re, im))
end

CoherencyMatrix(e::JonesVector) = CoherencyMatrix(abs2(e.x), abs2(e.y), e.x * conj(e.y))
CoherencyMatrix(s::StokesVector) = CoherencyMatrix(s.i / 2 + s.q / 2,
    s.i / 2 - s.q / 2, complex(s.u, -s.v) / 2)
StokesVector(c::CoherencyMatrix) = StokesVector(c.xx + c.yy, c.xx - c.yy,
    2real(c.xy), -2imag(c.xy))
StokesVector(e::JonesVector) = StokesVector(CoherencyMatrix(e))

"""
    JonesField(x::ElectricField, y::ElectricField)
    JonesField(prototype::ElectricField)

Two coherent polarization components with common plane metadata. The first
constructor binds existing disjoint fields. The second supplies zeroed
component fields on the prototype's backend and device.
"""
struct JonesField{X<:ElectricField,Y<:ElectricField} <: AbstractOpticalProduct
    x::X
    y::Y

    function JonesField(x::ElectricField, y::ElectricField)
        _require_jones_grid(x.metadata, y.metadata)
        _require_coherent_field(x.metadata.coherence)
        _require_coherent_field(y.metadata.coherence)
        Base.require_one_based_indexing(x.values, y.values)
        Base.mightalias(x.values, y.values) &&
            throw(InvalidConfiguration("Jones components must use disjoint storage"))
        return new{typeof(x),typeof(y)}(x, y)
    end
end

plane_metadata(field::JonesField) = plane_metadata(field.x)
backend(field::JonesField) = backend(field.x)

function JonesField(prototype::ElectricField)
    return _allocate_jones_field(prototype, prototype.metadata; initialize=true)
end

function _allocate_jones_field(prototype, metadata; initialize=false)
    x = _allocate_propagation_output(prototype, metadata; initialize)
    y = _allocate_propagation_output(prototype, metadata; initialize)
    return JonesField(x, y)
end

"""Return the x and y ElectricField components in that order."""
jones_components(field::JonesField) = (field.x, field.y)
field_values(field::JonesField) = (field.x.values, field.y.values)

function _require_jones_grid(input, output; require_numeric_type=true)
    require_same_plane_grid(input, output; label="Jones products", require_numeric_type)
    require_compatible_radiometry(input, output; label="Jones products")
    return nothing
end

"""
    JonesMap(metadata, xx, xy, yx, yy)

Bind four complex coefficient arrays with the declared plane geometry and
spectral coordinate. AchromaticSpectralCoordinate() admits any monochromatic
input. The bound coefficients must remain unchanged during application.
"""
struct JonesMap{M<:OpticalPlaneMetadata,A<:Tuple} <: AbstractOpticalProduct
    metadata::M
    coefficients::A

    function JonesMap(metadata::OpticalPlaneMetadata,
        xx::AbstractMatrix{<:Complex}, xy::AbstractMatrix{<:Complex},
        yx::AbstractMatrix{<:Complex}, yy::AbstractMatrix{<:Complex})
        coefficients = (xx, xy, yx, yy)
        Base.require_one_based_indexing(coefficients...)
        for array in coefficients
            validate_plane_storage(metadata, array; label="Jones map")
            _with_compute_device(metadata.device) do
                all(isfinite, array) || throw(InvalidConfiguration("Jones map samples must be finite"))
            end
        end
        return new{typeof(metadata),typeof(coefficients)}(metadata, coefficients)
    end
end

function _require_jones_map(metadata, map::JonesMap)
    require_same_plane_grid(metadata, map.metadata; label="Jones map and field",
        require_spectral=!(map.metadata.spectral isa AchromaticSpectralCoordinate))
    return map
end

"""Fill the coherent x and y components from one scalar field and Jones vector."""
function polarize!(out::JonesField, input::ElectricField, jones::JonesVector)
    _require_jones_grid(plane_metadata(out), input.metadata)
    _require_coherent_field(input.metadata.coherence)
    x, y = field_values(out)
    _reject_jones_overlap((x, y), (input.values,))
    T = eltype(x)
    px, py = T(jones.x), T(jones.y)
    _with_compute_device(input.metadata.device) do
        x .= px .* input.values
        y .= py .* input.values
        synchronize_backend!(execution_style(x))
    end
    return out
end

function _reject_jones_overlap(outputs, inputs)
    for out in outputs, input in inputs
        Base.mightalias(out, input) &&
            throw(InvalidConfiguration("Jones output and input storage overlap"))
    end
    return nothing
end

"""
    apply_jones!(out, field, element)

Apply one JonesMatrix or one sampled JonesMap. Exact in-place application is
allowed. Other overlap between component storage, or with map storage, is
rejected.
"""
function apply_jones!(out::JonesField, field::JonesField,
    element::Union{JonesMatrix,JonesMap})
    metadata = plane_metadata(field)
    _require_jones_grid(plane_metadata(out), metadata)
    x, y = field_values(field)
    ox, oy = field_values(out)
    (ox === x && oy === y) || _reject_jones_overlap((ox, oy), (x, y))
    coefficients = _jones_coefficients(metadata, element, (ox, oy))
    _with_compute_device(metadata.device) do
        _apply_jones!(execution_style(ox), ox, oy, x, y, coefficients)
    end
    return out
end

function _jones_coefficients(metadata, element::JonesMatrix, output)
    T = metadata.numeric_type
    return JonesMatrix(T(element.xx), T(element.xy), T(element.yx), T(element.yy))
end

function _jones_coefficients(metadata, element::JonesMap, output)
    _require_jones_map(metadata, element)
    _reject_jones_overlap(output, element.coefficients)
    return element.coefficients
end

@inline _jones_at(element::JonesMatrix, i) = element
@inline _jones_at(element::Tuple, i) =
    JonesMatrix(element[1][i], element[2][i], element[3][i], element[4][i])

@inline function _apply_jones_sample!(ox, oy, x, y, element, i)
    j = _jones_at(element, i)
    e = j * JonesVector(x[i], y[i])
    ox[i] = e.x
    oy[i] = e.y
    return nothing
end

function _apply_jones!(::ScalarCPUStyle, ox, oy, x, y, element)
    for i in eachindex(ox, oy, x, y)
        _apply_jones_sample!(ox, oy, x, y, element, i)
    end
    return nothing
end

@kernel function _apply_jones_kernel!(ox, oy, x, y, element)
    i = @index(Global, Linear)
    @inbounds _apply_jones_sample!(ox, oy, x, y, element, i)
end

function _apply_jones!(style::AcceleratorStyle, ox, oy, x, y, element)
    launch_kernel!(style, _apply_jones_kernel!, ox, oy, x, y, element; ndrange=length(ox))
    return nothing
end

# Factor the input coherency as two columns with stable pivoting on the
# larger diagonal. Each column is propagated as an independent Jones field.
function _coherency_modes(c::CoherencyMatrix{T}) where {T}
    c.xx < c.yy && return map(_swap_jones_axes,
        _coherency_modes(CoherencyMatrix(c.yy, c.xx, conj(c.xy))))
    z = zero(Complex{T})
    iszero(c.xx) && return (JonesVector(z, z), JonesVector(z, z))
    x = sqrt(c.xx)
    y = conj(c.xy) / x
    residual = max(zero(T), c.yy - abs2(y))
    return (JonesVector(complex(x), y), JonesVector(z, complex(sqrt(residual))))
end

_swap_jones_axes(e::JonesVector) = JonesVector(e.y, e.x)

"""
    JonesEnsemble(prototype::ElectricField)
    JonesEnsemble(fields::Tuple)

An incoherent collection of coherent Jones fields on a common plane. With a
scalar prototype, allocate two component fields for the two coherency modes.
"""
struct JonesEnsemble{F<:Tuple{JonesField,Vararg{JonesField}}} <: AbstractOpticalProduct
    fields::F

    function JonesEnsemble(fields::Tuple{JonesField,Vararg{JonesField}})
        metadata = plane_metadata(first(fields))
        for field in fields
            _require_jones_grid(metadata, plane_metadata(field))
        end
        return new{typeof(fields)}(fields)
    end
end

JonesEnsemble(prototype::ElectricField) = JonesEnsemble((JonesField(prototype), JonesField(prototype)))
plane_metadata(ensemble::JonesEnsemble) = plane_metadata(first(ensemble.fields))
backend(ensemble::JonesEnsemble) = backend(first(ensemble.fields))

"""Return the distinct coherent fields of an incoherent polarization ensemble."""
jones_modes(ensemble::JonesEnsemble) = ensemble.fields

"""Fill the two polarization modes of a shared spatially coherent scalar field."""
function polarize!(out::JonesEnsemble{<:Tuple{JonesField,JonesField}},
    input::ElectricField, coherency::CoherencyMatrix)
    fields = jones_modes(out)
    _reject_jones_overlap(field_values(fields[1]), field_values(fields[2]))
    for field in fields
        _reject_jones_overlap(field_values(field), (input.values,))
    end
    for (field, state) in zip(fields, _coherency_modes(coherency))
        polarize!(field, input, state)
    end
    return out
end

polarize!(out::JonesEnsemble, input::ElectricField, stokes::StokesVector) =
    polarize!(out, input, CoherencyMatrix(stokes))

const _JonesProduct = Union{JonesField,JonesEnsemble}
jones_modes(field::JonesField) = (field,)

"""Allocate an intensity product on the shared plane for an incoherent measurement."""
function IntensityMap(field::_JonesProduct)
    m = plane_metadata(field)
    storage = _with_compute_device(m.device) do
        values = similar(first(field_values(first(jones_modes(field)))),
            real(m.numeric_type), m.dimensions)
        fill!(values, zero(eltype(values)))
    end
    output = _plane_metadata(m.kind, m.dimensions, eltype(storage), m.backend, m.device;
        m.coordinate_domain, m.sampling, m.origin, m.centering, m.orientation, m.spectral,
        m.normalization, m.spatial_measure, coherence=IncoherentIntensityAddition())
    return IntensityMap(output, storage)
end

"""Measure total intensity by adding powers of both polarizations and all incoherent modes."""
function intensity!(out::IntensityMap, field::_JonesProduct)
    m = plane_metadata(field)
    _require_jones_grid(out.metadata, m; require_numeric_type=false)
    out.metadata.coherence isa IncoherentIntensityAddition ||
        throw(InvalidConfiguration("Jones intensity requires incoherent addition metadata"))
    eltype(out.values) === real(m.numeric_type) ||
        throw(InvalidConfiguration("Jones field and intensity precision must match"))
    modes = jones_modes(field)
    for mode in modes
        _reject_jones_overlap((out.values,), field_values(mode))
    end
    style = execution_style(out.values)
    _with_compute_device(m.device) do
        x, y = jones_components(first(modes))
        _intensity_async!(style, out.values, x.values)
        _accumulate_intensity_async!(style, out.values, y.values)
        for mode in Base.tail(modes), component in jones_components(mode)
            _accumulate_intensity_async!(style, out.values, component.values)
        end
        synchronize_backend!(style)
    end
    return out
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

"""
    vector_vortex(field, charge; retardance_rad, center_xy=(0,0), opaque_core_radius=0)

Sample the focal-plane geometric-phase retarder. Center and opaque-core
radius use the declared plane coordinate units. When a sample lands on the
singularity its converted amplitude is zero and its unconverted amplitude is
retained. Compose the map with pupil relay and Lyot stop stages for a
coronagraph. Finite-grid leakage depends on the upstream and downstream
sampling and the treatment of the vortex core.
"""
function vector_vortex(field::ElectricField, charge::Integer;
    retardance_rad::Real, center_xy::Tuple{Real,Real}=(0, 0), opaque_core_radius::Real=0)
    m = _require_cartesian_axes(field.metadata)
    m.kind isa FocalPlane || throw(InvalidConfiguration("vector vortex requires a focal plane"))
    all(isfinite, (retardance_rad, center_xy..., opaque_core_radius)) &&
        opaque_core_radius >= 0 ||
        throw(InvalidConfiguration("vortex geometry and retardance must be finite and radius nonnegative"))
    charge != 0 || throw(InvalidConfiguration("vector vortex charge must be nonzero"))
    T = real(m.numeric_type)
    s, c = sincos(T(retardance_rad) / 2)
    cx, cy = center_xy
    arrays = ntuple(_ -> Matrix{Complex{T}}(undef, m.dimensions), 4)
    for j in 1:m.dimensions[2], i in 1:m.dimensions[1]
        x, y = _optical_xy(m, i, j)
        dx, dy = x - cx, y - cy
        r = hypot(dx, dy)
        if r < opaque_core_radius
            jones = JonesMatrix(zero(T), zero(T), zero(T), zero(T))
        elseif iszero(r)
            jones = JonesMatrix(c, zero(T), zero(T), c)
        else
            jones = _geometric_jones(c, s, T(charge * atan(dy, dx)))
        end
        arrays[1][i, j] = jones.xx
        arrays[2][i, j] = jones.xy
        arrays[3][i, j] = jones.yx
        arrays[4][i, j] = jones.yy
    end
    coeffs = _with_compute_device(m.device) do
        map(arrays) do samples
            copyto!(similar(field.values), samples)
        end
    end
    return JonesMap(m, coeffs...)
end

vector_vortex(field::JonesField, charge::Integer; kwargs...) =
    vector_vortex(field.x, charge; kwargs...)

"""
    vector_apodizing_phase_plate(field, phase_rad; retardance_rad)

Sample a geometric-phase pupil plate. The +V to −V converted component
acquires +phase_rad, and the reverse component −phase_rad, apart from the
common conversion factor −i sin(retardance_rad/2).
"""
function vector_apodizing_phase_plate(field::ElectricField, phase_rad::AbstractMatrix{T};
    retardance_rad::Real) where {T<:AbstractFloat}
    m = field.metadata
    m.kind isa PupilPlane || throw(InvalidConfiguration("vAPP requires a pupil plane"))
    require_same_backend(field.values, phase_rad)
    compute_device(phase_rad) == m.device ||
        throw(InvalidConfiguration("vAPP phase and field must share one compute device"))
    size(phase_rad) == m.dimensions ||
        throw(DimensionMismatchError("vAPP phase and field grids differ"))
    T === real(m.numeric_type) ||
        throw(InvalidConfiguration("vAPP phase and field precision must match"))
    isfinite(retardance_rad) || throw(InvalidConfiguration("vAPP retardance must be finite"))
    s, c = sincos(T(retardance_rad) / 2)
    xx, cross, yy = _with_compute_device(m.device) do
        all(isfinite, phase_rad) || throw(InvalidConfiguration("vAPP phase must be finite"))
        ix, iy, iz = ntuple(_ -> similar(field.values), 3)
        ix .= complex.(c, (-s) .* cos.(phase_rad))
        iy .= complex.(zero(T), (-s) .* sin.(phase_rad))
        iz .= conj.(ix)
        synchronize_backend!(execution_style(ix))
        return ix, iy, iz
    end
    return JonesMap(m, xx, cross, cross, yy)
end

vector_apodizing_phase_plate(field::JonesField, phase_rad; kwargs...) =
    vector_apodizing_phase_plate(field.x, phase_rad; kwargs...)

"""
    StokesMap(field)

Allocate four real sampled Stokes components in I, Q, U, V order on the
plane of a Jones field or ensemble.
"""
struct StokesMap{M<:OpticalPlaneMetadata,A<:AbstractMatrix} <: AbstractOpticalProduct
    metadata::M
    values::NTuple{4,A}

    function StokesMap(metadata::OpticalPlaneMetadata,
        values::NTuple{4,A}) where {A<:AbstractMatrix{<:AbstractFloat}}
        for (i, array) in enumerate(values)
            validate_plane_storage(metadata, array; label="Stokes map")
            _reject_jones_overlap((array,), values[1:i-1])
        end
        metadata.coherence isa IncoherentIntensityAddition ||
            throw(InvalidConfiguration("Stokes maps require incoherent addition metadata"))
        return new{typeof(metadata),A}(metadata, values)
    end
end

function StokesMap(field::_JonesProduct)
    intensity = IntensityMap(field)
    m = intensity.metadata
    q, u, v = _with_compute_device(m.device) do
        map((1, 2, 3)) do _
            values = similar(intensity.values)
            fill!(values, zero(eltype(values)))
        end
    end
    return StokesMap(m, (intensity.values, q, u, v))
end

"""Return the real sampled Stokes arrays in I, Q, U, V order."""
stokes_values(map::StokesMap) = map.values

function _write_stokes!(out, field, first_mode)
    ix, qx, ux, vx = out
    x, y = field_values(field)
    if first_mode
        ix .= abs2.(x) .+ abs2.(y)
        qx .= abs2.(x) .- abs2.(y)
        ux .= 2 .* real.(x .* conj.(y))
        vx .= -2 .* imag.(x .* conj.(y))
    else
        ix .+= abs2.(x) .+ abs2.(y)
        qx .+= abs2.(x) .- abs2.(y)
        ux .+= 2 .* real.(x .* conj.(y))
        vx .+= -2 .* imag.(x .* conj.(y))
    end
    return nothing
end

"""Measure pointwise polarization, summing Stokes components across incoherent modes."""
function stokes!(out::StokesMap, field::_JonesProduct)
    m = plane_metadata(field)
    _require_jones_grid(out.metadata, m; require_numeric_type=false)
    eltype(first(out.values)) === real(m.numeric_type) ||
        throw(InvalidConfiguration("Jones field and Stokes precision must match"))
    modes = jones_modes(field)
    for mode in modes
        _reject_jones_overlap(out.values, field_values(mode))
    end
    _with_compute_device(m.device) do
        _write_stokes!(out.values, first(modes), true)
        for mode in Base.tail(modes)
            _write_stokes!(out.values, mode, false)
        end
        synchronize_backend!(execution_style(first(out.values)))
    end
    return out
end

struct _PreparedVectorPropagation{I<:_JonesProduct,O<:_JonesProduct,S<:Tuple,W<:Tuple}
    input::I
    output::O
    stages::S
    junctions::W
end

_prepare_vector_stage(field, jones::JonesMatrix) = (jones, plane_metadata(field))

function _prepare_vector_stage(field, map::JonesMap)
    metadata = plane_metadata(field)
    return (_require_jones_map(metadata, map), metadata)
end

function _prepare_vector_stage(field, scalar::Union{AbstractPropagationPlan,AbstractPropagationModel})
    model = _prepare_optical_stage(field.x, scalar)
    _require_model_match(field.x, model)
    return (model, propagation_output_metadata(model))
end

_prepare_vector_stage(field, builder) = _prepare_vector_stage(field, builder(field.x))

function _prepare_vector_stages(field, stage)
    model, metadata = _prepare_vector_stage(field, stage)
    return (model,), (), metadata
end

function _prepare_vector_stages(field, stage, next, remaining...)
    model, metadata = _prepare_vector_stage(field, stage)
    junction = _allocate_jones_field(field.x, metadata)
    stages, junctions, output = _prepare_vector_stages(junction, next, remaining...)
    return (model, stages...), (junction, junctions...), output
end

_vector_output(field::JonesField, metadata) =
    _allocate_jones_field(field.x, metadata; initialize=true)
_vector_output(ensemble::JonesEnsemble, metadata) =
    JonesEnsemble(map(field -> _vector_output(field, metadata), ensemble.fields))

"""
    prepare_vector_propagation(input, stage, remaining...)

Bind a Jones field or incoherent ensemble and a nonempty ordered sequence of
Jones matrices, Jones maps, or scalar propagation stages. A callable stage
receives the current scalar x field as a prototype and returns one of these
stages. Scalar workspaces and internal junctions are single-writer and are
reused serially across polarizations and incoherent modes.
"""
function prepare_vector_propagation(input::_JonesProduct, stage, remaining...)
    stages, junctions, metadata = _prepare_vector_stages(
        first(jones_modes(input)), stage, remaining...)
    output = _vector_output(input, metadata)
    return _PreparedVectorPropagation(input, output, stages, junctions)
end

"""Return the Jones field or ensemble retained by a prepared vector train."""
vector_propagation_output(owner::_PreparedVectorPropagation) = owner.output

_apply_vector_stage!(out, input, jones::Union{JonesMatrix,JonesMap}) =
    apply_jones!(out, input, jones)

function _apply_vector_stage!(out, input, scalar::AbstractPropagationModel)
    for (dest, source) in zip(jones_components(out), jones_components(input))
        propagate!(dest, source, scalar)
    end
    return out
end

_apply_vector_stages!(out, field, stages, ::Tuple{}) =
    _apply_vector_stage!(out, field, only(stages))

function _apply_vector_stages!(out, field, stages, junctions::Tuple)
    next = _apply_vector_stage!(first(junctions), field, first(stages))
    return _apply_vector_stages!(out, next, Base.tail(stages), Base.tail(junctions))
end

"""Update and return the bound vector-train output."""
function propagate!(owner::_PreparedVectorPropagation)
    for (out, input) in zip(jones_modes(owner.output), jones_modes(owner.input))
        _apply_vector_stages!(out, input, owner.stages, owner.junctions)
    end
    return owner.output
end
