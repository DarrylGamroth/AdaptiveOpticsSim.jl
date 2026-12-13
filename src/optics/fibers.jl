"""
    GaussianFiberMode(radius_m; center_m=(0, 0))

Circular Gaussian transverse mode. The radius is the 1/e field-amplitude
radius (half the mode-field diameter). The center is in physical x/y metres.
"""
struct GaussianFiberMode{T<:AbstractFloat}
    radius_m::T
    center_m::NTuple{2,T}

    function GaussianFiberMode(radius_m::Real; center_m::Tuple{Real,Real}=(0, 0))
        radius, cx, cy = promote(float(radius_m), float(center_m[1]), float(center_m[2]))
        isfinite(radius) && radius > 0 && isfinite(cx) && isfinite(cy) ||
            throw(InvalidConfiguration("Gaussian fiber radius must be positive and geometry finite"))
        return new{typeof(radius)}(radius, (cx, cy))
    end
end

"""Straight circular step-index guide in the scalar weak-guidance approximation."""
struct StepIndexFiber{T<:AbstractFloat}
    core_radius_m::T
    core_index::T
    cladding_index::T
    center_m::NTuple{2,T}

    function StepIndexFiber(core_radius_m::Real, core_index::Real, cladding_index::Real;
        center_m::Tuple{Real,Real}=(0, 0))
        a, ncore, nclad, x, y = promote(float(core_radius_m), float(core_index),
            float(cladding_index), float(center_m[1]), float(center_m[2]))
        all(isfinite, (a, ncore, nclad, x, y)) && a > 0 && ncore > nclad > 0 ||
            throw(InvalidConfiguration("step-index fiber requires a positive finite radius and ncore > nclad > 0"))
        return new{typeof(a)}(a, ncore, nclad, (x, y))
    end
end

"""A weak-guidance LP radial eigenmode and its normalized transverse wavenumbers."""
struct LPMode{T<:AbstractFloat}
    azimuthal_order::Int
    radial_order::Int
    u::T
    w::T
    beta_per_m::T
end

function _fiber_radial_zeros(order, limit)
    roots = Float64[]
    left = 0.0
    fleft = 1.0
    # J_order is positive immediately to the right of zero, and the spacing
    # of its positive roots exceeds this fixed search step.
    while left < limit
        right = min(left + 0.5, limit)
        fright = besselj(order, right)
        if !iszero(fright) && signbit(fleft) != signbit(fright)
            push!(roots, _fiber_bisect(u -> besselj(order, u), left, right, fleft))
        end
        left = right
        fleft = iszero(fright) ? fleft : fright
    end
    return roots
end

function _fiber_bisect(f, left, right, fleft)
    while nextfloat(left) < right
        mid = left + (right - left) / 2
        value = f(mid)
        iszero(value) && return mid
        if signbit(value) == signbit(fleft)
            left = mid
        else
            right = mid
        end
    end
    return abs(f(left)) <= abs(f(right)) ? left : right
end

@inline _cladding_w(v, u) = sqrt((v - u) * (v + u))

function _lp_residual(order, v, u)
    w = _cladding_w(v, u)
    # Clear the J pole. The ratio of exponentially scaled K functions
    # avoids underflow for large cladding parameter. The term vanishes at cutoff.
    kterm = iszero(w) ? zero(w) : w * besselkx(order - 1, w) / besselkx(order, w)
    return u * besselj(order - 1, u) + kterm * besselj(order, u)
end

"""
    lp_modes(fiber, wavelength_m)

Return radial LP solutions in increasing azimuthal and radial order. Each
positive azimuthal order has separate cosine and sine spatial components.
Modes at their cutoff are excluded. The weak-guidance model uses the
supplied indices at wavelength_m and reports the axial beta in inverse metres.
"""
function lp_modes(fiber::StepIndexFiber, wavelength_m::Real)
    isfinite(wavelength_m) && wavelength_m > 0 ||
        throw(InvalidConfiguration("fiber mode wavelength must be finite and positive"))
    k = 2pi / Float64(wavelength_m)
    ncore, nclad, a = Float64(fiber.core_index), Float64(fiber.cladding_index),
        Float64(fiber.core_radius_m)
    v = k * a * sqrt((ncore - nclad) * (ncore + nclad))
    isfinite(v) && v > 0 || throw(InvalidConfiguration("fiber normalized frequency is invalid"))
    radial_modes = LPMode{Float64}[]
    order = 0
    while true
        cutoffs = _fiber_radial_zeros(abs(order - 1), v)
        order == 0 && pushfirst!(cutoffs, 0.0)
        isempty(cutoffs) && break
        poles = _fiber_radial_zeros(order, v)
        for (radial_order, cutoff) in enumerate(cutoffs)
            left = iszero(cutoff) ? min(v / 2, 1e-6) : cutoff
            right = radial_order <= length(poles) ? poles[radial_order] : v
            left < right || continue
            residual = u -> _lp_residual(order, v, u)
            fleft, fright = residual(left), residual(right)
            if signbit(fleft) == signbit(fright)
                cutoff > 0 && v - cutoff <= 32eps(v) && continue
                throw(NumericalConditionError("cannot resolve the LP mode branch at this normalized frequency"))
            end
            u = _fiber_bisect(residual, left, right, fleft)
            w = _cladding_w(v, u)
            iszero(w) && throw(NumericalConditionError("LP mode is numerically indistinguishable from cutoff"))
            push!(radial_modes, LPMode(order, radial_order, u, w, hypot(k * nclad, w / a)))
        end
        order += 1
    end
    return radial_modes
end

"""Caller-sampled fiber modes with the input plane's geometry and spectral coordinate."""
struct SampledFiberModes{M<:OpticalPlaneMetadata,A<:AbstractArray}
    metadata::M
    values::A

    function SampledFiberModes(metadata::OpticalPlaneMetadata, values::AbstractArray{<:Number,3})
        backend(values) isa CPUBackend ||
            throw(InvalidConfiguration("sampled fiber coefficients must be provided on the host"))
        (size(values, 1), size(values, 2)) == metadata.dimensions && size(values, 3) > 0 ||
            throw(DimensionMismatchError("sampled modes must match the field grid and include at least one mode"))
        return new{typeof(metadata),typeof(values)}(metadata, values)
    end
end

"""An ordered set of independent Gaussian fiber-face overlaps."""
struct FiberArray{S<:Tuple{GaussianFiberMode,Vararg{GaussianFiberMode}}}
    modes::S
end

"""
    PhotonicLantern(modes, transfer)

Passive complex transfer from orthonormal multimode entrance amplitudes to
single-mode output ports. Columns follow the entrance mode order. Supply a
separate transfer at each wavelength when the response is chromatic.
"""
struct PhotonicLantern{M,A<:AbstractMatrix}
    modes::M
    transfer::A

    function PhotonicLantern(modes::Union{SampledFiberModes,StepIndexFiber},
        transfer::AbstractMatrix{<:Number})
        backend(transfer) isa CPUBackend ||
            throw(InvalidConfiguration("photonic lantern transfer must be provided on the host"))
        !isempty(transfer) && all(isfinite, transfer) ||
            throw(InvalidConfiguration("photonic lantern transfer must be finite and nonempty"))
        coefficients = Matrix(complex.(float.(transfer)))
        tol = 32eps(real(eltype(coefficients))) * max(size(coefficients)...)
        opnorm(coefficients) <= 1 + tol ||
            throw(InvalidConfiguration("photonic lantern transfer must be passive"))
        return new{typeof(modes),typeof(coefficients)}(modes, coefficients)
    end
end

"""Complex modal amplitudes indexed by port then polarization component."""
struct FiberAmplitudes{A<:AbstractMatrix,S<:MonochromaticChannel,N<:AbstractOpticalNormalization}
    values::A
    spectral::S
    normalization::N
end

"""Return retained complex amplitudes. Columns are scalar or Cartesian x then y."""
modal_amplitudes(result::FiberAmplitudes) = result.values
wavelength(result::FiberAmplitudes) = result.spectral.wavelength_m

function _fiber_focal_scale(::MetricCoordinates, focal_length)
    isnothing(focal_length) ||
        throw(InvalidConfiguration("metric focal coordinates already use metres"))
    return 1.0
end

function _fiber_focal_scale(::AngularCoordinates, focal_length)
    !isnothing(focal_length) && isfinite(focal_length) && focal_length > 0 ||
        throw(InvalidConfiguration("angular fiber coupling requires a positive focal_length_m"))
    return Float64(focal_length)
end

function _fiber_focal_scale(::AbstractPlaneCoordinateDomain, focal_length)
    throw(InvalidConfiguration("analytic fiber modes require metric or angular focal coordinates"))
end

_fiber_anchor(field::ElectricField) = field
_fiber_anchor(field::JonesField) = field.x
_fiber_anchor(field::JonesEnsemble) = _fiber_anchor(first(field.fields))

function _fiber_field_weights(metadata, explicit_weights)
    if isnothing(explicit_weights)
        metadata.spatial_measure isa PointSampledMeasure &&
            throw(InvalidConfiguration("point-sampled fiber coupling requires quadrature_weights"))
        return fill(Float64(prod(metadata.sampling)), metadata.dimensions)
    end
    size(explicit_weights) == metadata.dimensions ||
        throw(DimensionMismatchError("fiber quadrature must match the input plane"))
    backend(explicit_weights) isa CPUBackend ||
        throw(InvalidConfiguration("fiber quadrature weights must be provided on the host"))
    return Matrix{Float64}(explicit_weights)
end

_fiber_input_weight(::CellIntegratedMeasure, weight) = sqrt(weight)
_fiber_input_weight(::Union{PointSampledMeasure,SpatialDensityMeasure}, weight) = weight
function _fiber_input_weight(::AbstractSpatialMeasure, weight)
    throw(InvalidConfiguration("fiber coupling requires a declared spatial measure"))
end

function _gaussian_samples(mode::GaussianFiberMode, metadata, scale)
    cx, cy = mode.center_m
    return map(CartesianIndices(metadata.dimensions)) do index
        x, y = _optical_xy(metadata, Tuple(index)...)
        radius = hypot(scale * x - cx, scale * y - cy) / mode.radius_m
        exp(-abs2(radius))
    end
end

function _fiber_samples(mode::GaussianFiberMode, metadata, focal_length)
    scale = _fiber_focal_scale(metadata.coordinate_domain, focal_length)
    return reshape(_gaussian_samples(mode, metadata, scale), :, 1)
end

function _fiber_samples(array::FiberArray, metadata, focal_length)
    scale = _fiber_focal_scale(metadata.coordinate_domain, focal_length)
    return reduce(hcat, map(mode -> vec(_gaussian_samples(mode, metadata, scale)), array.modes);
        init=Matrix{Float64}(undef, prod(metadata.dimensions), 0))
end

function _fiber_samples(modes::SampledFiberModes, metadata, focal_length)
    isnothing(focal_length) ||
        throw(InvalidConfiguration("sampled fiber modes already declare their coordinate grid"))
    require_same_plane_grid(metadata, modes.metadata; label="sampled fiber mode plane",
        require_numeric_type=false)
    return reshape(modes.values, prod(metadata.dimensions), :)
end

function _fiber_samples(fiber::StepIndexFiber, metadata, focal_length)
    scale = _fiber_focal_scale(metadata.coordinate_domain, focal_length)
    modes = lp_modes(fiber, electric_field_wavelength(metadata.spectral))
    n = sum(mode -> iszero(mode.azimuthal_order) ? 1 : 2, modes)
    basis = Matrix{Float64}(undef, prod(metadata.dimensions), n)
    index = 1
    for mode in modes
        order = mode.azimuthal_order
        cladding_boundary = besselkx(order, mode.w)
        core_boundary = besselj(order, mode.u)
        cx, cy = fiber.center_m
        for (sample, cell) in enumerate(CartesianIndices(metadata.dimensions))
            x, y = _optical_xy(metadata, Tuple(cell)...)
            dx, dy = scale * x - cx, scale * y - cy
            radius = hypot(dx, dy) / fiber.core_radius_m
            radial = if radius <= 1
                besselj(order, mode.u * radius)
            else
                argument = mode.w * radius
                core_boundary * exp(mode.w - argument) * besselkx(order, argument) / cladding_boundary
            end
            if iszero(order)
                basis[sample, index] = radial
            else
                sa, ca = sincos(order * atan(dy, dx))
                basis[sample, index] = radial * ca
                basis[sample, index + 1] = radial * sa
            end
        end
        index += iszero(order) ? 1 : 2
    end
    return basis
end

function _fiber_overlap_matrix(mode, metadata, focal_length, weights, gram_atol)
    samples = _fiber_samples(mode, metadata, focal_length)
    all(isfinite, samples) || throw(InvalidConfiguration("fiber mode samples must be finite"))
    weighted = samples .* sqrt.(weights)
    norms = vec(sqrt.(sum(abs2, weighted; dims=1)))
    all(value -> isfinite(value) && value > 0, norms) ||
        throw(InvalidConfiguration("every fiber mode must have positive sampled power"))
    if !(mode isa FiberArray)
        weighted ./= transpose(norms)
        error = opnorm(weighted' * weighted - I)
        error <= gram_atol || throw(InvalidConfiguration(
            "fiber modes are not orthogonal on the sampled grid (Gram error $(error))"))
    end
    input_weight = map(weight -> _fiber_input_weight(metadata.spatial_measure, weight), weights)
    return (samples .* input_weight ./ transpose(norms))'
end

function _fiber_overlap_matrix(lantern::PhotonicLantern, metadata, focal_length, weights, gram_atol)
    overlap = _fiber_overlap_matrix(lantern.modes, metadata, focal_length, weights, gram_atol)
    size(lantern.transfer, 2) == size(overlap, 1) ||
        throw(DimensionMismatchError("lantern columns must match the entrance mode count"))
    return lantern.transfer * overlap
end

struct _FiberCouplingPlan{M<:OpticalPlaneMetadata,C<:AbstractMatrix,S}
    metadata::M
    projection::C
    coefficients::S
end

struct _PreparedFiberCoupling{P<:_FiberCouplingPlan,I,O,X<:Tuple,Y<:Tuple}
    plan::P
    input::I
    output::O
    field_vectors::X
    amplitude_vectors::Y
end

_fiber_inputs(input::ElectricField) = ((vec(input.values),),)
_fiber_inputs(input::JonesField) = (map(vec, field_values(input)),)
_fiber_inputs(input::JonesEnsemble) = map(mode -> only(_fiber_inputs(mode)), input.fields)
_fiber_outputs(out::FiberAmplitudes) = (ntuple(i -> view(out.values, :, i), size(out.values, 2)),)
_fiber_outputs(out::Tuple) = map(port -> only(_fiber_outputs(port)), out)

function _allocate_fiber_output(anchor, metadata, n, fields)
    results = map(fields) do pol
        values = similar(anchor.values, metadata.numeric_type, n, length(pol))
        fill!(values, zero(eltype(values)))
        FiberAmplitudes(values, metadata.spectral, metadata.normalization)
    end
    return results
end

_default_gram_tolerance(::SampledFiberModes) = 1e-8
_default_gram_tolerance(::StepIndexFiber) = 1e-4
_default_gram_tolerance(lantern::PhotonicLantern) = _default_gram_tolerance(lantern.modes)
_default_gram_tolerance(::Union{GaussianFiberMode,FiberArray}) = 1e-8

"""
    prepare_fiber_coupling(field, modes; focal_length_m, quadrature_weights, gram_atol)

Prepare coherent overlaps on the field's monochromatic focal grid. Modes
are normalized on the represented quadrature domain. With cell-integrated
fields, the field amplitudes already include the square root of the same cell
weights. A point-sampled field requires explicit quadrature weights. Analytic
modes on angular grids need a focal length for the small-angle plate scale.
The projection is built on the host, converted to the field precision and
placed on its device during preparation. Repeated coupling uses the bound
field and output. For an incoherent ensemble, outputs retain separate
amplitudes for each coherent mode.
"""
function prepare_fiber_coupling(field::Union{ElectricField,JonesField,JonesEnsemble},
    modes::Union{GaussianFiberMode,StepIndexFiber,SampledFiberModes,FiberArray,PhotonicLantern};
    focal_length_m::Union{Nothing,Real}=nothing,
    quadrature_weights::Union{Nothing,AbstractMatrix{<:Real}}=nothing,
    gram_atol::Real=_default_gram_tolerance(modes))
    anchor = _fiber_anchor(field)
    metadata = _require_cartesian_axes(anchor.metadata)
    metadata.kind isa FocalPlane || throw(InvalidConfiguration("fiber coupling requires a focal plane"))
    metadata.coherence isa CoherentFieldCombination ||
        throw(InvalidConfiguration("fiber input components must be coherent fields"))
    electric_field_wavelength(anchor)
    isfinite(gram_atol) && 0 <= gram_atol < 1 ||
        throw(InvalidConfiguration("fiber Gram tolerance must be finite and in [0, 1)"))
    weights = vec(_fiber_field_weights(metadata, quadrature_weights))
    all(value -> isfinite(value) && value > 0, weights) ||
        throw(InvalidConfiguration("fiber quadrature weights must be finite and positive"))
    projection = Matrix{metadata.numeric_type}(
        _fiber_overlap_matrix(modes, metadata, focal_length_m, weights, gram_atol))
    field_vectors = _fiber_inputs(field)
    coefficients, results = _with_compute_device(metadata.device) do
        coefficients = copyto!(
            similar(anchor.values, metadata.numeric_type, size(projection)), projection)
        output = _allocate_fiber_output(anchor, metadata, size(projection, 1), field_vectors)
        synchronize_backend!(execution_style(coefficients))
        return coefficients, output
    end
    output = _select_fiber_output(field, results)
    plan = _FiberCouplingPlan(metadata, coefficients, _prepare_optical_mul(coefficients))
    return _PreparedFiberCoupling(plan, field, output,
        field_vectors, _fiber_outputs(output))
end

_select_fiber_output(::JonesEnsemble, results) = results
_select_fiber_output(::Union{ElectricField,JonesField}, results) = only(results)

"""Return the retained fiber amplitudes of a prepared coupling model."""
fiber_output(owner::_PreparedFiberCoupling) = owner.output

"""Write and return the bound modal amplitudes using the latest field samples."""
function couple!(owner::_PreparedFiberCoupling)
    plan = owner.plan
    _with_optical_device(plan.projection) do
        for (outputs, fields) in zip(owner.amplitude_vectors, owner.field_vectors)
            for (out, field) in zip(outputs, fields)
                _enqueue_mul!(out, plan.projection, field, plan.coefficients)
            end
        end
        synchronize_backend!(execution_style(plan.projection))
    end
    return owner.output
end

"""
    modal_power!(out, amplitudes)

Write one power per mode or port, adding polarization components and
incoherent realizations in power. Array ports are individual overlaps.
"""
function modal_power!(out::AbstractVector{T}, amplitudes::FiberAmplitudes) where {T<:AbstractFloat}
    return modal_power!(out, (amplitudes,))
end

function modal_power!(out::AbstractVector{T},
    amplitudes::Tuple{FiberAmplitudes,Vararg{FiberAmplitudes}}) where {T<:AbstractFloat}
    first_result = first(amplitudes)
    device = compute_device(out)
    for result in amplitudes
        values = result.values
        require_same_backend(out, values)
        compute_device(values) == device ||
            throw(InvalidConfiguration("modal power and amplitudes must share one compute device"))
        Base.mightalias(out, values) &&
            throw(InvalidConfiguration("modal power and amplitude storage must be disjoint"))
        length(out) == size(values, 1) ||
            throw(DimensionMismatchError("modal power output and amplitude channels differ"))
        eltype(values) === Complex{T} ||
            throw(InvalidConfiguration("modal power and amplitude precision must match"))
        result.spectral == first_result.spectral && result.normalization == first_result.normalization ||
            throw(InvalidConfiguration("modal power requires compatible spectral and radiometric scales"))
    end
    _with_compute_device(device) do
        fill!(out, zero(T))
        for result in amplitudes
            for column in axes(result.values, 2)
                @views out .+= abs2.(result.values[:, column])
            end
        end
        synchronize_backend!(execution_style(out))
    end
    return out
end

struct _PreparedVortexFiberNulling{I<:ElectricField,A<:AbstractMatrix,S<:ElectricField,
    P<:AbstractPropagationModel,F<:_PreparedFiberCoupling}
    input::I
    phase::A
    apodized::S
    propagation::P
    injection::F
end

"""
    prepare_vortex_fiber_nulling(pupil, propagation, fiber, charge;
        center_m=(0, 0), coupling_keywords...)

Prepare an ideal scalar vortex phase at a metric pupil, propagation to the
fiber-face plane, and coupling there. The phase is exp(i charge θ), with θ
measured around center_m. Samples within coordinate roundoff of the center
are zeroed. The supplied scalar model and its workspace are used serially.
Forward coupling preserves
the complex phase. There is no Lyot stop in this pupil-plane VFN geometry.
"""
function prepare_vortex_fiber_nulling(pupil::ElectricField,
    propagation::Union{AbstractPropagationModel,AbstractPropagationPlan},
    fiber::GaussianFiberMode, charge::Integer; center_m::Tuple{Real,Real}=(0, 0),
    coupling_keywords...)
    m = _require_cartesian_axes(pupil.metadata)
    m.kind isa PupilPlane || throw(InvalidConfiguration("vortex fiber nulling requires a pupil plane"))
    require_metric_coordinates(m; label="vortex fiber nulling pupil")
    all(isfinite, center_m) && !iszero(charge) ||
        throw(InvalidConfiguration("vortex fiber nulling requires a finite center and nonzero charge"))
    apodized = _allocate_propagation_output(pupil, m)
    propagation = _prepare_optical_stage(apodized, propagation)
    focal = ElectricField(apodized, propagation)
    axes = _mask_coordinate_map(m)
    phase_samples = map(CartesianIndices(m.dimensions)) do index
        dx, dy = _vortex_offset(m, index, axes, center_m)
        return iszero(dx) && iszero(dy) ? zero(m.numeric_type) :
            m.numeric_type(cis(charge * atan(dy, dx)))
    end
    phase = _with_compute_device(m.device) do
        copyto!(similar(pupil.values), phase_samples)
    end
    coupling = prepare_fiber_coupling(focal, fiber; coupling_keywords...)
    return _PreparedVortexFiberNulling(pupil, phase, apodized, propagation, coupling)
end

fiber_output(owner::_PreparedVortexFiberNulling) = fiber_output(owner.injection)

function couple!(owner::_PreparedVortexFiberNulling)
    m = owner.input.metadata
    return _with_compute_device(m.device) do
        owner.apodized.values .= owner.phase .* owner.input.values
        synchronize_backend!(execution_style(owner.apodized.values))
        propagate!(owner.injection.input, owner.apodized, owner.propagation)
        return couple!(owner.injection)
    end
end
