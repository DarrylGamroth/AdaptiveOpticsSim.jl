# Veijola (MSM 2002), Eqs. 4–5 and 17–18.
# https://briefs.techconnect.org/wp-content/volumes/MSM2002/pdf/121.pdf
# Each end contributes half the channel elongation. Return twice the
# extrapolation length divided by the side length, a dimensionless ratio.
function _edge_ratio(kn, aspect)
    d = sqrt(π) / (2 * kn)
    return (8 / (3π * aspect)) * (1 + 2.471 * d^(-0.659)) /
        (1 + 0.5 * d^(-0.5) * aspect^(-0.238))
end

# Wilke's dilute mixture rule (doi:10.1063/1.1747673). For an ambient
# perimeter use Li–Hughes (Minikes et al., Eq. 23, doi:10.1088/0960-1317/15/9/019).
# For a resistive perimeter use Veijola's channel law with its end correction.
# Approximate mixtures by adding pressure drops at common volume flux.
function _film_transport(components, density, gap, resistive, kn_range)
    height = gap.gap_m
    viscosity = resistance_a = resistance_b = 0.0
    minimum_kn = Inf
    for i in components
        kn = inv(height * _inverse_path(i, components, density))
        0 < kn <= 10 || throw(InvalidConfiguration(
            "Reynolds gaps require Kn ≤ 10 for each species and gap"))
        first(kn_range) <= kn < last(kn_range) || throw(InvalidConfiguration(
            "each gap and gas species needs $(first(kn_range)) ≤ Kn < $(last(kn_range))"))
        minimum_kn = min(minimum_kn, kn)
        denominator = 0.0
        for j in components
            mass_ratio = i.molar_mass_kg_mol / j.molar_mass_kg_mol
            viscosity_ratio = i.dynamic_viscosity_pa_s / j.dynamic_viscosity_pa_s
            phi = (1 + sqrt(viscosity_ratio / sqrt(mass_ratio)))^2 / sqrt(8 * (1 + mass_ratio))
            denominator += j.mole_fraction * phi
        end
        correction = resistive ? 9.638 * kn^1.159 : 6.8636 * kn^0.9906
        share = i.mole_fraction * i.dynamic_viscosity_pa_s / (denominator * (1 + correction))
        viscosity += share
        if resistive
            resistance_a += share * _edge_ratio(kn, gap.length_m / height)
            resistance_b += share * _edge_ratio(kn, gap.width_m / height)
        end
    end
    isfinite(viscosity) && viscosity > 0 ||
        throw(InvalidConfiguration("effective film viscosity exceeds Float64 range"))
    return viscosity, minimum_kn, resistance_a / viscosity, resistance_b / viscosity
end

# Robin pressure boundary u + ℓ ∂ₙu = 0. With r = 2ℓ/side and q the
# wavenumber times the half-side, q + atan(r q) = nπ/2. Newton iteration
# starts at a lower bound on this increasing, concave branch.
function _film_root(n, r)
    target = n * (π / 2)
    iszero(r) && return target
    q = max(target / (1 + r), target - π / 2)
    for _ in 1:8
        residual = q - target + atan(r * q)
        abs(residual) <= 4 * eps(target) && return q
        q -= residual / (1 + r / (1 + (r * q)^2))
    end
    throw(InvalidConfiguration("film pressure eigenvalue did not converge"))
end

# Area mean of s * (-Δ)⁻¹s. Expand along the short side and integrate
# the hyperbolic solution on the long side analytically. A centered tilt
# s = 2x/L - 1 excites only even harmonics along the length.
function _film_shape(a, b, tilt, ra, rb)
    short, long = minmax(a, b)
    r, t = a <= b ? (ra, rb) : (rb, ra)
    tilt_across = tilt && a > b
    tilt_short = tilt && a <= b
    first_mode = tilt_short ? 2 : 1
    series = 0.0
    # Terms decay at least as n⁻⁴. At zero resistance q = nπ/2.
    for n in first_mode:2:1024
        q = _film_root(n, r)
        z = q * (long / short)
        th = tanh(z)
        weight = if tilt_across
            1/3 - (1 + t) * (1 - th / z) / (z * (th + t * z))
        else
            1 - th / (z * (1 + t * z * th))
        end
        # Squared projection onto the normalized pressure mode divided
        # by its eigenvalue, with the common short²/2 factored out.
        series += weight / ((1 + r + (r * q)^2) * q^4)
    end
    return short^2 / 2 * (tilt_short ? (1 + r)^2 : 1) * series
end

function _reynolds_damping(geometry, pressure, temperature, frequency, components, resistive;
        kn_range=(0.0, Inf))
    _gas_fields(geometry, (:effective_mass_kg, :motion, :gaps))
    mass = _gas_quantity(geometry.effective_mass_kg, :effective_mass_kg)
    geometry.motion in (:piston, :tilt) ||
        throw(InvalidConfiguration("Reynolds motion must be :piston or :tilt"))
    tilt = geometry.motion === :tilt
    gaps = _gas_records(geometry.gaps, (:length_m, :width_m, :gap_m))
    density = pressure / (1.380649e-23 * temperature)
    squeeze = spring_bound = 0.0
    min_knudsen = Inf
    for gap in gaps
        a, b, h = gap.length_m, gap.width_m, gap.gap_m
        h <= 0.1 * min(a, b) || throw(InvalidConfiguration(
            "Reynolds gap must be at most one tenth of the shorter side"))
        iszero(pressure) && continue
        viscosity, kn, ra, rb =
            _film_transport(components, density, gap, resistive, kn_range)
        min_knudsen = min(min_knudsen, kn)
        # Slowest pressure mode driven by this shape. Each mode's viscous
        # term differs from its static value by a factor 1/(1 + (ωτ)²).
        eigenvalue = (2 * _film_root(tilt ? 2 : 1, ra) / a)^2 +
            (2 * _film_root(1, rb) / b)^2
        tau = 12 * viscosity / (pressure * h^2 * eigenvalue)
        0 < 2π * frequency * tau <= 0.2 || throw(InvalidConfiguration(
            "Reynolds pressure relaxation requires 2πfτ ≤ 0.2"))
        drag = 12 * viscosity * a * b * _film_shape(a, b, tilt, ra, rb) / h^3
        isfinite(drag) && drag > 0 ||
            throw(InvalidConfiguration("Reynolds drag exceeds Float64 range"))
        squeeze += drag
        spring_bound += drag * tau / mass
    end
    # At resonance the neglected gas stiffness divided by modal stiffness
    # is bounded by Σ c τ / m, using the slowest driven mode in each gap.
    spring_bound <= 0.01 || throw(InvalidConfiguration(
        "gas stiffness bound exceeds 1% of the specified mechanical stiffness"))
    damping = squeeze / (4π * frequency * mass)
    isfinite(damping) && (iszero(pressure) || damping > 0) ||
        throw(InvalidConfiguration("Reynolds damping exceeds Float64 range"))
    return (; kinetic_kg_s=0.0, squeeze_kg_s=squeeze, damping_ratio=damping, min_knudsen)
end

"""
    continuum_damping(geometry; natural_frequency_hz, vacuum_damping_ratio,
        temperature_k, components, pressure_pa, reference_pressure_pa,
        reference_damping_ratio)

Estimate the **total** damping ratio at one continuum operating point from
one measured total ratio in slip flow. Use the same mode, rectangular gap
geometry, gas and temperature for both pressures. See [`gas_damping`](@ref)
for the Reynolds geometry and gas component fields. Supply absolute pressures
in Pa. Every species and gap must have 0.01 ≤ Kn < 0.1 at the reference and
Kn < 0.01 at the target.

Return `damping_ratio`, `edge_weight` (0 for ambient edges, 1 for resistive
edges), `clipped` and `reference_residual` (predicted minus measured ratio).
The weight is assumed constant between the two operating points. Clipping
means the measurement falls outside the prediction interval. Check the
residual and validate the estimate on the device. For a known target response
use that measurement directly.

Pass the total ratio to [`prepare_dm_response`](@ref) without gas loading.
"""
function continuum_damping(geometry; natural_frequency_hz, vacuum_damping_ratio,
        temperature_k, components, pressure_pa, reference_pressure_pa,
        reference_damping_ratio)
    frequency = _gas_quantity(natural_frequency_hz, :natural_frequency_hz)
    vacuum = _gas_quantity(vacuum_damping_ratio, :vacuum_damping_ratio)
    reference = _gas_quantity(reference_damping_ratio, :reference_damping_ratio)
    reference > vacuum || throw(InvalidConfiguration(
        "measured slip-flow damping must exceed vacuum damping"))
    temperature = _gas_quantity(temperature_k, :temperature_k)
    species = _gas_components(components, true)
    pressure = _gas_quantity(pressure_pa, :pressure_pa)
    lower = _gas_quantity(reference_pressure_pa, :reference_pressure_pa)
    lower < pressure || throw(InvalidConfiguration(
        "reference pressure must be lower than the continuum pressure"))

    function totals(p, kn_range)
        return map((false, true)) do resistive
            load = _reynolds_damping(geometry, p, temperature, frequency, species,
                resistive; kn_range)
            total = vacuum + load.damping_ratio
            isfinite(total) || throw(InvalidConfiguration("total damping exceeds Float64 range"))
            return total
        end
    end
    ambient, edge = totals(lower, (0.01, 0.1))
    isapprox(ambient, edge) && throw(InvalidConfiguration(
        "slip-flow predictions are indistinguishable"))
    # Project onto the interval before dividing, independent of endpoint order.
    bounded = clamp(reference, minmax(ambient, edge)...)
    weight = (bounded - ambient) / (edge - ambient)
    a, b = totals(pressure, (0.0, 0.01))
    estimate = a + weight * (b - a)
    return (; damping_ratio=estimate, edge_weight=weight, clipped=bounded != reference,
        reference_residual=bounded - reference)
end
