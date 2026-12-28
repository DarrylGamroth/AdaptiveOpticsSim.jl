# Wilke's dilute mixture rule (doi:10.1063/1.1747673). Apply the Li–Hughes
# correction to each species' share using its path in the mixture. This
# interpolation for mixtures is approximate. The single-gas result is
# Eq. 23 of Minikes et al. (doi:10.1088/0960-1317/15/9/019).
function _film_viscosity(components, density, height)
    viscosity = 0.0
    minimum_kn = Inf
    for i in components
        kn = inv(height * _inverse_path(i, components, density))
        0 < kn <= 10 || throw(InvalidConfiguration(
            "Reynolds gaps require Kn ≤ 10 for each species and gap"))
        minimum_kn = min(minimum_kn, kn)
        denominator = 0.0
        for j in components
            mass_ratio = i.molar_mass_kg_mol / j.molar_mass_kg_mol
            viscosity_ratio = i.dynamic_viscosity_pa_s / j.dynamic_viscosity_pa_s
            phi = (1 + sqrt(viscosity_ratio / sqrt(mass_ratio)))^2 / sqrt(8 * (1 + mass_ratio))
            denominator += j.mole_fraction * phi
        end
        viscosity += i.mole_fraction * i.dynamic_viscosity_pa_s /
            (denominator * (1 + 6.8636 * kn^0.9906))
    end
    return viscosity, minimum_kn
end

# Area mean of s * (-Δ)⁻¹s with zero pressure at all four edges. Expand
# along the short side to avoid cancellation in the hyperbolic functions,
# and integrate the solution along the long side analytically. Centered
# tilt s = 2x/L - 1 excites only even harmonics along the length.
function _film_shape(length_m, width_m, tilt)
    short, long = minmax(length_m, width_m)
    tilt_across = tilt && length_m > width_m
    first_mode = tilt && !tilt_across ? 2 : 1
    series = 0.0
    # The omitted tail is bounded by the sum of 1/n⁴ beyond 1024.
    for n in first_mode:2:1024
        z = (π / 2) * n * (long / short)
        weight = tilt_across ? 1/3 - inv(z * tanh(z)) + inv(z)^2 : 1 - tanh(z) / z
        series += weight / n^4
    end
    return 8 * short^2 / π^4 * series
end

function _reynolds_damping(geometry, pressure, temperature, frequency, components)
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
        viscosity, kn = _film_viscosity(components, density, h)
        min_knudsen = min(min_knudsen, kn)
        # Slowest pressure mode driven by this shape. Each mode's viscous
        # term differs from its static value by a factor 1/(1 + (ωτ)²).
        eigenvalue = π^2 * ((tilt ? 4 : 1) / a^2 + 1 / b^2)
        tau = 12 * viscosity / (pressure * h^2 * eigenvalue)
        0 < 2π * frequency * tau <= 0.2 || throw(InvalidConfiguration(
            "Reynolds pressure relaxation requires 2πfτ ≤ 0.2"))
        drag = 12 * viscosity * a * b * _film_shape(a, b, tilt) / h^3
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
