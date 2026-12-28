# Cold reduction of a rarefied gas load to the existing viscous oscillator.
# See https://doi.org/10.3390/s21072566, equations 1, 4 and 8–11.
function _gas_fields(spec, required, optional=())
    spec isa NamedTuple && all(k -> haskey(spec, k), required) &&
        all(k -> k in required || k in optional, keys(spec)) ||
        throw(InvalidConfiguration("expected gas fields $required with optional $optional"))
    return spec
end

function _gas_quantity(x, label; allow_zero=false)
    x isa Real && !(x isa Bool) && isfinite(Float64(x)) &&
        (allow_zero ? x >= 0 : x > 0) && (iszero(x) || !iszero(Float64(x))) ||
        throw(InvalidConfiguration("invalid gas damping parameter $label"))
    return Float64(x)
end

function _gas_records(spec, fields)
    spec isa NamedTuple || (spec isa Tuple && !isempty(spec)) ||
        throw(InvalidConfiguration("expected one or more gas records"))
    return map(_dm_terms(spec)) do entry
        _gas_fields(entry, fields)
        NamedTuple{fields}(map(k -> _gas_quantity(entry[k], k), fields))
    end
end

# Divide the mean collision frequency by mean speed for each species.
# The relative speed adds the two Maxwellian velocity variances. For a
# single species this reduces to sqrt(2) * π * n * d².
function _inverse_path(i, components, number_density)
    rate = 0.0
    for j in components
        diameter = (i.collision_diameter_m + j.collision_diameter_m) / 2
        relative = sqrt(1 + i.molar_mass_kg_mol / j.molar_mass_kg_mol)
        rate += j.mole_fraction * π * diameter^2 * relative
    end
    return number_density * rate
end

function _gas_components(records, reynolds)
    fields = (:mole_fraction, :molar_mass_kg_mol, :collision_diameter_m)
    components = _gas_records(records,
        reynolds ? (fields..., :dynamic_viscosity_pa_s) : fields)
    abs(sum(c -> c.mole_fraction, components) - 1) <= 1e-8 ||
        throw(InvalidConfiguration("gas mole fractions must sum to one"))
    return components
end

"""
    gas_damping(gas, geometry; natural_frequency_hz)

Return the gas contribution to one resonance as `kinetic_kg_s`,
`squeeze_kg_s`, additive `damping_ratio` and `min_knudsen`. Use named
tuples with SI quantities. The model is linear, isothermal and assumes
diffuse accommodation. Pressure zero gives zero drag.

Specify `model=:kinetic` or `:squeeze_film`, `pressure_pa`, `temperature_k`
and `components` with `mole_fraction`, `molar_mass_kg_mol` and
`collision_diameter_m`. Use one record or a tuple of records.
Geometry requires `effective_mass_kg`, `normal_area_m2` (both faces)
and `characteristic_length_m`. Optional `tangential_area_m2` counts all
sliding surfaces. The squeeze model also requires `gaps` with `area_m2`,
`gap_m` and `escape_length_m` (mean thermal speed times escape time).

Choose `model=:reynolds` for ambient pressure at the edges or
`:reynolds_edge` for finite exit resistance with a paired channel viscosity
law, particularly in transitional flow. For either model add
`dynamic_viscosity_pa_s` at the specified temperature to each component.
Supply `effective_mass_kg`, `motion=:piston` or `:tilt`, and rectangular
`gaps` with `length_m`, `width_m`, `gap_m`. Tilt varies linearly along
the length. Both models return only the edge-vented squeeze contribution.

Throw `InvalidConfiguration` for incompatible inputs or regimes. Molecular
models require Kn > 10. Reynolds loading requires Kn ≤ 10 per gap and species
at positive pressure. See the API guide for frequency and geometry limits.
"""
function gas_damping(gas, geometry; natural_frequency_hz)
    _gas_fields(gas, (:model, :pressure_pa, :temperature_k, :components))
    reynolds = gas.model in (:reynolds, :reynolds_edge)
    reynolds || gas.model in (:kinetic, :squeeze_film) || throw(InvalidConfiguration(
        "expected :kinetic, :squeeze_film, :reynolds or :reynolds_edge gas model"))
    pressure = _gas_quantity(gas.pressure_pa, :pressure_pa; allow_zero=true)
    temperature = _gas_quantity(gas.temperature_k, :temperature_k)
    frequency = _gas_quantity(natural_frequency_hz, :natural_frequency_hz)
    components = _gas_components(gas.components, reynolds)
    if reynolds
        return _reynolds_damping(geometry, pressure, temperature, frequency, components,
            gas.model === :reynolds_edge)
    end

    _gas_fields(geometry, (:effective_mass_kg, :normal_area_m2, :characteristic_length_m),
        (:tangential_area_m2, :gaps))
    film = gas.model === :squeeze_film
    mass = _gas_quantity(geometry.effective_mass_kg, :effective_mass_kg)
    normal = _gas_quantity(geometry.normal_area_m2, :normal_area_m2)
    side = _gas_quantity(get(geometry, :tangential_area_m2, 0), :tangential_area_m2;
        allow_zero=true)
    length_scale = _gas_quantity(geometry.characteristic_length_m, :characteristic_length_m)
    gaps = haskey(geometry, :gaps) ?
        _gas_records(geometry.gaps, (:area_m2, :gap_m, :escape_length_m)) : ()
    film && isempty(gaps) && throw(InvalidConfiguration("squeeze_film requires gaps"))
    area = 0.0
    for gap in gaps
        area += gap.area_m2
        length_scale = max(length_scale, gap.gap_m)
    end
    area <= normal * (1 + 1e-12) ||
        throw(InvalidConfiguration("gap surfaces exceed the total normal area"))

    kinetic = squeeze = 0.0
    kn = Inf
    if pressure > 0
        density = pressure / (1.380649e-23 * temperature)
        for c in components
            inverse_kn = length_scale * _inverse_path(c, components, density)
            0 < inverse_kn < 0.1 || throw(InvalidConfiguration(
                "molecular damping requires Kn > 10 for every gas component"))
            kn = min(kn, inv(inverse_kn))
            speed = sqrt(8 * 8.31446261815324 * temperature / (π * c.molar_mass_kg_mol))
            partial = pressure * c.mole_fraction
            # Areas here count both faces, unlike the one-sided areas in Eq. 4.
            kinetic += 4 * partial / (π * speed) * ((1 + π / 4) * normal + side / 2)
            film || continue
            for gap in gaps
                tau = gap.escape_length_m / speed
                # The omitted factor 1/(1 + (ωτ)²) changes the viscous
                # coefficient by at most 1% at the specified resonance.
                2π * frequency * tau <= 0.1 || throw(InvalidConfiguration(
                    "squeeze-film relaxation requires 2πfτ ≤ 0.1"))
                squeeze += partial * gap.area_m2 * tau / gap.gap_m
            end
        end
    end
    damping = (kinetic + squeeze) / (4π * frequency * mass)
    isfinite(damping) && (iszero(pressure) || (damping > 0 && kinetic > 0 &&
        (!film || squeeze > 0))) || throw(InvalidConfiguration(
        "gas damping exceeds Float64 range"))
    return (; kinetic_kg_s=kinetic, squeeze_kg_s=squeeze, damping_ratio=damping,
        min_knudsen=kn)
end

function _loaded_damping(frequency, damping, gas, geometry)
    isnothing(gas) && isnothing(geometry) && return damping
    !isnothing(gas) && !isnothing(geometry) ||
        throw(InvalidConfiguration("supply gas and geometry together for each resonance"))
    baseline = _gas_quantity(damping, :damping_ratio)
    return baseline + gas_damping(gas, geometry; natural_frequency_hz=frequency).damping_ratio
end
