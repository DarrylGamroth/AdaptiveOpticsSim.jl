"""
    SellmeierGlass(record; temperature_c=nothing)

Freeze an AGF formula 2 record using the same interleaved `CD` coefficients,
optional `LD` limits (µm) and `TD` correction as `Zemax.refractive_index`.
Omitting temperature uses the catalog reference index. An explicit temperature
requires thermal coefficients. Supply media with a common index convention.
"""
struct SellmeierGlass
    coefficients::NTuple{6,Float64}
    range_um::NTuple{2,Float64}
    thermal::NTuple{3,Float64}

    function SellmeierGlass(record; temperature_c=nothing)
        record["formula"] == 2 || throw(ArgumentError("expected AGF formula 2"))
        cd = record["CD"]
        length(cd) >= 6 || throw(ArgumentError("expected three Sellmeier pairs"))
        coefficients = ntuple(i -> Float64(cd[i]), 6)
        all(isfinite, coefficients) || throw(ArgumentError("invalid Sellmeier coefficients"))
        low, high = get(record, "LD", (0.0, Inf))
        0 <= low < high || throw(ArgumentError("invalid wavelength range"))
        thermal = if isnothing(temperature_c)
            (0.0, 0.0, 0.0)
        else
            haskey(record, "TD") && length(record["TD"]) >= 7 ||
                throw(ArgumentError("temperature requires seven TD coefficients"))
            d0, d1, d2, e0, e1, ltk, tref = Float64.(record["TD"])
            dt = Float64(temperature_c) - tref
            (dt * (d0 + dt * (d1 + dt * d2)), dt * (e0 + dt * e1), ltk^2)
        end
        all(isfinite, thermal) || throw(ArgumentError("invalid thermal correction"))
        return new(coefficients, (low, high), thermal)
    end
end

function _optical_positive(x)
    y = Float64(x)
    isfinite(y) && y > 0 || throw(ArgumentError("expected a finite positive optical value"))
    return y
end

_optical_medium(glass::SellmeierGlass) = glass
_optical_medium(index::Real) = _optical_positive(index)

"""
    OpticalLayer(medium, thickness_m)

A uniform bulk gap or coating film of nonnegative physical thickness in metres.
`medium` is a positive constant index (1 for vacuum) or a `SellmeierGlass`.
"""
struct OpticalLayer
    medium::Union{Float64,SellmeierGlass}
    thickness_m::Float64

    function OpticalLayer(medium, thickness_m::Real)
        length_m = Float64(thickness_m)
        isfinite(length_m) && length_m >= 0 || throw(ArgumentError("invalid layer thickness"))
        return new(_optical_medium(medium), length_m)
    end
end

"""
    material_indices(medium, wavelength_m)

Return phase and group indices as `(phase, group)`. Differentiate the dispersion
and thermal correction analytically at the supplied vacuum wavelength in metres.
"""
function material_indices(index::Real, wavelength_m::Real)
    _optical_positive(wavelength_m)
    n = _optical_positive(index)
    return (phase=n, group=n)
end

function material_indices(glass::SellmeierGlass, wavelength_m::Real)
    wavelength_um = _optical_positive(wavelength_m) * 1e6
    low, high = glass.range_um
    low <= wavelength_um <= high || throw(ArgumentError("outside catalog wavelength range"))
    s = wavelength_um^2
    n_squared = 1.0
    slope = 0.0
    for i in 1:2:5
        b, c = glass.coefficients[i], glass.coefficients[i + 1]
        u = b * s / (s - c)
        n_squared += u
        slope += u * c / (s - c)
    end
    n = sqrt(_optical_positive(n_squared))
    # slope/n = -λ dn/dλ before the thermal correction F(n) * T(λ).
    offset, strength, pole = glass.thermal
    f = (n - inv(n)) / 2
    thermal = offset + strength / (s - pole)
    phase = _optical_positive(n + f * thermal)
    correction = (1 + inv(n)^2) * thermal / 2
    group = phase + slope / n * (1 + correction) + f * 2s * strength / (s - pole)^2
    isfinite(group) || throw(ArgumentError("invalid group index"))
    return (; phase, group)
end

"""
    optical_path_delays(layers, wavelength_m; passes=nothing, reference_passes=nothing)

Return `phase_m`, `group_m` and `reduced_m` in metres. Count each traversal in
either direction positively. The default path crosses every layer once and
the reference crosses none. Subtract counts before accumulating optical length.
Film phases belong to the complex interface coefficients, outside these sums.
"""
function optical_path_delays(layers, wavelength_m::Real; passes=nothing, reference_passes=nothing)
    λ = _optical_positive(wavelength_m)
    for counts in (passes, reference_passes)
        isnothing(counts) && continue
        length(counts) == length(layers) || throw(DimensionMismatch("one count per layer"))
        all(_valid_traversal_count, counts) || throw(ArgumentError("invalid traversal count"))
    end
    phase_m = group_m = reduced_m = 0.0
    for (i, layer) in enumerate(layers)
        count = isnothing(passes) ? 1 : Int(passes[i])
        reference = isnothing(reference_passes) ? 0 : Int(reference_passes[i])
        count == reference && continue
        n = material_indices(layer.medium, λ)
        distance = (count - reference) * layer.thickness_m
        phase_m += distance * n.phase
        group_m += distance * n.group
        reduced_m += distance / n.phase
    end
    all(isfinite, (phase_m, group_m, reduced_m)) || throw(ArgumentError("path length overflow"))
    return (; phase_m, group_m, reduced_m)
end

_valid_traversal_count(n) = false
_valid_traversal_count(n::Integer) = 0 <= n <= typemax(Int)

function _fresnel_face(left, right)
    return (r=(left - right) / (left + right), t=2sqrt(left * right) / (left + right))
end

"""
    coating_coefficients(left, right, films, wavelength_m; reverse=false)

Complex reflection `r` and power-normalized transmission `t` at normal incidence
for transparent isotropic media. Supply `OpticalLayer` films from left to right.
`reverse=true` swaps ports and reverses the stack. Positive phase advances
with optical length. The two reference planes are the outer film boundaries.
"""
function coating_coefficients(left, right, films, wavelength_m::Real; reverse::Bool=false)
    incident = material_indices(reverse ? right : left, wavelength_m).phase
    exit = material_indices(reverse ? left : right, wavelength_m).phase
    # Build the scattering response from the exit port back to the incident port.
    r, t = 0.0im, 1.0 + 0.0im
    for film in (reverse ? films : Iterators.reverse(films))
        n = material_indices(film.medium, wavelength_m).phase
        face = _fresnel_face(n, exit)
        denom = 1 + face.r * r
        p = cispi(2 * n * film.thickness_m / wavelength_m)
        r, t = p^2 * (face.r + r) / denom, p * face.t * t / denom
        exit = n
    end
    face = _fresnel_face(incident, exit)
    denom = 1 + face.r * r
    response = (r=(face.r + r) / denom, t=face.t * t / denom)
    all(isfinite, response) || throw(ArgumentError("singular coating response"))
    return response
end
