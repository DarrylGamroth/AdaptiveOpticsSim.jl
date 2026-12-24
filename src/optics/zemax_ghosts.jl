"""
One glass interval in a resolved sequential branch. Surface numbers are the
prescription IDs. `thickness_m` is the signed, direction-corrected translation
on the front record. `coatings` retains the two COAT records, if present.
Only `:plate` denotes an isolated parallel plate in its local coordinates.
"""
struct GhostCandidate
    front::Int
    back::Union{Nothing,Int}
    glass::String
    thickness_m::Float64
    coatings::NTuple{2,String}
    status::Symbol
end

_ambient(glass) = glass in ("", "AIR", "VACUUM")
_coating(surface) = join(filter(r -> first(tokens(r)) == "COAT", surface["raw_records"]), "\n")

function _plate_status(front, back, previous, thickness, interrupted)
    front["glass_after"] == "___BLANK" && return :placeholder
    isnothing(back) && return :truncated
    interrupted && return :coordinate_break
    back["glass_after"] == "MIRROR" && return :mirror
    front["type"] == back["type"] == "STANDARD" || return :surface_type
    _ambient(previous) && _ambient(back["glass_after"]) || return :compound
    iszero(front["curvature_inv_m"]) && iszero(back["curvature_inv_m"]) || return :curved
    isfinite(thickness) && thickness > 0 || return :separation
    return :plate
end

"""
    ghost_candidates(branch; first_surface, last_surface, initial_direction=1)

Inventory glass intervals in a configuration from `inspect`. Both inclusive
bounds must be active. Set `initial_direction` to the axial sign just before
the first selected surface. A MIRROR reverses that sign. Virtual translations
remain signed. A coordinate break between two faces requires manual review.

This is a local geometry screen. No incidence, clipping, coatings, dispersion,
ray intercepts or detector visibility are inferred. Repeated passes retain
their original surface IDs. An absent coating record means unknown response.
"""
function ghost_candidates(branch; first_surface::Int, last_surface::Int,
        initial_direction::Int=1)
    initial_direction in (-1, 1) || throw(ArgumentError("expected axial sign ±1"))
    surfaces = branch["active_surfaces"]
    ids = [s["id"] for s in surfaces]
    issorted(ids) && allunique(ids) || throw(ArgumentError("expected ordered surface IDs"))
    lo = findfirst(==(first_surface), ids)
    hi = findfirst(==(last_surface), ids)
    !isnothing(lo) && !isnothing(hi) && lo <= hi ||
        throw(ArgumentError("expected ordered, active surface bounds"))
    result = GhostCandidate[]
    direction = initial_direction
    previous = ""
    for i in 1:hi
        front = surfaces[i]
        glass = front["glass_after"]
        if glass == "MIRROR"
            i >= lo && (direction = -direction)
            # Reflection leaves the ray in the incident medium.
            continue
        end
        front["type"] == "COORDBRK" && continue
        if i >= lo && !_ambient(glass)
            j = i + 1
            while j <= hi && surfaces[j]["type"] == "COORDBRK"
                j += 1
            end
            back = j <= hi ? surfaces[j] : nothing
            thickness = direction * front["thickness_m"]
            status = _plate_status(front, back, previous, thickness, j != i + 1)
            coatings = (_coating(front), isnothing(back) ? "" : _coating(back))
            push!(result, GhostCandidate(ids[i], isnothing(back) ? nothing : ids[j],
                glass, thickness, coatings, status))
        end
        previous = glass
    end
    return result
end
