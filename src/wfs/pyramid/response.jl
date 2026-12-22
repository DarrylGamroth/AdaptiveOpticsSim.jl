# H is the centred one-axis convolution restricted to the two detector
# windows. The same axis applies to both dimensions of an aligned pyramid.
function _pyramid_axis_transfer(prepared, n, windows)
    front = prepared.front_end
    mask = front.phase_mask
    mask.psf_centering && iszero(mask.rotation_rad) && iszero(mask.rooftop) &&
        all(iszero, mask.pupil_shift_x_pixels) && all(iszero, mask.pupil_shift_y_pixels) ||
        throw(InvalidConfiguration("response requires a centred, aligned separable pyramid"))
    pad = size(prepared.workspace.pyramid_mask, 1)
    bin = pyramid_output_sampling_factor(front, n)
    a, b = windows
    0 < length(a) == length(b) && 1 <= first(a) <= last(a) < first(b) <= last(b) <= pad ÷ bin ||
        throw(InvalidConfiguration("expected two equal, ordered pyramid windows"))
    active = div(pad - n, 2) .+ (1:n)
    rows(w) = ((first(w) - 1) * bin + 1):(last(w) * bin)
    selected = vcat(rows(a), rows(b))
    # One complex phase common to all pixels cancels in conj(E) dE.
    column = Array(view(prepared.workspace.pyramid_mask, :, 1))
    impulse = AbstractFFTs.ifft(ComplexF64.(column))
    center = Array(prepared.workspace.phasor)
    h = [impulse[mod(i - j, pad) + 1] * center[j] for i in selected, j in active]
    return h, bin
end

function _axis_overlap(h, bin, amplitude, tilt, basis)
    pupil = amplitude .* tilt
    field = h * pupil
    response = h * (pupil .* basis)
    response .*= conj.(field)
    pixels = size(h, 1) ÷ (2bin)
    sums = sum(reshape(response, bin, pixels, 2, :); dims=1)
    a, b = sums[1, :, 1, :], sums[1, :, 2, :]
    return (; total=a + b, difference=a - b)
end

# Factor the rearranged response via its thin QR factors. The large
# (pixels × sites) by (pixels × sites) rearrangement is never constructed.
function _compress_response(left, right, rank)
    l = qr(reshape(left, :, size(left, 3)))
    r = qr(reshape(right, :, size(right, 3)))
    u, s, v = svd(l.R * transpose(r.R))
    k = min(rank, length(s))
    norm(s) > 0 || throw(InvalidConfiguration("zero pyramid sensitivity"))
    scales = transpose(sqrt.(s[1:k]))
    factors = map((l, r), (u, v), (left, right)) do decomposition, vectors, shape
        data = Matrix(decomposition.Q) * (vectors[:, 1:k] .* scales)
        reshape(data, size(shape, 1), size(shape, 2), k)
    end
    return (; factors, discarded=norm(s[(k + 1):end]) / norm(s))
end

"""
    pyramid_response_factors(prepared, basis, amplitude, windows; rank, command_unit_m)

Linearize signed Pyramid photon-rate differences about zero OPD on an
explicit separable reference pupil. Supply pairs of real host influence
matrices and amplitude vectors in Julia axis order. Command grid G adds
`command_unit_m * basis[1] * G * basis[2]ᵀ` metres of OPD. The reference
amplitude is the outer product of the supplied vectors, **not** inferred
from the plant. A nonseparable aperture therefore needs optical validation.

The two one-based detector ranges apply to both axes after binning. Each
channel subtracts the second window from the first along its axis, summing
both along the other. Subtract the measured flat separately. Return CPU
`channels` for [`prepare_grid_response`](@ref) and the relative Frobenius
norm discarded per channel before masking. Each modulation point contributes
two terms before rank truncation. Requires a centred, unrotated Pyramid
with a monochromatic point source and a pupil-function input.
"""
function pyramid_response_factors(prepared::PreparedPyramidOptics,
        basis::Tuple{AbstractMatrix,AbstractMatrix}, amplitude::Tuple{AbstractVector,AbstractVector},
        windows::Tuple{UnitRange{Int},UnitRange{Int}}; rank::Int, command_unit_m::Real)
    validate_wfs_optics_binding(prepared.output, prepared.input, prepared)
    prepared.input isa PupilFunction && prepared.plan.lgs_model isa NoPreparedFourPupilLGS ||
        throw(InvalidConfiguration("expected a point-source pupil-function model"))
    rank > 0 && isfinite(command_unit_m) && command_unit_m > 0 ||
        throw(InvalidConfiguration("expected a positive rank and command unit"))
    n = size(prepared.input.opd, 1)
    for (axis, pupil) in zip(basis, amplitude)
        eltype(axis) <: Real && eltype(pupil) <: Real && size(axis, 1) == length(pupil) == n &&
            size(axis, 2) > 0 && all(isfinite, axis) && all(x -> isfinite(x) && x >= 0, pupil) ||
            throw(InvalidConfiguration("invalid influence or reference pupil axis"))
    end
    h, bin = _pyramid_axis_transfer(prepared, n, windows)
    front = prepared.front_end
    modulation = front.modulation
    tilts = (Array(modulation.axis_1_factors), Array(modulation.axis_2_factors))
    weights = Array(modulation.amplitude_weights)
    scale, cycles = _pupil_scales(prepared.input, front.source, Float64)
    # d|E|² = -2 (2π/λ) Im(conj(E) H[OPD .* pupil]).
    gain = -2π * cycles * command_unit_m * scale^2
    factors = ntuple(2) do _
        map(axis -> zeros(length(first(windows)), size(axis, 2), 2 * length(weights)), basis)
    end
    for k in eachindex(weights)
        x, y = map(basis, amplitude, tilts) do axis, pupil, phase
            _axis_overlap(h, bin, pupil, phase[:, k], axis)
        end
        for ((left, right), (a, b)) in zip(factors,
                ((x.difference, y.total), (x.total, y.difference)))
            left[:, :, 2k - 1] .= gain .* weights[k]^2 .* imag.(a)
            right[:, :, 2k - 1] .= real.(b)
            left[:, :, 2k] .= gain .* weights[k]^2 .* real.(a)
            right[:, :, 2k] .= imag.(b)
        end
    end
    result = map(pair -> _compress_response(pair..., rank), factors)
    return (; channels=map(x -> x.factors, result), discarded=map(x -> x.discarded, result))
end
