# The mirror maps are in metres of OPD per nm RMS. Fit the same four
# coordinates on the illuminated pupil, ignoring the unobservable piston.
function modal_basis(fields, support)
    P = Float64.(fields[vec(support), :]) .* 1e9
    P .-= mean(P; dims=1)
    factor = qr(P)
    cond(factor.R) < 1e4 || error("dependent mirror directions")
    return (; fields, support, P, factor)
end

function pupil_nm(opd, support)
    y = Float64.(opd[support]) .* 1e9
    return y .- mean(y)
end

function split_pupil(basis, flat, pupil)
    (; fields, support, P, factor) = basis
    delta = Float64.(pupil) - flat
    y = pupil_nm(delta, support)
    coefficients = factor \ y
    surface = reshape(fields * coefficients, size(flat))
    residual = y - P * coefficients
    @assert norm(factor \ residual, Inf) < 1e-9
    # Preserve the raw input for the combined run. Put piston in the
    # remainder and retain the original grid outside the fitting support.
    T = eltype(flat)
    modal = T.(flat .+ surface)
    other = T.(Float64.(pupil) .- surface)
    full = T.(pupil)
    closure = maximum(abs, Float64.(modal) .+ other .- flat .- full) * 1e9
    leakage = norm(factor \ pupil_nm(Float64.(other) .- flat, support), Inf)
    @assert closure < 0.001 && leakage < 0.001
    rms(v) = sqrt(mean(abs2, v))
    metrics = (; closure, leakage, rms_modal=rms(P * coefficients),
        rms_other=rms(residual), rms_full=rms(y))
    return (; coefficients, metrics, inputs=(; modal, other, full))
end

# Subtract the flat once per replay. For a linear camera the mixed term
# vanishes. A quadratic camera contributes both cross products here.
function separate(flat, modal, other, full)
    a = Float64.(modal) - flat
    b = Float64.(other) - flat
    c = Float64.(full) - flat
    return (; modal=a, other=b, mixed=c - (a + b), full=c)
end

function camera_signal(images, branch)
    return branch == :low ? Float64.(images.low) : Float64.(images.f) - images.u
end

function image_terms(flat, shots, branch)
    signal(x) = camera_signal(x, branch)
    return separate(signal(flat), signal(shots.modal), signal(shots.other), signal(shots.full))
end

function sample_indices(n, count)
    n % (2count) == 0 || throw(ArgumentError("need even-width strata"))
    stride = n ÷ count
    return (stride ÷ 2):stride:n
end
