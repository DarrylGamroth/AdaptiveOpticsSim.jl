const LEVELS = (0.1, 1.0, 3.0, 10.0)
const BANDS = (2:3, 4:5, 6:9, 2:9)
const STATES = (0, 109, 110)

function annuli(n, scale)
    axis = ((1:n) .- (n ÷ 2 + 1)) ./ abs(scale)
    radius = hypot.(axis, axis')
    return map(BANDS) do band
        indices = findall(x -> first(band) <= x < last(band) + 1, radius)
        isempty(indices) && error("empty annulus")
        indices
    end
end

function photometry(cams, flat)
    reference = image_at(cams.clear, flat)
    n = size(reference, 1)
    p = size(flat, 1)
    axes = ((1:p) .- (p ÷ 2 + 1)) ./ p
    ramp = 1.55e-6 .* (5 .* axes .- 2 .* axes')
    scale = cams.clear.scale
    @assert scale == cams.science.scale
    peak = Tuple(argmax(image_at(cams.clear, flat + ramp)))
    expected = (n ÷ 2 + 1) .+ scale .* [-2, 5]
    @assert maximum(abs, collect(peak) - expected) <= 0.5
    @assert argmax(reference) == CartesianIndex(n ÷ 2 + 1, n ÷ 2 + 1)
    axis = (1:n) .- (n ÷ 2 + 1)
    core = sum(reference[hypot.(axis, axis') .<= abs(scale)]) / sum(reference)
    @assert core > 0.25
    return (; peak=maximum(reference), scale, core, bins=annuli(n, scale))
end

function contrast(cams, phot, pupil)
    image = image_at(cams.science, pupil)
    return map(ids -> mean(view(image, ids)) / phot.peak, phot.bins)
end

function sense(cams, pupil)
    low = image_at(cams.low, pupil)
    high = image_at(cams.f, pupil) - image_at(cams.u, pupil)
    return (; low=vec(low), high=vec(high))
end

function calibrate(cams, flat, fields)
    derivatives = map(eachcol(fields)) do field
        d = reshape(field, size(flat))
        plus = sense(cams, flat + 0.5d)
        minus = sense(cams, flat - 0.5d)
        (; low=plus.low - minus.low, high=plus.high - minus.high)
    end
    function rows(key, slots)
        A = stack(x -> x[key], derivatives)
        fit = weighted_rows(A, ones(size(A, 1)), slots)
        return (; fit.K, fit.κ)
    end
    return (; low=rows(:low, (1, 2)), high=rows(:high, (3, 4)))
end

function recover(fit, images, ref)
    return vcat(fit.low.K' * (images.low - ref.low),
        fit.high.K' * (images.high - ref.high))
end

function sweep!(io, cams, phot, fit, ref, fields, pupil, seed)
    null = iszero(seed) ? ref : sense(cams, pupil)
    zero_estimate = recover(fit, null, ref)
    oracle = contrast(cams, phot, pupil)
    for j in eachindex(probe_ids), a in LEVELS, h in (-a, a)
        injected = pupil + reshape(h .* fields[:, j], size(pupil))
        images = sense(cams, injected)
        absolute = recover(fit, images, ref)
        paired = recover(fit, images, null)
        @assert isapprox(absolute - zero_estimate, paired; atol=1e-9)
        before = contrast(cams, phot, injected)
        correct(x) = injected - reshape(fields * x, size(pupil))
        after = contrast(cams, phot, correct(absolute))
        matched = iszero(seed) ? after : contrast(cams, phot, correct(paired))
        truth = zeros(4)
        truth[j] = h
        for (i, band) in pairs(BANDS)
            row = (seed, probe_ids[j], h, first(band), last(band)+1,
                zero_estimate[j], absolute[j], paired[j], norm(absolute - truth),
                norm(paired - truth), norm(paired[setdiff(1:4, (j,))]),
                before[i], after[i], matched[i], oracle[i])
            println(io, join(row, ','))
        end
        flush(io)
        println("measured ", seed, " ", probe_ids[j], " ", h)
        flush(stdout)
    end
end
