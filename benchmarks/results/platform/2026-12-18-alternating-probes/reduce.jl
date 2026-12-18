const ORDERS = (:forward, :reverse, :simultaneous)
const FIT_CASES = (:fixed, :drift, :base)

# The same mirror displacement multiplies different sine and cosine
# amplitudes at each GPI2 sample within a detector exposure.
function design_terms(J, times)
    phase = (2π * frequency_hz * period_s) .* (times .- 0.5)
    return hcat(J, mean(sin, phase) .* J, mean(cos, phase) .* J)
end

function probe_stream(seed, branch, t, sign, j, trial)
    return 10^7 * seed + (branch == :low ? 0 : 10^6) + 1000t +
        (sign == 1 ? 100 : 200) + 10j + trial
end

# For one probe direction estimate D = (I₊ - I₋)/(2p). SCC uses F-U
# for each sign, with independent exposures. Linearize D about the flat
# using the signed Jacobians at ±p, never the held-out atmosphere.
function demodulate(reads, calibration, model, seed, branch, start, order)
    width = branch == :low ? 4 : 20
    @assert length(reads) * width == 2sign_samples(branch)
    n = length(first(reads).plus.base)
    A = zeros(n, 12)
    Y = zeros(n, 4 + 3TRIALS)
    reference = zeros(n)
    weights = zeros(n)
    fixed = zeros(n)
    drift = zeros(n)
    for (i, exposure) in enumerate(reads)
        t = start + (i - 1) * width
        (; mode, sign, arm) = schedule(branch, t)
        sign *= order
        side = sign == 1 ? :plus : :minus
        k = (arm == :u ? -sign : sign) / (2PROBE_NM)
        flat = calibration[arm][mode][side]
        measured = exposure[side]
        A .+= k .* design_terms(flat.J, t:t+width-1)
        ref = pixels(Float64.(flat.image))
        reference .+= k .* ref
        weights .+= k^2 .* pixels(variance(flat.image, model))
        fixed .+= k^2 .* pixels(variance(measured.fixed, model))
        drift .+= k^2 .* pixels(variance(measured.drift, model))
        for (j, name) in enumerate(FIT_CASES)
            image = measured[name]
            col = j == 3 ? size(Y, 2) - 1 : j
            Y[:, col] .+= k .* (pixels(image) .- ref)
            for trial in 1:TRIALS
                stream = probe_stream(seed, branch, t, sign, j, trial)
                draw, clipped = readout(image, model, stream, 1)
                iszero(clipped) || error("saturated probe")
                Y[:, 2+(j-1)*TRIALS+trial] .+= k .* (pixels(draw) .- ref)
            end
        end
        Y[:, end] .+= k .* (pixels(flat.fixed) .- ref)
    end
    return (; A, Y, reference, weights, fixed, drift)
end

function simultaneous(a, b)
    # Each time now has both signs, at twice the photon budget.
    return (; A=(a.A + b.A) / 2, Y=(a.Y + b.Y) / 2, reference=a.reference,
        weights=(a.weights + b.weights) / 4, fixed=(a.fixed + b.fixed) / 4,
        drift=(a.drift + b.drift) / 4)
end

function project_probes(device, data)
    R, P = compress_design(data.A, data.weights, :weighted)
    p = Float64.(P)
    projected, err = estimates(device, p, data.Y)
    covariance(v) = p' * (p .* v)
    return (; R, projected, err, fixed=covariance(data.fixed), drift=covariance(data.drift))
end

function reduce_pairs(io, device, images, calibration, model, seed, branch, block)
    count = branch == :low ? 2 : 4
    return map(enumerate(Iterators.partition(images, count))) do (i, reads)
        start = (block - 1) * STEPS + (i - 1) * 2sign_samples(branch) + 1
        measure(order) = demodulate(reads, calibration, model, seed, branch, start, order)
        f, r = measure(1), measure(-1)
        both = simultaneous(f, r)
        derivative(x) = x.reference + x.Y[:, end-1]
        target = derivative(both)
        row = (seed, branch, start, probe_ids[schedule(branch, start).mode],
            relative(derivative(f), target), relative(derivative(r), target),
            relative(f.reference, target))
        println(io, join(row, ','))
        map(x -> project_probes(device, x), (; forward=f, reverse=r, simultaneous=both))
    end
end
