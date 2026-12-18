const PEAKS = (1000, 4000)
const ESTIMATORS = (:equal, :weighted)

# Both arms contribute shot and electronics noise. For a chop this adds
# all four independent reads. The inverse uses the predicted unperturbed
# intensity twice. Only the error calculation uses actual injected power.
function pixel_variance(base, signal, branch, model)
    v = variance_terms((; base, signal), branch, model)
    return v.shot .+ v.constant
end

function observations(data, branch, model, stream)
    difference(x) = paired_vector(branch, x, data.base)
    y = hcat(difference(data.fixed), difference(data.drift))
    Y = Matrix{Float32}(undef, size(y, 1), 2 + 3TRIALS)
    Y[:, 1:2] = y
    clipped = 0
    for i in 1:TRIALS
        ref = detect(data.base, model, stream + 4i)
        clipped += ref.saturated
        for (j, name) in enumerate((:fixed, :drift, :base))
            draw = detect(data[name], model, stream + 4i + j)
            clipped += draw.saturated
            Y[:, 2+(j-1)*TRIALS+i] = paired_vector(branch, draw.values, ref.values)
        end
    end
    return Y, clipped
end

# Thin QR keeps only the response subspace. If W is the diagonal
# inverse standard deviation, WA = QR. The data enter as Q'WY.
# Restricting R to DC or harmonics later gives the same least-squares
# solution as fitting those columns directly in pixel space.
function compress_design(A, variance, method)
    method in ESTIMATORS || throw(ArgumentError("unknown estimator"))
    all(x -> isfinite(x) && x > 0, variance) || throw(ArgumentError("invalid variance"))
    scale = method == :weighted ? inv.(sqrt.(variance)) : ones(size(A, 1))
    factor = qr(A .* scale)
    R = factor.R
    P = Matrix(factor.Q)
    P .*= scale
    return (; R, P=Float32.(P))
end

function reduce_cycle(device, data, branch, model, stream)
    Y, clipped = observations(data, branch, model, stream)
    variance(name) = pixel_variance(data.base, data[name], branch, model)
    reference = variance(:base)
    fixed = variance(:fixed)
    drift = variance(:drift)
    function apply(method)
        R, P = compress_design(data.A, reference, method)
        projected, err = estimates(device, P, Y)
        # Propagate actual independent detector variances through the
        # stored Float32 projection, including a finite-noise reference.
        p = Float64.(P)
        covariance(v) = p' * (p .* v)
        return (; R, projected, err, fixed=covariance(fixed), drift=covariance(drift))
    end
    return (; equal=apply(:equal), weighted=apply(:weighted), clipped)
end

function process_seed(device, label, seed, caldir, scratch)
    flat = (; low=read_image(joinpath(caldir, "low-flat.fits")))
    for cycle in 1:CYCLES
        path = joinpath(scratch, "cycle-$seed-$cycle.bin")
        timedwait(() -> isfile(path), 1800; pollint=2) == :ok || error("missing $path")
        data = deserialize(path)
        for peak in PEAKS, branch in (:low, :scc)
            stream = 100_000seed + 1000cycle + (branch == :low ? 0 : 500)
            result = reduce_cycle(device, data[branch], branch, cameras(flat; peak)[branch], stream)
            serialize(joinpath(scratch, "$label-$seed-$cycle-$peak-$branch.bin"), result)
            GC.gc()
        end
        println("projected ", label, " ", seed, " ", cycle)
        flush(stdout)
    end
end
