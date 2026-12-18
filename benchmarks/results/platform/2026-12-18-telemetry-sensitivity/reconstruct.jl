const METHODS = (:current, :flat, :paired, :telemetry)

function flat_design(D, seed, cycle, branch)
    start = phase_offset(seed) + (cycle - 1) * SAMPLES + 1
    arm(x, times, width) = design_block(reshape(x, :, 4, 1), times, width, 0)
    branch == :low && return arm(D.low, start:start+39, 4)
    return arm(D.f, start:start+19, 20) - arm(D.u, start+20:start+39, 20)
end

# Reuse the signal-side draws from observations via the same counter keys.
# There is no second detector read when subtracting a simulated reference.
function single_read(data, branch, model, stream)
    difference(x) = paired_vector(branch, x, data.pred)
    y = hcat(difference(data.fixed), difference(data.drift))
    Y = Matrix{Float32}(undef, size(y, 1), 3 + 3TRIALS)
    Y[:, 1:2] = y
    for i in 1:TRIALS, (j, name) in enumerate((:fixed, :drift, :base))
        draw = detect(data[name], model, stream + 4i + j)
        Y[:, 2+(j-1)*TRIALS+i] = difference(draw.values)
    end
    Y[:, end] = difference(data.base)
    return Y
end

function project_reads(device, A, reference, Y, fixed, drift; compare=false)
    R, P = compress_design(A, reference, :weighted)
    p = Float64.(P)
    # The synthetic reference leaves a large common offset. Isolate
    # accumulation error by widening the SAME stored Float32 operands.
    projected, err = estimates(device, P, Y)
    covariance(v) = p' * (p .* v)
    narrow = (; R, projected, err, fixed=covariance(fixed), drift=covariance(drift))
    compare || return narrow
    wide, error64 = estimates(device, p, Float64.(Y))
    return (; telemetry=(; narrow..., projected=wide, err=error64), telemetry32=narrow)
end

function reconstruct(device, data, flat, branch, model, stream)
    paired, clipped = observations(data, branch, model, stream)
    @assert iszero(clipped)
    variance(a, b) = pixel_variance(data[a], data[b], branch, model)
    weights = variance(:base, :base)
    fixed = variance(:base, :fixed)
    drift = variance(:base, :drift)
    # Hold the observations and weights constant to isolate sensitivity error.
    apply(A) = project_reads(device, A, weights, paired, fixed, drift)
    current = apply(data.A)
    nominal = apply(flat)
    estimated = apply(data.estimated)

    # For a synthetic reference, divide the two-identical-reads variance
    # by two. Only validation of noise propagation uses the injected flux.
    single = single_read(data, branch, model, stream)
    synthetic = variance(:pred, :pred) ./ 2
    comparison = project_reads(device, data.estimated, synthetic, single,
        variance(:fixed, :fixed) ./ 2, variance(:drift, :drift) ./ 2; compare=true)
    return (; current, flat=nominal, paired=estimated, comparison...)
end

function compare_response(io, seed, cycle, branch, data, flat, nominal)
    ref = branch == :low ? fill(nominal.low, length(data.base)) : [nominal.f, nominal.u]
    signal = norm(paired_vector(branch, data.fixed, data.base))
    for (name, A, images) in ((:flat, flat, ref), (:telemetry, data.estimated, data.pred))
        ratio = norm(paired_vector(branch, images, data.base)) / signal
        row = (seed, cycle, branch, name, relative(A, data.A),
            relative(A[:, 1:4], data.A[:, 1:4]), ratio)
        println(io, join(row, ','))
    end
end

function project_tracks(device, label, caldir, scratch, folder)
    models = cameras((; low=read_image(joinpath(caldir, "low-flat.fits"))); peak=1000)
    D = deserialize(joinpath(scratch, "flat.bin"))
    nominal = deserialize(joinpath(scratch, "nominal.bin"))
    io = label == "cpu" ? open(joinpath(folder, "response.csv"), "w") : devnull
    try
        println(io, "seed,cycle,camera,model,relative,relative_dc,reference_over_static")
        for seed in TEST, cycle in 1:BLOCKS
            path = joinpath(scratch, "cycle-$seed-$cycle.bin")
            timedwait(() -> isfile(path), 1800; pollint=2) == :ok || error("missing $path")
            data = deserialize(path)
            for branch in (:low, :scc)
                flat = flat_design(D, seed, cycle, branch)
                label == "cpu" && compare_response(io, seed, cycle, branch,
                    data[branch], flat, nominal)
                stream = 100_000seed + 1000cycle + (branch == :low ? 0 : 500)
                result = reconstruct(device, data[branch], flat, branch, models[branch], stream)
                publish(joinpath(scratch, "projection-$label-$seed-$cycle-$branch.bin"), result)
                GC.gc()
            end
            println("projected ", label, " ", seed, " ", cycle)
            flush(stdout)
        end
    finally
        label == "cpu" && close(io)
    end
end
