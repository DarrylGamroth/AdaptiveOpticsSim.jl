const REFERENCES = (:matched, PREDICTORS...)

function exposure_predictions(images, seed, cycle, branch)
    i = (findfirst(==(seed), TEST) - 1) * BLOCKS + cycle
    if branch == :low
        return map(sequence -> sequence[10i-9:10i], images.low)
    end
    return map((f, u) -> [f[i], u[i]], images.f, images.u)
end

function science_reads(data, branch, model, stream)
    # Subtract the same baseline from all reads, then apply each reference
    # error separately by linearity. Include the zero-injection clean null.
    baseline = map(x -> Float64.(x), data.base)
    difference(x) = paired_vector(branch, x, baseline)
    Y = zeros(length(difference(data.base)), 3 + 3TRIALS)
    Y[:, 1] = difference(data.fixed)
    Y[:, 2] = difference(data.drift)
    for i in 1:TRIALS, (j, name) in enumerate((:fixed, :drift, :base))
        draw = detect(data[name], model, stream + 4i + j)
        @assert iszero(draw.saturated)
        Y[:, 2+(j-1)*TRIALS+i] = difference(draw.values)
    end
    return Y
end

function replay(device, data, predictions, branch, model, stream, io, ids)
    # All references use the same derivative and detector weights. Only
    # the optimistic matched control can subtract the exact baseline.
    background = predictions.mean
    variance(x) = pixel_variance(x, x, branch, model) ./ 2
    R, P = compress_design(data.A, variance(background), :weighted)
    p = Float64.(P)
    covariance(x) = p' * (p .* variance(x))
    fixed, drift = covariance(data.fixed), covariance(data.drift)
    science = science_reads(data, branch, model, stream)
    residuals = map(pred -> paired_vector(branch, data.base, pred), predictions)
    errors = reduce(hcat, values(residuals))
    X, err = estimates(device, p, hcat(science, errors))
    @assert err < 1e-9
    n = size(science, 2)
    matched = X[:, 1:n]
    signal = norm(view(science, :, 1))
    for (name, residual) in pairs(residuals)
        println(io, join((ids..., name, norm(residual) / signal,
            norm(residual) / norm(residuals.mean)), ','))
    end
    results = ntuple(length(REFERENCES)) do i
        projected = i == 1 ? matched : matched .+ view(X, :, n+i-1)
        (; R, projected, fixed, drift, err)
    end
    return NamedTuple{REFERENCES}(results)
end

function reconstruct_images(device, label, caldir, scratch, folder)
    predictions = predict_images(device, label, scratch, folder)
    models = cameras((; low=read_image(joinpath(caldir, "low-flat.fits"))); peak=1000)
    open(joinpath(folder, "images-$label.csv"), "w") do io
        println(io, "seed,cycle,camera,model,error_over_static,error_over_mean")
        for seed in TEST, cycle in 1:BLOCKS
            path = joinpath(scratch, "cycle-$seed-$cycle.bin")
            timedwait(() -> isfile(path), 3600; pollint=2) == :ok || error("missing $path")
            data = deserialize(path)
            for branch in (:low, :scc)
                estimated = exposure_predictions(predictions, seed, cycle, branch)
                stream = 100_000seed + 1000cycle + (branch == :low ? 0 : 500)
                result = replay(device, data[branch], estimated, branch, models[branch],
                    stream, io, (seed, cycle, branch))
                publish(joinpath(scratch, "projection-$label-$seed-$cycle-$branch.bin"), result)
                GC.gc()
            end
            println("projected ", label, " ", seed, " ", cycle)
            flush(stdout)
        end
    end
    score_tracks(label, scratch, folder; methods=REFERENCES)
end
