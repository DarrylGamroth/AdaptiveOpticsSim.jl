function score_probes(io, traces, pairs, seed, branch, order)
    blocks = [pair[order] for pair in pairs]
    per_block = STEPS ÷ (2sign_samples(branch))
    for kind in (:fixed, :drift)
        for width in (kind == :fixed ? (1, 2, 4, 5) : (2, 3, 4))
            ends = kind == :fixed ? (width:width) : (width:PAIRS)
            ids = (seed, branch, order, kind, 40width)
            results = map(ends) do t
                rows = (t-width)*per_block+1:t*per_block
                fit = window_fit(view(blocks, rows), branch, kind, t * STEPS * period_s)
                clean_null, flat = fit.null[end-1:end]
                trace = (ids..., 40t, fit.target, fit.clean, clean_null,
                    mean(fit.noisy), sqrt(fit.variance))
                println(traces, join(trace, ','))
                (; fit..., null=fit.null[1:TRIALS], clean_null, flat)
            end
            metrics = window_scores(results)
            zero_rms = sqrt(mean(r -> r.clean_null^2, results))
            paired = sqrt(mean(r -> (r.clean - r.clean_null - r.target)^2, results))
            flat_error = kind == :fixed ? abs(only(results).flat - only(results).target) : ""
            row = (ids..., length(ends), values(metrics)..., zero_rms, paired,
                maximum(r -> r.condition, results), maximum(b -> b.err, blocks), flat_error)
            println(io, join(row, ','))
        end
    end
end

function await_data(path)
    timedwait(() -> isfile(path), 2400; pollint=2) == :ok || error("missing $path")
    return deserialize(path)
end

function reconstruct_probes(device, label, caldir, scratch, folder)
    calibration = await_data(joinpath(scratch, "calibration.bin"))
    models = cameras((; low=read_image(joinpath(caldir, "low-flat.fits"))); peak=1000)
    scores = open(joinpath(folder, "scores-$label.csv"), "w")
    traces = open(joinpath(folder, "estimates-$label.csv"), "w")
    sensitivity = label == "cpu" ? open(joinpath(folder, "sensitivity.csv"), "w") : devnull
    try
        head = "seed,camera,order,kind,width_ms"
        println(scores, head, ",endpoints,clean_nm,noisy_nm,null_nm,predicted_nm,clean_null_nm,paired_nm,condition,arithmetic,flat_error_nm")
        println(traces, head, ",end_ms,truth_nm,clean_nm,clean_null_nm,mean_noisy_nm,noise_sd_nm")
        println(sensitivity, "seed,camera,start_sample,mode,forward_error,reverse_error,flat_error")
        for seed in SKIES
            cycles = map(1:PAIRS) do block
                cycle = await_data(joinpath(scratch, "cycle-$seed-$block.bin"))
                function reduce_arm(branch)
                    reduce_pairs(sensitivity, device, cycle[branch], calibration, models[branch],
                        seed, branch, block)
                end
                result = (; low=reduce_arm(:low), scc=reduce_arm(:scc))
                println("projected ", seed, " ", block)
                flush(stdout)
                GC.gc()
                result
            end
            for branch in (:low, :scc), order in ORDERS
                pairs = reduce(vcat, [cycle[branch] for cycle in cycles])
                score_probes(scores, traces, pairs, seed, branch, order)
            end
            flush(scores)
            flush(traces)
        end
    finally
        close(scores)
        close(traces)
        label == "cpu" && close(sensitivity)
    end
end
