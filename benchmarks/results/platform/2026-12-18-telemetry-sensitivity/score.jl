const PREFIXES = (1, 2, 4, 5)

function score_windows(io, traces, seed, branch, method, blocks, kind)
    widths = kind == :fixed ? PREFIXES : DRIFT_WIDTHS
    for width in widths
        # Report every available endpoint. No fit crosses the seed boundary.
        ends = kind == :fixed ? (width:width) : (width:BLOCKS)
        results = map(ends) do t
            time_s = (phase_offset(seed) + t * SAMPLES) * period_s
            fit = window_fit(view(blocks, t-width+1:t), branch, kind, time_s)
            # Only the synthetic reference has a nonzero noiseless null.
            bias = length(fit.null) == TRIALS + 1 ? last(fit.null) : 0.0
            return (; fit..., null=fit.null[1:TRIALS], bias)
        end
        metrics = window_scores(results)
        span_ms = round(Int, width * SAMPLES * period_s * 1000)
        ids = (seed, branch, method, kind, span_ms)
        row = (ids..., length(ends), values(metrics)..., sqrt(mean(r -> r.bias^2, results)),
            maximum(r -> r.condition, results), maximum(b -> b.err, blocks))
        println(io, join(row, ','))
        for (t, r) in zip(ends, results)
            end_ms = round(Int, (phase_offset(seed) + t * SAMPLES) * period_s * 1000)
            row = (ids..., end_ms, r.target, r.clean, r.bias, mean(r.noisy), sqrt(r.variance))
            println(traces, join(row, ','))
        end
    end
end

function score_tracks(label, scratch, folder; methods=METHODS)
    open(joinpath(folder, "scores-$label.csv"), "w") do io
        open(joinpath(folder, "estimates-$label.csv"), "w") do traces
            head = "seed,camera,method,kind,width_ms"
            println(io, head, ",count,clean_nm,noisy_nm,null_nm,noise_sd_nm,clean_null_nm,condition,arithmetic")
            println(traces, head, ",end_ms,truth_nm,clean_nm,clean_null_nm,mean_noisy_nm,noise_sd_nm")
            for seed in TEST, branch in (:low, :scc)
                data = [deserialize(joinpath(scratch, "projection-$label-$seed-$i-$branch.bin"))
                    for i in 1:BLOCKS]
                for method in methods, kind in (:fixed, :drift)
                    blocks = [b[method] for b in data]
                    score_windows(io, traces, seed, branch, method, blocks, kind)
                end
            end
        end
    end
end
