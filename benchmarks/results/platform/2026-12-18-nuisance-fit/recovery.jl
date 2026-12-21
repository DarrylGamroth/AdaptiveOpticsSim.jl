# Use one column per case and sample. Subtract the common flat in
# Float64. The per-pixel read and shot variances add across SCC arms.
function camera_batch(flat, samples, b, model)
    f = camera_signal(flat, b)
    y = stack(pixels(camera_signal(x[c], b) - f) for c in CASES, x in samples)
    v = stack(pixel_noise(x[c], b, model) for c in CASES, x in samples)
    arms = b == :low ? (:low,) : (:f, :u)
    peak = maximum(maximum(x[c][a]) for a in arms, c in CASES, x in samples)
    charge = peak * model.scale + model.dark
    charge < model.well || error("expected saturated pixels")
    return (; y=reshape(y, length(f), :), v=reshape(v, length(f), :), charge)
end

function reconstruct(device, K, batch)
    x, err = estimates(device, K, batch.y)
    # Independent pixels give diag(K' diag(v) K) = (K .* K)' v.
    noise, variance_error = estimates(device, abs2.(K), batch.v)
    @assert err < 1e-9 && variance_error < 1e-9
    @assert all(>=(0), noise)
    by_case(z) = reshape(z, size(z, 1), length(CASES), :)
    return (; x=by_case(x), variance=by_case(noise), err, variance_error, batch.charge)
end

function project_cases(device, label, caldir, scratch)
    flat = wait_for(joinpath(scratch, "flat-amd.bin"))
    models = camera_models(caldir)
    fits = NamedTuple{BRANCHES}(map(b -> wait_for(joinpath(scratch, "fit-$b.bin")), BRANCHES))
    for seed in TEST_SKIES, r in 1:ROTATIONS
        data = [wait_for(shot_path(scratch, "amd", seed, r, k)) for k in 1:STRATA]
        for b in BRANCHES
            batch = camera_batch(flat, data, b, models[b])
            result = reconstruct(device, fits[b].K, batch)
            publish(joinpath(scratch, "result-$label-$b-$seed-$r.bin"), result)
        end
        println("projected ", seed, " ", r)
        flush(stdout)
        GC.gc()
    end
end

# Static signals are recovered from the window mean. Drift is scored
# at each sampled instant. In both cases use the same estimator for the
# zero-injection control. The paired subtraction needs an oracle replay.
function error_terms(null, measured, truth, variance, is_static)
    if is_static
        return error_terms([mean(null)], [mean(measured)], [mean(truth)],
            [sum(variance) / length(variance)^2], false)
    end
    residual = measured - truth
    mse(x) = mean(abs2, x)
    return (; zero=mse(null), absolute=mse(residual), paired=mse(residual - null),
        detector=mean(variance), expected=mse(residual) + mean(variance))
end

function score_branch(io, trace, b, scratch)
    fit = deserialize(joinpath(scratch, "fit-$b.bin"))
    for seed in TEST_SKIES, r in 1:ROTATIONS
        data = deserialize(joinpath(scratch, "result-cpu-$b-$seed-$r.bin"))
        for (i, group) in pairs(fit.groups), j in 1:2
            slot = owned(b)[j]
            case = CASES[j+1]
            truth = [injection(sample_step(r, k), case)[slot] for k in 1:STRATA]
            row = 2(i-1) + j
            null = data.x[row, 1, :]
            measured = data.x[row, j+1, :]
            variance = data.variance[row, j+1, :]
            fields = (seed, r, b, group.name, length(group.ids), case, probe_ids[slot])
            for k in 1:STRATA
                values_nm = (truth[k], null[k], measured[k], sqrt(variance[k]))
                println(trace, join((fields..., k, values_nm...), ','))
            end
            scores = error_terms(null, measured, truth, variance, case == :fixed)
            println(io, join((fields..., sqrt.(values(scores))...), ','))
        end
    end
end

function recovery_scores(folder, scratch)
    keys = "seed,rotation,branch,selection,nuisance,case,mode"
    open(joinpath(folder, "windows.csv"), "w") do io
        println(io, keys, ",zero_nm,absolute_nm,paired_nm,detector_nm,expected_nm")
        open(joinpath(folder, "trace.csv"), "w") do trace
            println(trace, keys, ",stratum,truth_nm,zero_nm,measured_nm,detector_nm")
            for b in BRANCHES
                score_branch(io, trace, b, scratch)
            end
        end
    end
end

read_rows(path) = split.(readlines(path)[2:end], ',')

function summarize_scores(folder)
    windows = read_rows(joinpath(folder, "windows.csv"))
    open(joinpath(folder, "recovery.csv"), "w") do io
        println(io, "branch,selection,nuisance,case,mode,zero_nm,absolute_nm,paired_nm,detector_nm,expected_nm,worst_sky_nm")
        for key in unique(row[3:7] for row in windows)
            rows = [row for row in windows if row[3:7] == key]
            @assert length(rows) == length(TEST_SKIES) * ROTATIONS
            rms(col, data) = sqrt(mean(row -> abs2(parse(Float64, row[col])), data))
            scores = [rms(i, rows) for i in 8:12]
            worst = maximum(rms(9, filter(row -> row[1] == string(s), rows)) for s in TEST_SKIES)
            println(io, join((key..., scores..., worst), ','))
        end
    end
end
