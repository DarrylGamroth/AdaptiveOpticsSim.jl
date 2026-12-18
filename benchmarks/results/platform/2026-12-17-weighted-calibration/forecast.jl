# Conditional forecast, not extra optical measurements. An identical
# 200 ms design repeated N times with fresh noise has the same mean fit
# and 1/N of its variance. The clean optical bias is not averaged down.
function repeats_needed(bias, variance, target)
    margin = target^2 - bias^2
    return margin <= 0 ? missing : max(1, ceil(Int, variance / margin))
end

function static_forecast(label, scratch, folder)
    open(joinpath(folder, "forecast-$label.csv"), "w") do io
        println(io, "seed,camera,peak_e,estimator,bias_nm,noise_nm_200ms,seconds_for_5pct,rms_2s,rms_20s,rms_200s,rms_2000s")
        seconds = CYCLES * SAMPLES * period_s
        for seed in SEEDS, branch in (:low, :scc), peak in PEAKS, method in ESTIMATORS
            blocks = [deserialize(joinpath(scratch, "$label-$seed-$i-$peak-$branch.bin"))[method]
                for i in 1:CYCLES]
            r = window_fit(blocks, branch, :fixed, seconds)
            bias = r.clean - r.target
            repeats = repeats_needed(bias, r.variance, TARGET_NM)
            rms(t) = sqrt(bias^2 + r.variance * seconds / t)
            row = (seed, branch, peak, method, bias, sqrt(r.variance), seconds * repeats,
                rms.((2, 20, 200, 2000))...)
            println(io, join(row, ','))
        end
    end
end
