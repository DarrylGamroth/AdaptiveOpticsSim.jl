const DRIFT_WIDTHS = (1, 2, 4)
const STATIC_WIDTHS = (1, 2, 4, 8, 10)
const TARGET_NM = 0.005

# Fit four unknown DC terms or eight unknown quadratures. The target
# functional evaluates one coefficient at the end of the last exposure.
function functional(branch, kind, time_s)
    if kind == :fixed
        mode = branch == :low ? 1 : 3
        return 1:4, Float64.(1:4 .== mode)
    end
    mode = branch == :low ? 2 : 4
    θ = 2π * frequency_hz * time_s
    e = Float64.(1:4 .== mode)
    return 5:12, vcat(sin(θ) .* e, cos(θ) .* e)
end

function truth(branch, kind, time_s)
    low = branch == :low
    kind == :fixed && return low ? 0.10 : -0.10
    θ = 2π * frequency_hz * time_s
    return low ? -0.10sin(θ) : 0.10cos(θ)
end

function window_fit(blocks, branch, kind, time_s)
    cols, g = functional(branch, kind, time_s)
    R = reduce(vcat, [block.R[:, cols] for block in blocks])
    F = svd(R; full=false)
    κ = first(F.S) / last(F.S)
    κ < 1e5 || error("unresolved temporal fit")
    # g' pinv(R) is the row mapping all projected observations to the
    # requested instantaneous quantity. Cycles share no detector draws.
    h = F.U * ((F.Vt * g) ./ F.S)
    x = zeros(size(first(blocks).projected, 2))
    variance = 0.0
    for (i, block) in enumerate(blocks)
        rows = size(block.R, 1)
        b = view(h, (i-1)*rows+1:i*rows)
        x .+= block.projected' * b
        variance += dot(b, block[kind], b)
    end
    target = truth(branch, kind, time_s)
    j = kind == :fixed ? 1 : 2
    clean = x[j]
    noisy = x[2+(j-1)*TRIALS+1:2+j*TRIALS]
    null = x[3+2TRIALS:end]
    return (; target, clean, noisy, null, variance, condition=κ)
end

function window_scores(results)
    clean = sqrt(mean(r -> abs2(r.clean - r.target), results))
    noisy = sqrt(mean(r -> mean(abs2, r.noisy .- r.target), results))
    null = sqrt(mean(r -> mean(abs2, r.null), results))
    predicted = sqrt(mean(r -> r.variance, results))
    return (; clean, noisy, null, predicted)
end

function evaluate_windows(io, traces, ids, blocks, branch)
    seconds = SAMPLES * period_s
    for kind in (:fixed, :drift)
        widths = kind == :fixed ? STATIC_WIDTHS : DRIFT_WIDTHS
        for width in widths
            # Use common endpoints for drift so each width sees exactly
            # the same phase distribution. Static always starts at t=0.
            ends = kind == :fixed ? (width:width) : (maximum(DRIFT_WIDTHS):CYCLES)
            results = map(ends) do t
                window_fit(view(blocks, t-width+1:t), branch, kind, t * seconds)
            end
            metrics = window_scores(results)
            span_ms = round(Int, width * seconds * 1000)
            row = (ids..., kind, span_ms, length(ends), values(metrics)...,
                maximum(r -> r.condition, results), maximum(b -> b.err, blocks))
            println(io, join(row, ','))
            for (t, r) in zip(ends, results)
                row = (ids..., kind, span_ms, round(Int, t * seconds * 1000),
                    r.target, r.clean, mean(r.noisy), sqrt(r.variance))
                println(traces, join(row, ','))
            end
        end
    end
end

function evaluate_windows(label, scratch, folder)
    open(joinpath(folder, "scores-$label.csv"), "w") do io
        open(joinpath(folder, "estimates-$label.csv"), "w") do traces
            head = "seed,camera,peak_e,estimator,kind,width_ms"
            println(io, head, ",endpoints,clean_nm,noisy_nm,null_nm,predicted_nm,condition,arithmetic")
            println(traces, head, ",end_ms,truth_nm,clean_nm,mean_noisy_nm,noise_sd_nm")
            for seed in SEEDS, branch in (:low, :scc), peak in PEAKS
                data = [deserialize(joinpath(scratch, "$label-$seed-$i-$peak-$branch.bin"))
                    for i in 1:CYCLES]
                @assert iszero(sum(b -> b.clipped, data))
                for method in ESTIMATORS
                    ids = (seed, branch, peak, method)
                    evaluate_windows(io, traces, ids, [b[method] for b in data], branch)
                end
            end
        end
    end
end
