# Replay proposed integrated offsets in shadow. A violation ends admission
# for that branch. Never clip a failed proposal into a passing result.
function command_check(prediction; gain=0.05, limit=0.2)
    proposal = -gain .* cumsum(Float64.(prediction); dims=2)
    peaks = vec(maximum(abs, proposal; dims=1))
    first_failure = something(findfirst(>(limit), peaks), 0)
    return (; first_failure, peak=maximum(peaks))
end

function anchors(scratch, folder, label, seeds)
    open(joinpath(folder, "optics-$label.csv"), "w") do io
        println(io, "seed,channel,image_error,flux_error")
        for seed in seeds
            load(b) = deserialize(joinpath(scratch, "anchor-$b-$seed.bin"))
            cpu, gpu = load("cpu"), load(label)
            for channel in keys(cpu)
                reference = Float64.(getproperty(cpu, channel))
                value = Float64.(getproperty(gpu, channel))
                e, f = relative(value, reference), relative(sum(value), sum(reference))
                println(io, join((seed, channel, e, f), ','))
                @assert max(e, f) < 1e-4
            end
        end
    end
end

function compare_exposures(folder, scratch, seeds)
    open(joinpath(folder, "exposures.csv"), "w") do io
        println(io, "seed,branch,exposure,image_error,flux_error")
        for seed in seeds
            load(b) = deserialize(joinpath(scratch, "images-$b-$seed.bin"))
            cu, amd = load("cu"), load("amd")
            for branch in keys(cu)
                refs, frames = getproperty(cu, branch), getproperty(amd, branch)
                @assert length(refs) == length(frames)
                for i in eachindex(refs)
                    ref, y = Float64.(refs[i]), Float64.(frames[i])
                    e, f = relative(y, ref), relative(sum(y), sum(ref))
                    println(io, join((seed, branch, i, e, f), ','))
                    @assert max(e, f) < 1e-4
                end
            end
        end
    end
end

function compare_fit(io, device, fit, sample, branch, name, measurements, P)
    y = predict(device, fit, measurements)
    ref = Float64.(fit.map)' * (Float64.(measurements) .- fit.center) .+ fit.bias
    err = relative(y, ref)
    @assert err < 1e-3
    result = command_check(y)
    # Difference between the reconstructed and target modal components.
    # Excludes the part of the actual atmosphere outside this branch.
    rms(x) = sqrt(mean(abs2, x))
    truth = sample.truth
    ideal = command_check(truth)
    residual = P * (y - truth)
    println(io, join((sample.seed, branch, name, size(y, 2), sample.saturated,
        relative(y, truth), rms(P * truth), rms(residual), err,
        result.first_failure, result.peak, maximum(abs, y),
        ideal.first_failure, ideal.peak), ','))
end

const score_header = "seed,branch,model,samples,saturated,modal_error,target_nm,residual_nm,arithmetic_error,first_violation,peak_integrated_nm,peak_estimate_nm,truth_first_violation,truth_peak_integrated_nm"

function evaluate(device, label, source, folder, scratch, caldir, dest, reg, basis,
        models, seeds, order)
    flat = deserialize(joinpath(scratch, "flat-cu.bin"))
    result = "validation-$label-$source.csv"
    comparison = IOBuffer()
    println(comparison, score_header)
    open(joinpath(folder, result), "w") do io
        println(io, score_header)
        for seed in seeds
            track = sample_track(scratch, source, seed, reg.support, basis, models, order)
            for branch in (:low, :scc)
                sample = getproperty(track, branch)
                islow = branch === :low
                owned = islow ? (1:order) : (order+1:size(basis.P, 2))
                P = view(basis.P, :, owned)
                old = read_image(joinpath(caldir, string(size(basis.P, 2)-order),
                    "$branch-map.fits"))
                reference = islow ? flat.low : flat.f - flat.u
                original = (; map=old, center=pixels(reference), bias=zeros(Float32, length(owned)))
                fit = load_map(joinpath(dest, string(branch)))
                compare_fit(io, device, original, sample, branch, "flat", sample.noisy, P)
                compare_fit(io, device, fit, sample, branch, "regularized", sample.noisy, P)
                compare_fit(io, device, fit, sample, branch, "noiseless", sample.clean, P)
                constant = merge(fit, (; map=zero(fit.map)))
                compare_fit(io, device, constant, sample, branch, "mean", sample.noisy, P)
                response = load_map(joinpath(dest, "response", string(branch)))
                compare_fit(comparison, device, response, sample, branch,
                    "response", sample.noisy, P)
                compare_fit(comparison, device, response, sample, branch,
                    "noiseless", sample.clean, P)
            end
            println("evaluated ", label, " ", source, " ", seed)
            flush(stdout)
        end
    end
    write(joinpath(mkpath(joinpath(folder, "response")), result), take!(comparison))
end
