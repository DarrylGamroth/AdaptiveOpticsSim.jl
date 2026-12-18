const TRIALS = 8

function average_image(frames)
    total = zeros(Float64, size(first(frames)))
    for frame in frames
        total .+= frame
    end
    return Float32.(total ./ length(frames))
end

function integrated(scratch, seed, camera)
    base, signal = Matrix{Float32}[], Matrix{Float32}[]
    for start in STARTS, arm in (camera == :low ? (:low,) : (:f, :u))
        x = deserialize(block_path(scratch, seed, start, arm))
        width = arm == :low ? 4 : 20
        for t in width:width:length(x.times)
            push!(base, average_image(view(x.base, t-width+1:t)))
            push!(signal, average_image(view(x.signal, t-width+1:t)))
        end
    end
    return (; base, signal)
end

# The four cycles are separated by gaps. Never form a rolling difference
# between cycles. Difference the paired arms before differencing F and U.
function paired_vector(branch, x, reference)
    delta = x .- reference
    if branch == :scc
        iseven(length(delta)) || throw(ArgumentError("missing unfringed exposure"))
        delta = [delta[i] - delta[i+1] for i in 1:2:length(delta)]
    end
    return reduce(vcat, pixels.(delta))
end

function detector_trials(images, branch, model, seed)
    n = length(first(images.base)) * length(images.base) ÷ (branch == :low ? 1 : 2)
    samples = Matrix{Float32}(undef, n, 2TRIALS)
    saturated = 0
    for i in 1:TRIALS
        baseline = detect(images.base, model, seed + 3i)
        injected = detect(images.signal, model, seed + 3i + 1)
        null = detect(images.base, model, seed + 3i + 2)
        saturated += baseline.saturated + injected.saturated + null.saturated
        samples[:, i] = paired_vector(branch, injected.values, baseline.values)
        samples[:, TRIALS+i] = paired_vector(branch, null.values, baseline.values)
    end
    return samples, saturated
end

function build_samples(scratch, folder)
    flat = deserialize(joinpath(scratch, "nominal.bin"))
    open(joinpath(folder, "charges.csv"), "w") do io
        println(io, "seed,camera,level,exposures,max_expected_e,mean_total_e,saturated")
        for seed in SKY_SEEDS, branch in (:low, :scc)
            images = integrated(scratch, seed, branch)
            y = paired_vector(branch, images.signal, images.base)
            prefix = joinpath(scratch, "$seed-$branch")
            serialize("$prefix-clean.bin", reshape(y, :, 1))
            for (level, peak) in pairs(levels(flat))
                model = cameras(flat; peak)[branch]
                # Reuse trial keys across flux levels for paired comparisons.
                stream = 1000seed + (branch == :low ? 0 : 500)
                X, saturated = detector_trials(images, branch, model, stream)
                serialize("$prefix-$level.bin", X)
                all_frames = vcat(images.base, images.signal)
                max_e = maximum(maximum, all_frames) * model.scale
                total_e = mean(f -> sum(Float64, f), all_frames) * model.scale
                row = (seed, branch, level, length(images.base), max_e, total_e, saturated)
                println(io, join(row, ','))
                flush(io)
            end
            println("detector ", seed, " ", branch)
            flush(stdout)
            GC.gc()
        end
    end
end
