# Subtract paired images before the chop to preserve the small differential.
# Detector draws are per exposure, so adjacent chopped samples share a draw.
function differential(branch, x, baseline)
    delta = x .- baseline
    samples = branch == :low ? delta : chopped(delta)
    return stack(pixels, samples)
end

function noise_pair(images, model, seed)
    a = detect(images, model, seed)
    @assert iszero(a.saturated)
    return a.values
end

function moving_average(n, width)
    1 <= width <= n || throw(ArgumentError("invalid averaging window"))
    W = zeros(n, n - width + 1)
    for j in axes(W, 2)
        W[j:j+width-1, j] .= 1 / width
    end
    return W
end

# Integrate sin and cos over the exact temporal support of each estimate.
# Rows of H are the constant, sine and cosine components in that order.
function harmonic_basis(branch, steps)
    period = branch == :low ? 4 : 20
    window = branch == :low ? 4 : 40
    phase = 2π * frequency_hz * period_s .* ((1:steps) .- 0.5)
    source = hcat(ones(steps), sin.(phase), cos.(phase))
    return stack(vec(mean(view(source, t-window+1:t, :); dims=1))
        for t in window:period:steps)
end

function reductions(branch, steps)
    H = harmonic_basis(branch, steps)
    n = size(H, 2)
    widths = branch == :low ? (1, 5, 10, 20, 40, 80) : (1, 3, 7, 15)
    windows = [w for w in widths if w <= n]
    matrices = [moving_average(n, w) for w in windows]
    blocks = cumsum([0; size.(matrices, 2)])
    if n >= 3
        @assert rank(H) == 3
        push!(matrices, pinv(H))
    end
    return (; windows, blocks, matrix=reduce(hcat, matrices))
end

function project_pair(device, K, data, reduction)
    # Device GEMMs apply the spatial inverse followed by causal windows
    # and the offline harmonic regression. Compare with a Float64 evaluation.
    W = reduction.matrix
    k = Float32.(K)
    coeff = transpose(device(k)) * device(data)
    estimates = Float64.(Array(coeff * device(Float32.(W))))
    reference = transpose(Float64.(k)) * Float64.(data) * W
    err = relative(estimates, reference)
    @assert isfinite(err) && err < 1e-3
    return estimates, err
end

function score_pair(io, harmonic, ids, branch, estimates, truth, reduction, err)
    cadence = branch == :low ? 2 : 10
    support = branch == :low ? 2 : 20
    expected = truth * reduction.matrix
    for (i, width) in enumerate(reduction.windows)
        range = reduction.blocks[i]+1:reduction.blocks[i+1]
        delay = (support + (width - 1) * cadence) / 2
        for j in 1:2
            x = estimates[j, range]
            t = expected[j, range]
            rms = sqrt(mean(abs2, x - t))
            ratio = iszero(norm(t)) ? missing : relative(x, t)
            row = (ids..., branch, j, width, delay, length(x), rms, ratio, err)
            println(io, join(row, ','))
        end
    end
    if size(expected, 2) > last(reduction.blocks)
        for j in 1:2
            x = estimates[j, end-2:end]
            t = expected[j, end-2:end]
            row = (ids..., branch, j, x..., norm(x-t) / 0.1)
            println(harmonic, join(row, ','))
        end
    end
end

function score_camera(io, harmonic, device, pair, maps, model, seed, branch, trials)
    ref, injected = pair.base[branch], pair.shifted[branch]
    t = temporal_targets(pair.a, 2)[branch]
    red = reductions(branch, size(pair.a, 2))
    @assert size(red.matrix, 1) == size(t, 2)
    function record(images, base, truth, trial, kind)
        data = differential(branch, images, base)
        for name in keys(maps)
            y, err = project_pair(device, maps[name][branch], data, red)
            ids = (seed, name, trial, kind)
            score_pair(io, harmonic, ids, branch, y, truth, red, err)
        end
    end
    record(injected, ref, t, 0, :clean)
    for i in 1:trials
        stream = 10_000seed + (branch == :low ? 0 : 1000) + 3i
        baseline = noise_pair(ref, model, stream)
        record(noise_pair(injected, model, stream + 1), baseline, t, i, :noisy)
        record(noise_pair(ref, model, stream + 2), baseline, zero(t), i, :null)
    end
end

function score_tracks(device, label, source, caldir, scratch, folder; trials=8)
    maps = deserialize(joinpath(scratch, "maps.bin"))
    models = cameras((; low=read_image(joinpath(caldir, "low-flat.fits"))))
    open(joinpath(folder, "windows-$label-$source.csv"), "w") do io
        open(joinpath(folder, "harmonics-$label-$source.csv"), "w") do harmonic
            keys = "seed,model,trial,kind,camera,output"
            println(io, keys, ",width,delay_ms,count,rms_nm,relative,arithmetic")
            println(harmonic, keys, ",static_nm,sin_nm,cos_nm,error_per_peak")
            for seed in test_tracks
                pair = deserialize(joinpath(scratch, "paired-$source-$seed.bin"))
                for branch in (:low, :scc)
                    score_camera(io, harmonic, device, pair, maps, models[branch],
                        seed, branch, trials)
                end
                println("scored ", source, " ", seed)
                flush(stdout)
                GC.gc()
            end
        end
    end
end
