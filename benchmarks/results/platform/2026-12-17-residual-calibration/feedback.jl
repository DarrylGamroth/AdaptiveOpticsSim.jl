function admit!(a, estimate, gain, limit)
    a .-= gain .* estimate
    accepted = all(x -> isfinite(x) && abs(x) <= limit, a)
    accepted || fill!(a, 0)
    return accepted
end

# Hold admitted offsets until the next complete exposure. A rejected
# contribution clears and disarms only that branch for the rest of the run.
function replay_feedback(io, reg, basis, models, fits, frames, baseline, scale, seed)
    s = reg.s
    n = length(fits.low.bias)
    a = zeros(Float32, n + length(fits.scc.bias))
    low, high = view(a, 1:n), view(a, n+1:length(a))
    active_low, active_high = true, true
    surface = zero(s.flat)
    f, u = zero(first(baseline.scc)), zero(first(baseline.scc))
    windows = zeros(Float64, size(f))
    base_seed = 2 * (10_000 + seed)
    rms(x) = std(Float64.(x[reg.support]); corrected=false) * 1e9
    contrast(y) = mean(Float64, view(y, scale.region)) / scale.peak
    for t in 4:4:length(frames)
        block = [frames[i] + surface for i in t-3:t]
        state = cld(t, 20)
        arm = isodd(state) ? s.scc : s.unfringed
        windows .+= exposure(s, arm, block, 1:4)
        before = mean(i -> rms(frames[i]), t-3:t)
        after = mean(rms, block)
        x, y = NaN, NaN
        if active_low
            image = exposure(s, s.llowfs, block, 1:4)
            signal, _ = readout(image, models.low, base_seed, t ÷ 4)
            estimate = predict(Array, fits.low, pixels(signal))
            active_low = admit!(low, estimate, 0.05, 0.2)
        end
        if t % 20 == 0
            image = Float32.(windows ./ 5)
            fill!(windows, 0)
            signal, _ = readout(image, models.scc, base_seed + 1, state)
            if isodd(state)
                f = signal
            else
                u = signal
                x, y = contrast(baseline.scc[state]), contrast(image)
            end
            if state >= 2 && active_high
                estimate = predict(Array, fits.scc, pixels(f - u))
                active_high = admit!(high, estimate, 0.05, 0.2)
            end
        end
        surface = incident(reg, basis, a) - s.flat
        println(io, join((seed, t, before, after, x, y, active_low, active_high,
            maximum(abs, low), maximum(abs, high)), ','))
    end
end

function feedback(reg, folder, scratch, caldir, dest, label, seeds)
    fits = (; low=load_map(joinpath(dest, "low")), scc=load_map(joinpath(dest, "scc")))
    basis = pupil_basis(reg, caldir, length(fits.low.bias) + length(fits.scc.bias))
    models = cameras(deserialize(joinpath(scratch, "flat-cu.bin")))
    scale = contrast_scale(reg.s)
    open(joinpath(folder, "feedback-$label.csv"), "w") do io
        println(io, "seed,step,open_nm,guarded_nm,open_contrast,guarded_contrast,low_armed,scc_armed,low_offset_nm,scc_offset_nm")
        for seed in seeds
            frames = deserialize(joinpath(scratch, "frames-$seed.bin"))
            baseline = deserialize(joinpath(scratch, "images-$label-$seed.bin"))
            replay_feedback(io, reg, basis, models, fits, frames, baseline, scale, seed)
            println("validated guard ", seed)
            flush(io)
            flush(stdout)
        end
    end
end
