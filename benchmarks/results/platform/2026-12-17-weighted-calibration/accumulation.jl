const DURATIONS_S = (20, 200, 2000)

# Sum N independent Poisson charges at each pixel of an identical scene.
# Dark charge adds linearly, independent read standard deviations in
# quadrature. Divide back into the original intensity units in readout.
function accumulated_camera(camera, n, maximum_power)
    n > 0 || throw(ArgumentError("invalid number of reads"))
    μ = maximum_power * camera.scale + camera.dark
    # Saturation is per read. A sum of already clipped pixels cannot
    # be modeled by clipping once at the end.
    μ + 10sqrt(μ) < camera.well || error("insufficient single-read headroom")
    return Camera(n * camera.scale, n * camera.dark, sqrt(n) * camera.read, Inf)
end

function accumulated_samples(data, branch, camera, stream)
    power = max(maximum(maximum, data.base), maximum(maximum, data.fixed))
    designs = map(enumerate(DURATIONS_S)) do (k, seconds)
        n = Int(seconds / (CYCLES * SAMPLES * period_s))
        model = accumulated_camera(camera, n, power)
        return stack(1:TRIALS) do i
            key = stream + 100k + 2i
            a = detect(data.base, model, key)
            b = detect(data.fixed, model, key + 1)
            paired_vector(branch, b.values, a.values)
        end
    end
    return reduce(hcat, designs)
end

function accumulated_fit(device, seed, branch, peak, caldir, scratch)
    flat = (; low=read_image(joinpath(caldir, "low-flat.fits")))
    camera = cameras(flat; peak)[branch]
    blocks = map(1:CYCLES) do cycle
        data = deserialize(joinpath(scratch, "cycle-$seed-$cycle.bin"))[branch]
        stream = 20_000_000 + 100_000seed + 1000cycle + (branch == :low ? 0 : 500)
        Y = accumulated_samples(data, branch, camera, stream)
        v = pixel_variance(data.base, data.base, branch, camera)
        # A common repetition factor cancels from relative weights.
        R, P = compress_design(view(data.A, :, 1:4), v, :weighted)
        Z, err = estimates(device, P, Y)
        return (; R, Z, err)
    end
    R = reduce(vcat, [x.R for x in blocks])
    Z = reduce(vcat, [x.Z for x in blocks])
    coeff = R \ Z
    return coeff[branch == :low ? 1 : 3, :], maximum(x -> x.err, blocks)
end

function accumulate_static(device, label, caldir, scratch, folder)
    open(joinpath(folder, "accumulated-$label.csv"), "w") do io
        println(io, "seed,camera,peak_e,seconds,mean_nm,rms_error_nm,projection_error")
        for seed in SEEDS, peak in PEAKS, branch in (:low, :scc)
            x, err = accumulated_fit(device, seed, branch, peak, caldir, scratch)
            for (seconds, values) in zip(DURATIONS_S, Iterators.partition(x, TRIALS))
                expected = truth(branch, :fixed, 0)
                rms = sqrt(mean(abs2, values .- expected))
                println(io, join((seed, branch, peak, seconds, mean(values), rms, err), ','))
            end
            flush(io)
            GC.gc()
            println("accumulated ", label, " ", seed, " ", peak, " ", branch)
            flush(stdout)
        end
    end
end
