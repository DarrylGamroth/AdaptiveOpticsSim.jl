# Two physical test scales followed by two short central differences.
const SCALES = (1.0, 0.5, 0.125, 0.0625)

function native_sample(seed, r, k)
    rotation = isodd(seed) ? 1 : 2
    return r == rotation && k == anchor_index(seed, rotation)
end

function scaled_pupil(flat, other, a)
    return eltype(flat).(flat .+ a .* (Float64.(other) .- flat))
end

function signed_images(s, other, scale)
    at(a) = observation(s, scaled_pupil(s.flat, other, a))
    return (; plus=at(scale), minus=at(-scale))
end

function acquire(reg, caldir, scratch, label)
    s = reg.s
    basis = modal_basis(directions(reg, caldir, probe_ids), reg.support)
    flat = observation(s, s.flat)
    publish(joinpath(scratch, "flat-$label.bin"), flat)
    if label == "amd"
        fit = ordinary_fit(reg, basis.fields, caldir, flat)
        publish(joinpath(scratch, "fit-amd.bin"), fit)
    end
    times = sample_indices(WINDOW, STRATA)
    for seed in FLOOR_SEEDS
        track = fetch_track(scratch, seed)
        for r in 1:ROTATIONS, k in eachindex(times)
            label == "cu" || native_sample(seed, r, k) || continue
            path = shot_path(scratch, label, seed, r, k)
            parts = split_pupil(basis, s.flat, track[(r-1)*WINDOW + times[k]])
            other = parts.inputs.other
            @assert scaled_pupil(s.flat, other, 1.0) == other
            shots = map(SCALES) do scale
                pair = signed_images(s, other, scale)
                if label != "cu"
                    println("signed ", seed, " ", r, " ", k, " ", scale)
                    flush(stdout)
                end
                pair
            end
            publish(path, (; parts.coefficients, parts.metrics, shots))
            println("saved ", seed, " ", r, " ", k)
            flush(stdout)
        end
        GC.gc()
    end
end
