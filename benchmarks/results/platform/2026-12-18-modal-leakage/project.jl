const TERMS_HEADER = "modal_nm,other_nm,mixed_nm,full_nm"

function project_terms(device, K, terms)
    Y = stack(pixels, values(terms))
    result, err = estimates(device, K, Y)
    @assert err < 1e-9
    closure = result[:, 1] + result[:, 2] + result[:, 3] - result[:, 4]
    @assert norm(closure, Inf) < 1e-7
    return (; result, err)
end

function check_injection(reg, caldir, scratch, folder, label, source)
    flat = deserialize(joinpath(scratch, "flat-$label.bin"))
    fit = deserialize(joinpath(scratch, "fit-$source.bin"))
    fields = directions(reg, caldir, probe_ids)
    x = [0.1, 0.0, -0.1, 0.0]
    pupil = Float32.(reg.s.flat .+ reshape(fields * x, size(reg.s.flat)))
    shot = observation(reg.s, pupil)
    open(joinpath(folder, "injection-$label.csv"), "w") do io
        println(io, "branch,condition,m1_nm,m2_nm,m29_nm,m30_nm")
        for b in BRANCHES
            y = pixels(camera_signal(shot, b) - camera_signal(flat, b))
            a = fit[b].K' * y
            j = b == :low ? 1 : 3
            println(io, join((b, fit[b].condition, a...), ','))
            @assert abs(a[j] - x[j]) < 0.005
        end
    end
end

# Read the common optical replays once per projection backend. Keep the
# mixed image independent of the subtraction of the projected terms.
function project_replays(device, label, source, scratch, folder)
    fit = deserialize(joinpath(scratch, "fit-$source.bin"))
    flat = deserialize(joinpath(scratch, "flat-$source.bin"))
    open(joinpath(folder, "estimates-$label.csv"), "w") do io
        println(io, "seed,rotation,stratum,sample,branch,mode,pupil_nm,$TERMS_HEADER,relative_projection")
        for seed in FLOOR_SEEDS, r in 1:ROTATIONS, k in 0:STRATA
            data = deserialize(shot_path(scratch, source, seed, r, k))
            t = k == 0 ? 0 : sample_indices(WINDOW, STRATA)[k]
            for b in BRANCHES
                terms = image_terms(flat, data.shots, b)
                (; result, err) = project_terms(device, fit[b].K, terms)
                for (j, mode) in pairs(probe_ids)
                    row = (seed, r, k, t, b, mode, data.coefficients[j], result[j, :]..., err)
                    println(io, join(row, ','))
                end
            end
        end
    end
end

function verify_triplets(scratch, folder, source)
    fit = deserialize(joinpath(scratch, "fit-$source.bin"))
    reference = deserialize(joinpath(scratch, "flat-cpu.bin"))
    flat = deserialize(joinpath(scratch, "flat-$source.bin"))
    open(joinpath(folder, "native.csv"), "w") do io
        println(io, "seed,rotation,stratum,branch,max_image,max_flux,modal_delta_nm,other_delta_nm,mixed_delta_nm,full_delta_nm")
        for seed in FLOOR_SEEDS, r in 1:ROTATIONS
            k = anchor_index(seed, r)
            data(label) = deserialize(shot_path(scratch, label, seed, r, k))
            cpu, gpu = data("cpu"), data(source)
            @assert cpu.coefficients == gpu.coefficients
            for b in BRANCHES
                image = flux = 0.0
                arms = b == :low ? (:low,) : (:f, :u)
                for which in (:flat, :modal, :other, :full), arm in arms
                    x = Float64.((which == :flat ? reference : cpu.shots[which])[arm])
                    y = Float64.((which == :flat ? flat : gpu.shots[which])[arm])
                    image = max(image, relative(y, x))
                    flux = max(flux, relative(sum(y), sum(x)))
                end
                ix = b == :low ? 1 : 3
                function scored(f, shots)
                    y = image_terms(f, shots, b)
                    return project_terms(Array, fit[b].K, y).result[ix, :]
                end
                dx = scored(flat, gpu.shots) - scored(reference, cpu.shots)
                println(io, join((seed, r, k, b, image, flux, dx...), ','))
                @assert max(image, flux) < 1e-4
                @assert all(isfinite, dx)
            end
        end
    end
end

function check_pupils(scratch, folder, source)
    open(joinpath(folder, "pupils.csv"), "w") do io
        println(io, "seed,rotation,stratum,max_closure_nm,max_remaining_mode_nm,modal_rms_nm,other_rms_nm,full_rms_nm")
        for seed in FLOOR_SEEDS, r in 1:ROTATIONS, k in 0:STRATA
            data = deserialize(shot_path(scratch, source, seed, r, k))
            x = data.metrics
            @assert hypot(x.rms_modal, x.rms_other) ≈ x.rms_full
            println(io, join((seed, r, k, x...), ','))
        end
    end
end
