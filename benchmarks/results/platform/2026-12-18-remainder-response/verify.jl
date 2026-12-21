using SHA

function signed_parity(folder)
    scores(label) = read_table(joinpath(folder, "signed-$label.csv"))
    reference = scores("cpu")
    n = length(FLOOR_SEEDS) * ROTATIONS * STRATA * length(BRANCHES) *
        length(probe_ids) * length(SCALES)
    @assert length(reference) == length(unique(Tuple(r[1:6]) for r in reference)) == n
    open(joinpath(folder, "parity.csv"), "w") do io
        println(io, "backend,rows,max_signed_nm,max_relative")
        for label in ("cu", "amd")
            gpu = scores(label)
            @assert length(gpu) == n
            delta = err = 0.0
            for (a, b) in zip(reference, gpu)
                @assert a[1:6] == b[1:6]
                for i in 7:8
                    delta = max(delta, abs(parse(Float64, a[i]) - parse(Float64, b[i])))
                end
                err = max(err, parse(Float64, b[9]))
            end
            println(io, join((label, n, delta, err), ','))
            @assert delta < 1e-6 && err < 1e-9
        end
    end
end

function native_error(reference, test, branch)
    arms = branch == :low ? (:low,) : (:f, :u)
    image = flux = 0.0
    for arm in arms
        a, b = Float64.(reference[arm]), Float64.(test[arm])
        image = max(image, relative(b, a))
        flux = max(flux, relative(sum(b), sum(a)))
    end
    return (; image, flux)
end

function native_parity(scratch, folder)
    fit = deserialize(joinpath(scratch, "fit-amd.bin"))
    flats = map(b -> deserialize(joinpath(scratch, "flat-$b.bin")), ("cpu", "cu", "amd"))
    open(joinpath(folder, "native.csv"), "w") do io
        println(io, "backend,seed,rotation,stratum,branch,scale,max_image,max_flux,plus_delta_nm,minus_delta_nm,slope_delta_nm,even_delta_nm")
        for seed in FLOOR_SEEDS, r in 1:ROTATIONS, k in 1:STRATA
            native_sample(seed, r, k) || continue
            labels = ("cpu", "cu", "amd")
            samples = map(b -> deserialize(shot_path(scratch, b, seed, r, k)), labels)
            @assert all(x -> x.coefficients == samples[1].coefficients, samples)
            for b in BRANCHES
                j = b == :low ? 1 : 3
                scored = map(flats, samples) do flat, sample
                    data = project_pairs(Array, fit[b].K, flat, sample.shots, b)
                    data.values[j, :, :]
                end
                for g in 2:3, (i, scale) in pairs(SCALES)
                    z = native_error(flats[1], flats[g], b)
                    image, flux = z.image, z.flux
                    for s in (:plus, :minus)
                        shot(t) = samples[t].shots[i][s]
                        diff = native_error(shot(1), shot(g), b)
                        image = max(image, diff.image)
                        flux = max(flux, diff.flux)
                    end
                    d = scored[g][:, i] - scored[1][:, i]
                    terms = parity_terms(d[1], d[2], scale)
                    row = (labels[g], seed, r, k, b, scale, image, flux, d...,
                        terms.slope, terms.even)
                    println(io, join(row, ','))
                    @assert max(image, flux) < 1e-4 && all(isfinite, d)
                end
            end
        end
    end
end

# Compare the new positive replay to the original complementary-only
# measurement. Keep input regeneration separate from optical differences.
function check_remainder(scratch, prior, folder)
    old = Dict((row[1], row[2], row[3], row[5], row[6]) => parse(Float64, row[9])
        for row in read_table(joinpath(prior, "estimates-cpu.csv")) if row[3] != "0")
    rows = read_table(joinpath(folder, "signed-cpu.csv"))
    open(joinpath(folder, "prior.csv"), "w") do io
        println(io, "seed,rotation,stratum,branch,mode,prior_nm,current_nm,delta_nm")
        for row in rows
            parse(Float64, row[6]) == 1 || continue
            previous = pop!(old, Tuple(row[1:5]))
            current = parse(Float64, row[7])
            println(io, join((row[1:5]..., previous, current, current - previous), ','))
        end
        @assert isempty(old)
    end
    pupils = read_table(joinpath(prior, "pupils.csv"))
    open(joinpath(folder, "pupils.csv"), "w") do io
        println(io, "seed,rotation,stratum,remaining_mode_nm,rms_nm,prior_rms_delta_nm")
        for row in pupils
            seed, r, k = parse.(Int, row[1:3])
            k == 0 && continue
            data = deserialize(shot_path(scratch, "cu", seed, r, k))
            x = data.metrics
            delta = x.rms_other - parse(Float64, row[7])
            println(io, join((seed, r, k, x.leakage, x.rms_other, delta), ','))
        end
    end
end

# Keep a compact comparison with the committed loop diagnostics. Different
# machines may reproduce the optical experiment without byte-identical logs.
function compare_loop(current, prior, folder)
    open(joinpath(folder, "tracks.csv"), "w") do io
        println(io, "file,prior_sha256,current_sha256,identical")
        files = ["seed-$seed/fast-loop.csv" for seed in FLOOR_SEEDS]
        push!(files, "distinctness.csv")
        for file in files
            fingerprint(dir) = bytes2hex(sha256(read(joinpath(dir, file))))
            x, y = fingerprint(prior), fingerprint(current)
            println(io, join((file, x, y, x == y), ','))
        end
    end
end
