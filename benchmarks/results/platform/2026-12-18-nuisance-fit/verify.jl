const CHALLENGE_NM = (-1.0, -0.1, 0.1, 1.0)

# Inject the strongest archived leak alone, away from the push–pull
# amplitude. A zero in K' * D alone cannot verify optical rejection.
function render_challenge(reg, caldir, scratch, label)
    for b in BRANCHES
        selection = wait_for(joinpath(scratch, "selection-$b.bin"))
        id = selection.challenge
        flat = reg.s.flat
        d = reshape(directions(reg, caldir, [id]), size(flat))
        images = map(CHALLENGE_NM) do h
            read_camera(reg.s, Float32.(flat .+ h .* d), b)
        end
        publish(joinpath(scratch, "challenge-$label-$b.bin"), (; id, images))
    end
end

function verify_challenge(folder, scratch)
    open(joinpath(folder, "challenge.csv"), "w") do io
        println(io, "backend,branch,injected_mode,injected_nm,selection,nuisance,mode,linear_nm,measured_nm")
        for b in BRANCHES, label in ("cpu", "amd")
            fit = deserialize(joinpath(scratch, "fit-$b.bin"))
            data = deserialize(joinpath(scratch, "challenge-$label-$b.bin"))
            @assert data.id == fit.challenge
            flat = camera_signal(deserialize(joinpath(scratch, "flat-$label.bin")), b)
            for (h, image) in zip(CHALLENGE_NM, data.images)
                predicted = h .* (fit.K' * fit.response)
                measured = fit.K' * pixels(image - flat)
                for (i, group) in pairs(fit.groups), j in 1:2
                    row = 2(i-1) + j
                    if data.id in group.ids
                        @assert abs(predicted[row]) < 1e-7
                    end
                    mode = probe_ids[owned(b)[j]]
                    fields = (label, b, data.id, h, group.name, length(group.ids), mode,
                        predicted[row], measured[row])
                    println(io, join(fields, ','))
                end
            end
        end
    end
end

function compare_native(io, b, fit, flats, cases, index)
    extract(image) = camera_signal(image, b)
    project(side) = fit.K' * stack(pixels(extract(cases[side][c]) -
        extract(flats[side])) for c in CASES)
    ref, test = project(:cpu), project(:amd)
    arms = b == :low ? (:low,) : (:f, :u)
    for (c, which) in pairs(CASES)
        raw = map(arms) do a
            x = Float64.(cases.cpu[which][a])
            y = Float64.(cases.amd[which][a])
            return (; image=relative(y, x), flux=abs(sum(y)/sum(x) - 1))
        end
        image = maximum(x -> x.image, raw)
        flux = maximum(x -> x.flux, raw)
        @assert max(image, flux) < 1e-4
        for (i, g) in pairs(fit.groups)
            rows = (2i-1):2i
            gap(k) = test[rows, k] - ref[rows, k]
            absolute = norm(gap(c), Inf)
            paired = norm(gap(c) - gap(1), Inf)
            fields = (index..., b, which, g.name, length(g.ids), image, flux, absolute, paired)
            println(io, join(fields, ','))
        end
    end
    return (; cpu=ref, amd=test)
end

function verify_native(folder, scratch)
    both(f) = (; cpu=f("cpu"), amd=f("amd"))
    flats = both(label -> deserialize(joinpath(scratch, "flat-$label.bin")))
    checks = both(label -> deserialize(joinpath(scratch, "check-$label.bin")))
    open(joinpath(folder, "native.csv"), "w") do io
        println(io, "seed,rotation,stratum,branch,case,selection,nuisance,image_relative,flux_relative,max_abs_nm,max_paired_nm")
        open(joinpath(folder, "flat.csv"), "w") do flat_io
            println(flat_io, "backend,branch,selection,nuisance,mode,truth_nm,measured_nm")
            for b in BRANCHES
                fit = deserialize(joinpath(scratch, "fit-$b.bin"))
                result = compare_native(io, b, fit, flats, checks, (0, 0, 0))
                for label in keys(result), (i, g) in pairs(fit.groups), j in 1:2
                    slot = owned(b)[j]
                    truth = injection(51, CASES[j+1])[slot]
                    value = result[label][2(i-1)+j, j+1]
                    @assert sign(value) == sign(truth)
                    fields = (label, b, g.name, length(g.ids), probe_ids[slot], truth, value)
                    println(flat_io, join(fields, ','))
                end
                for seed in TEST_SKIES, r in 1:ROTATIONS, k in 1:STRATA
                    is_anchor(seed, r, k) || continue
                    data = both(label -> deserialize(shot_path(scratch, label, seed, r, k)))
                    compare_native(io, b, fit, flats, data, (seed, r, k))
                end
            end
        end
    end
end

function verify_projections(folder, scratch)
    rows = map(BRANCHES) do b
        fit = deserialize(joinpath(scratch, "fit-$b.bin"))
        2 * length(fit.groups)
    end
    counts = NamedTuple{BRANCHES}(rows)
    open(joinpath(folder, "parity.csv"), "w") do io
        println(io, "seed,rotation,branch,max_abs_nm,max_variance_relative,relative_norm,variance_relative_norm,peak_electrons")
        for seed in TEST_SKIES, r in 1:ROTATIONS, b in BRANCHES
            result(label) = wait_for(joinpath(scratch, "result-$label-$b-$seed-$r.bin"))
            ref, test = result("cpu"), result("amd")
            @assert size(ref.x) == size(test.x) == (counts[b], length(CASES), STRATA)
            @assert ref.charge == test.charge
            gap = maximum(abs, ref.x - test.x)
            ratio = maximum(abs, test.variance ./ ref.variance .- 1)
            @assert gap < 1e-7 && ratio < 1e-9
            fields = (seed, r, b, gap, ratio, test.err, test.variance_error, ref.charge)
            println(io, join(fields, ','))
        end
    end
end
