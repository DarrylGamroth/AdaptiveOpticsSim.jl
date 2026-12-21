# Compare averaging after propagation with propagation after averaging.
# Use precisely the same samples on both sides. Stratum zero in the
# main replay uses all 320 steps and would confound this comparison.
function compare_averaging(device, label, reg, caldir, scratch, folder)
    fit = deserialize(joinpath(scratch, "fit-$label.bin"))
    flat = deserialize(joinpath(scratch, "flat-$label.bin"))
    basis = modal_basis(directions(reg, caldir, probe_ids), reg.support)
    times = sample_indices(WINDOW, STRATA)
    open(joinpath(folder, "averaging.csv"), "w") do io
        println(io, "seed,rotation,branch,mode,modal_delta_nm,other_delta_nm,mixed_delta_nm,full_delta_nm,relative_projection")
        for seed in FLOOR_SEEDS
            track = fetch_track(scratch, seed)
            for r in 1:ROTATIONS
                pupils = view(track, (r-1)*WINDOW .+ times)
                from_mean = render_split(reg, basis, mean_pupil(pupils))
                samples = [deserialize(shot_path(scratch, label, seed, r, k))
                    for k in 1:STRATA]
                @assert mean(x -> x.coefficients, samples) ≈ from_mean.coefficients
                for b in BRANCHES
                    function project(data)
                        terms = image_terms(flat, data.shots, b)
                        return project_terms(device, fit[b].K, terms)
                    end
                    a = project(from_mean)
                    after = mean(x -> project(x).result, samples)
                    delta = after - a.result
                    for (j, mode) in pairs(probe_ids)
                        println(io, join((seed, r, b, mode, delta[j, :]..., a.err), ','))
                    end
                end
                println("checked mean of samples ", seed, " ", r)
                flush(stdout)
            end
        end
    end
end
