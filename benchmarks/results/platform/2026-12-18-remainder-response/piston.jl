# Additional CUDA precision check. A constant OPD changes the global
# phase of each wavelength, leaving its ideal intensity invariant.
function piston_check(reg, caldir, scratch, folder, device)
    s = reg.s
    basis = modal_basis(directions(reg, caldir, probe_ids), reg.support)
    flat = deserialize(joinpath(scratch, "flat-cu.bin"))
    fit = deserialize(joinpath(scratch, "fit-amd.bin"))
    times = sample_indices(WINDOW, STRATA)
    open(joinpath(folder, "piston.csv"), "w") do io
        println(io, "seed,rotation,stratum,branch,mode,piston_nm,image_error,flux_error,plus_delta_nm,linear_delta_nm,odd_excess_delta_nm,even_delta_nm,slope_change_delta_nm,half_nonlinear_delta_nm")
        for seed in FLOOR_SEEDS
            track = fetch_track(scratch, seed)
            for r in 1:ROTATIONS, k in 1:STRATA
                source = deserialize(shot_path(scratch, "cu", seed, r, k))
                pupil = track[(r-1)*WINDOW + times[k]]
                other = split_pupil(basis, s.flat, pupil).inputs.other
                piston = mean(Float64.(other[reg.support]) - s.flat[reg.support])
                centered = Float64.(other) .- piston
                shots = map(a -> signed_images(s, centered, a), SCALES)
                for b in BRANCHES
                    image = flux = 0.0
                    for (before, after) in zip(source.shots, shots), sign in (:plus, :minus)
                        e = native_error(before[sign], after[sign], b)
                        image = max(image, e.image)
                        flux = max(flux, e.flux)
                    end
                    j = b == :low ? 1 : 3
                    function metrics(batch)
                        p = project_pairs(device, fit[b].K, flat, batch, b)
                        x = response_terms(p.values[j, :, :])
                        full = partition_response(x.full, 1.0, x.linear)
                        half = partition_response(x.half, 0.5, x.linear)
                        return [full.plus, x.linear, full.odd_excess, full.even,
                            x.slope_change, half.nonlinear]
                    end
                    delta = metrics(shots) - metrics(source.shots)
                    @assert all(isfinite, delta)
                    println(io, join((seed, r, k, b, probe_ids[j], 1e9*piston,
                        image, flux, delta...), ','))
                end
                if k == STRATA
                    flush(io)
                    println("piston ", seed, " ", r)
                    flush(stdout)
                end
            end
            GC.gc()
        end
    end
end
