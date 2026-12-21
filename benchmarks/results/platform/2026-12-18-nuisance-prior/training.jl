# Freeze the choices using the previous calibration-only rankings.
function mode_sets(b)
    rows = read_rows(joinpath(@__DIR__, "../2026-12-18-nuisance-fit/ranking.csv"))
    candidates = filter(r -> r[1] == string(b), rows)
    @assert length(candidates) == NMODES - length(probe_ids)
    function leading(column)
        ordered = sort(candidates; by=r -> parse(Int, r[column]))
        return [parse(Int, r[2]) for r in first(ordered, 8)]
    end
    return [(name=:leakage, ids=leading(5)), (name=:overlap, ids=leading(6)),
        (name=:order, ids=collect(3:18))]
end

function training_tracks!(reg, root, target, execution, scratch, folder)
    @assert isdisjoint(TRAIN_SKIES, TEST_SKIES)
    ctrl = controller(root)
    indices = [sample_step(r, k) for r in 1:ROTATIONS for k in 1:STRATA]
    for seed in TRAIN_SKIES
        frames = fast_track(root, reg, ctrl, target, execution, seed,
            ROTATIONS * WINDOW, folder)
        # The first frame is retained only for the cross-sky distinctness check.
        publish(joinpath(scratch, "frames-$seed.bin"), frames[[1; indices]])
        println("trained sky ", seed)
        flush(stdout)
        GC.gc()
    end
    check_tracks(scratch, folder, reg.support, vcat(TRAIN_SKIES, TEST_SKIES))
end

function training_pupils(reg, scratch)
    function sky(seed)
        frames = fetch_track(scratch, seed)
        @assert length(frames) == 1 + ROTATIONS * STRATA
        y = stack(view(frames, 2:length(frames))) do frame
            pupil_nm(Float64.(frame) .- reg.s.flat, reg.support)
        end
        return y
    end
    return reduce(hcat, map(sky, TRAIN_SKIES))
end

# Estimate the nuisance distribution on the physical pupil, conditioning
# the projection on the four targets so they do not leak into the prior.
function nuisance_samples(P, Y, count)
    factor = qr(P)
    cond(factor.R) < 1e4 || error("dependent pupil modes")
    z = (factor \ Y)[5:end, :]
    size(z, 2) % count == 0 || throw(ArgumentError("partial window"))
    windows = reshape(z, size(z, 1), count, :)
    return (; fixed=dropdims(mean(windows; dims=2); dims=2), drift=z)
end

function write_moments(io, branch, group, samples)
    for case in keys(samples)
        Z = samples[case]
        C = Z * Z' / size(Z, 2)
        for (i, a) in pairs(group.ids), (j, b) in pairs(group.ids)
            row = (branch, group.name, case, a, b, size(Z, 2), C[i, j])
            println(io, join(row, ','))
        end
    end
end
