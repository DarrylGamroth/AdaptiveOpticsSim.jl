# Verify the injected OPD after rounding to the graph input type, including
# the large piston term. Fit all four pupil directions simultaneously.
function check_injection(reg, caldir, scratch, folder)
    fields = directions(reg, caldir, probe_ids)
    support = reg.support
    P = fields[vec(support), :] .* 1e9
    P .-= mean(P; dims=1)
    factor = qr(P)
    open(joinpath(folder, "injection.csv"), "w") do io
        println(io, "seed,rms_nm,rounding_rms_nm,coefficient_error,peak_error_nm")
        for seed in test_tracks
            frames = fetch_track(scratch, seed)
            shifted, a = inject(frames, fields)
            diffs = [Float64.(x[support]) .- y[support] for (x, y) in zip(shifted, frames)]
            observed = reduce(hcat, diffs) .* 1e9
            observed .-= mean(observed; dims=1)
            expected = P * a
            recovered = factor \ observed
            rounding = sqrt(mean(abs2, observed - expected))
            row = (seed, sqrt(mean(abs2, expected)), rounding, relative(recovered, a),
                maximum(abs, recovered - a))
            println(io, join(row, ','))
            @assert relative(recovered, a) < 1e-3
        end
    end
end
