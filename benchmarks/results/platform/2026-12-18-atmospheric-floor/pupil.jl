# Exploratory scale check. Project the time-mean physical wavefront
# onto the four mirror directions without using any camera data.
function pupil_means(reg, caldir, scratch, folder)
    fields = directions(reg, caldir, probe_ids)
    maps = [reshape(v, size(reg.s.flat)) for v in eachcol(fields)]
    P = wavefronts(maps, reg.support)
    factor = qr(P)
    @assert norm(factor \ P - I) < 1e-10
    n = SLOT * length(probe_ids)
    open(joinpath(folder, "pupil.csv"), "w") do io
        println(io, "seed,rotation,mean_field_rms_nm,m1_nm,m2_nm,m29_nm,m30_nm")
        for seed in FLOOR_SEEDS
            frames = fetch_track(scratch, seed)
            for r in 1:ROTATIONS
                avg = zeros(Float64, size(reg.s.flat))
                for k in (r-1)*n+1:r*n
                    avg .+= frames[k]
                end
                y = vec(wavefronts([avg ./ n], reg.support))
                coefficients = factor \ y
                @assert norm(y - P * coefficients) <= norm(y)
                println(io, join((seed, r, sqrt(mean(abs2, y)), coefficients...), ','))
            end
        end
    end
end
