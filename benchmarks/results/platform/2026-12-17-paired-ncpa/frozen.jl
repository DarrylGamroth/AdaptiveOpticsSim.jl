# Positive control only. This uses the held-out OPD to measure the local
# derivative and cannot be used to select or train the fixed maps.
function frozen_control(reg, caldir, scratch, folder)
    fields = directions(reg, caldir, probe_ids)
    maps = deserialize(joinpath(scratch, "maps.bin"))
    p = size(maps.flat.low, 1)
    a = [0.1, -0.1, -0.1, 0.1]
    open(joinpath(folder, "frozen.csv"), "w") do io
        println(io, "seed,model,camera,static_nm,second_nm,relative")
        for seed in test_tracks
            pupil = first(fetch_track(scratch, seed))
            function observe(x)
                opd = Float32.(pupil .+ reshape(fields * x, size(pupil)))
                return Float64.(measurement(observation(reg.s, opd)))
            end
            y = observe(a) - observe(zero(a))
            D = stack(eachcol(0.5I(4))) do delta
                observe(delta) - observe(-delta) # 1 nm difference
            end
            control = paired_maps(D, p)
            for (camera, rows, owned) in ((:low, 1:p, 1:2), (:scc, p+1:length(y), 3:4))
                for (name, K) in pairs((; maps..., control))
                    estimate = K[camera]' * y[rows]
                    row = (seed, name, camera, estimate..., relative(estimate, a[owned]))
                    println(io, join(row, ','))
                end
            end
        end
    end
end
