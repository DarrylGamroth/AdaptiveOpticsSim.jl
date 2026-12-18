function state_changes(reg, scratch, folder)
    times = [t for start in STARTS for t in start:start+39]
    pupils = map(SKY_SEEDS) do seed
        frames = fetch_track(scratch, seed)
        wavefronts(frames, reg.support)
    end
    open(joinpath(folder, "pupils.csv"), "w") do io
        println(io, "seed,rms_nm,lag_delta_nm,other_delta_nm")
        rms(x) = sqrt(mean(abs2, x))
        for (i, seed) in enumerate(SKY_SEEDS)
            current = pupils[i][:, times]
            lagged = pupils[i][:, times .- LAG]
            other = pupils[3-i][:, times]
            row = (seed, rms(current), rms(current - lagged), rms(current - other))
            println(io, join(row, ','))
        end
    end
end
