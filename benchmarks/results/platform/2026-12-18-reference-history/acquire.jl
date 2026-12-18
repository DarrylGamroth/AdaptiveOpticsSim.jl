function acquire_training(reg, scratch)
    s = reg.s
    for seed in TRAIN
        frames = fetch_track(scratch, seed)
        function integrate(camera, times, width)
            return [average_image([frame(s, camera, frames[t]) for t in chunk])
                for chunk in Iterators.partition(times, width)]
        end
        function chopped_arm(camera, offset)
            times = [i + offset + t for i in 0:SAMPLES:length(frames)-1 for t in 1:20]
            return integrate(camera, times, 20)
        end
        low = integrate(s.llowfs, eachindex(frames), 4)
        f = chopped_arm(s.scc, 0)
        u = chopped_arm(s.unfringed, 20)
        publish(joinpath(scratch, "training-$seed.bin"), (; low, f, u))
        println("training ", seed)
        flush(stdout)
    end
end

phase_offset(seed) = (findfirst(==(seed), TEST) - 1) * BLOCKS * SAMPLES

function acquire_test(reg, caldir, scratch)
    s = reg.s
    fields = directions(reg, caldir, probe_ids)
    for seed in TEST
        offset = phase_offset(seed)
        pupils = inputs(fetch_track(scratch, seed), fields; offset)
        for cycle in 1:BLOCKS
            start = (cycle - 1) * SAMPLES + 1
            function arm(camera, name, times, width)
                anchor = seed == first(TEST) && cycle == 1 ?
                    joinpath(scratch, "cu-$name.bin") : nothing
                return arm_data(s, camera, pupils, fields, times, width, anchor; offset)
            end
            low = arm(s.llowfs, :low, start:start+39, 4)
            f = arm(s.scc, :f, start:start+19, 20)
            u = arm(s.unfringed, :u, start+20:start+39, 20)
            pair(name) = vcat(f[name], u[name])
            scc = (; A=f.A - u.A, base=pair(:base), fixed=pair(:fixed), drift=pair(:drift))
            publish(joinpath(scratch, "cycle-$seed-$cycle.bin"), (; low, scc))
            println("cycle ", seed, " ", cycle)
            flush(stdout)
            GC.gc()
        end
    end
end

function native_samples(reg, caldir, scratch, label)
    s = reg.s
    fields = directions(reg, caldir, probe_ids)
    pupils = inputs(fetch_track(scratch, first(TEST))[1:21], fields)
    for (arm, camera, t) in ((:low, s.llowfs, 1), (:f, s.scc, 1), (:u, s.unfringed, 21))
        sample = camera_samples(s, camera, pupils, fields, t)
        publish(joinpath(scratch, "$label-$arm.bin"), sample)
        println("native ", arm)
        flush(stdout)
    end
end
