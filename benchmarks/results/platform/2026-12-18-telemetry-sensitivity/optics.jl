phase_offset(seed) = (findfirst(==(seed), TEST) - 1) * BLOCKS * SAMPLES

function observe_test(reg, caldir, scratch)
    fields = directions(reg, caldir, probe_ids)
    s = reg.s
    for seed in TEST
        offset = phase_offset(seed)
        pupils = inputs(fetch_track(scratch, seed), fields; offset)
        predicted = (; base=fetch_track(scratch, "model-$seed"))
        for cycle in 1:BLOCKS
            start = (cycle - 1) * SAMPLES + 1
            function arm(camera, name, times, width)
                anchor(label) = seed == first(TEST) && cycle == 1 ?
                    joinpath(scratch, "$label-$name.bin") : nothing
                real = arm_data(s, camera, pupils, fields, times, width, anchor("cu"); offset)
                model = arm_data(s, camera, predicted, fields, times, width, anchor("cu-model"); offset)
                return (; real..., estimated=model.A, pred=model.base)
            end
            low = arm(s.llowfs, :low, start:start+39, 4)
            f = arm(s.scc, :f, start:start+19, 20)
            u = arm(s.unfringed, :u, start+20:start+39, 20)
            pair(name) = vcat(f[name], u[name])
            scc = (; A=f.A - u.A, estimated=f.estimated - u.estimated,
                base=pair(:base), fixed=pair(:fixed), drift=pair(:drift), pred=pair(:pred))
            publish(joinpath(scratch, "cycle-$seed-$cycle.bin"), (; low, scc))
            println("cycle ", seed, " ", cycle)
            flush(stdout)
            GC.gc()
        end
    end
end

function test_anchors(reg, caldir, scratch, label)
    fields = directions(reg, caldir, probe_ids)
    s = reg.s
    seed = first(TEST)
    pupils = inputs(fetch_track(scratch, seed)[1:21], fields)
    predicted = (; base=fetch_track(scratch, "model-$seed")[1:21])
    for (name, camera, t) in ((:low, s.llowfs, 1), (:f, s.scc, 1), (:u, s.unfringed, 21))
        for (id, tracks) in ((label, pupils), ("$label-model", predicted))
            sample = camera_samples(s, camera, tracks, fields, t)
            publish(joinpath(scratch, "$id-$name.bin"), sample)
            println("anchor ", id, " ", name)
            flush(stdout)
        end
    end
end
