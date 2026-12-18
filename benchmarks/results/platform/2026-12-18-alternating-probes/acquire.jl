camera_for(s, arm) = arm == :low ? s.llowfs : arm == :f ? s.scc : s.unfringed
anchor_time(arm) = arm == :low ? 9 : arm == :f ? 161 : 261

function probe_sample(s, pupils, maps, t, branch)
    spec = schedule(branch, t)
    camera = camera_for(s, spec.arm)
    return map(maps[spec.mode]) do δ
        map(track -> frame(s, camera, Float32.(track[t] .+ δ)), pupils)
    end
end

function native_probes(reg, caldir, scratch, label)
    (; fields, maps) = probe_maps(reg, caldir)
    pupils = inputs(fetch_track(scratch, first(SKIES)), fields)
    for arm in (:low, :f, :u)
        branch = arm == :low ? :low : :scc
        sample = probe_sample(reg.s, pupils, maps, anchor_time(arm), branch)
        publish(joinpath(scratch, "$label-$arm.bin"), sample)
        println("anchor ", arm)
        flush(stdout)
    end
end

function calibrate_probes(s, fields, maps, scratch, folder)
    offset = reshape(0.1 .* (fields[:, 1] - fields[:, 3]), size(s.flat))
    open(joinpath(folder, "flat.csv"), "w") do io
        println(io, "arm,mode,secant_relative_error")
        function calibrate_arm(arm)
            camera = camera_for(s, arm)
            return map(eachindex(maps)) do j
                pair = map(maps[j]) do δ
                    pupil = Float32.(s.flat .+ δ)
                    image = frame(s, camera, pupil)
                    J = stack(d -> response(s, camera, pupil, d), eachcol(fields))
                    fixed = frame(s, camera, Float32.(pupil .+ offset))
                    (; image, J, fixed)
                end
                small = response(s, camera, s.flat, fields[:, j])
                secant = pixels(pair.plus.image - pair.minus.image) ./ (2PROBE_NM)
                println(io, join((arm, probe_ids[j], relative(secant, small)), ','))
                pair
            end
        end
        data = (; low=calibrate_arm(:low), f=calibrate_arm(:f), u=calibrate_arm(:u))
        publish(joinpath(scratch, "calibration.bin"), data)
    end
end

function collect_probes(reg, caldir, scratch, folder)
    (; fields, maps) = probe_maps(reg, caldir)
    calibrate_probes(reg.s, fields, maps, scratch, folder)
    for seed in SKIES
        pupils = inputs(fetch_track(scratch, seed), fields)
        for block in 1:PAIRS
            function integrate(branch)
                width = branch == :low ? 4 : 20
                steps = (block-1)*STEPS+1:block*STEPS
                return map(Iterators.partition(steps, width)) do times
                    samples = [probe_sample(reg.s, pupils, maps, t, branch) for t in times]
                    arm = schedule(branch, first(times)).arm
                    if seed == first(SKIES) && first(times) == anchor_time(arm)
                        publish(joinpath(scratch, "cu-$arm.bin"), first(samples))
                    end
                    function exposure(side)
                        images(name) = average_image([x[side][name] for x in samples])
                        return (; base=images(:base), fixed=images(:fixed), drift=images(:drift))
                    end
                    (; plus=exposure(:plus), minus=exposure(:minus))
                end
            end
            cycle = (; low=integrate(:low), scc=integrate(:scc))
            publish(joinpath(scratch, "cycle-$seed-$block.bin"), cycle)
            println("cycle ", seed, " ", block)
            flush(stdout)
            GC.gc()
        end
    end
end
