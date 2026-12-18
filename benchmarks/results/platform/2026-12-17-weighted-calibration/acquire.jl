const SEEDS = (75, 76)
const CYCLES = 10
const SAMPLES = 40

function collect_skies(reg, root, target, execution, scratch, folder)
    ctrl = controller(root)
    for seed in SEEDS
        frames = fast_track(root, reg, ctrl, target, execution, seed,
            CYCLES * SAMPLES, folder)
        path = joinpath(scratch, "frames-$seed.bin")
        serialize(path * ".tmp", frames)
        mv(path * ".tmp", path)
        println("sky ", seed)
        flush(stdout)
        GC.gc()
    end
    check_tracks(scratch, folder, reg.support, SEEDS)
end

# The two experiments share the same unperturbed atmosphere and measured
# sensitivity. Neither injection contributes to the calibration probes.
function inputs(frames, fields; offset=0)
    function add(t, modes)
        a = collect(signal((offset + t - 0.5) * period_s))
        δ = fields[:, modes] * a[modes]
        return Float32.(frames[t] .+ reshape(δ, size(frames[t])))
    end
    return (; base=frames, fixed=[add(t, 1:2:3) for t in eachindex(frames)],
        drift=[add(t, 2:2:4) for t in eachindex(frames)])
end

function camera_samples(s, camera, pupils, fields, t)
    images = map(track -> frame(s, camera, track[t]), pupils)
    D = stack(direction -> response(s, camera, pupils.base[t], direction),
        eachcol(fields))
    return (; images, D)
end

# Retain only integrated images and the response to DC, sine and cosine.
function arm_data(s, camera, pupils, fields, times, width, anchor; offset=0)
    samples = [camera_samples(s, camera, pupils, fields, t) for t in times]
    if !isnothing(anchor)
        serialize(anchor, first(samples))
    end
    D = stack(x -> x.D, samples)
    A = design_block(D, times .+ offset, width, 0)
    function integrate(name)
        images = [sample.images[name] for sample in samples]
        return [average_image(chunk) for chunk in Iterators.partition(images, width)]
    end
    images = NamedTuple{keys(pupils)}(map(integrate, keys(pupils)))
    return (; A, images...)
end

function observe_cycles(reg, caldir, scratch)
    fields = directions(reg, caldir, probe_ids)
    s = reg.s
    for seed in SEEDS
        pupils = inputs(fetch_track(scratch, seed), fields)
        for cycle in 1:CYCLES
            start = (cycle - 1) * SAMPLES + 1
            anchor(arm) = seed == first(SEEDS) && cycle == 1 ?
                joinpath(scratch, "cu-$arm.bin") : nothing
            low = arm_data(s, s.llowfs, pupils, fields, start:start+39, 4, anchor(:low))
            f = arm_data(s, s.scc, pupils, fields, start:start+19, 20, anchor(:f))
            u = arm_data(s, s.unfringed, pupils, fields, start+20:start+39, 20, anchor(:u))
            pair(name) = vcat(f[name], u[name])
            scc = (; A=f.A - u.A, base=pair(:base), fixed=pair(:fixed), drift=pair(:drift))
            path = joinpath(scratch, "cycle-$seed-$cycle.bin")
            serialize(path * ".tmp", (; low, scc))
            mv(path * ".tmp", path)
            println("cycle ", seed, " ", cycle)
            flush(stdout)
            GC.gc()
        end
    end
end

function observe_anchors(reg, caldir, scratch, label)
    fields = directions(reg, caldir, probe_ids)
    s = reg.s
    frames = fetch_track(scratch, first(SEEDS))
    pupils = inputs(frames[1:21], fields)
    for (arm, camera, t) in ((:low, s.llowfs, 1), (:f, s.scc, 1), (:u, s.unfringed, 21))
        sample = camera_samples(s, camera, pupils, fields, t)
        serialize(joinpath(scratch, "$label-$arm.bin"), sample)
        println("anchor ", label, " ", arm)
        flush(stdout)
    end
end
