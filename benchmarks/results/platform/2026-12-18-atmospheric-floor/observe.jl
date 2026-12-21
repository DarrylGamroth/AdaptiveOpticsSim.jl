const FLOOR_SEEDS = (89, 90, 91, 92)
const ROTATIONS = 2
const SLOT = 80                # 40 ms at the 2 kHz upstream clock
const ARMS = (:low, :f, :u)
const SIDES = (:zero, :plus, :minus)
const NTILES = ROTATIONS * length(probe_ids)

function floor_tracks(reg, root, target, execution, scratch, folder)
    ctrl = controller(root)
    for seed in FLOOR_SEEDS
        frames = fast_track(root, reg, ctrl, target, execution, seed, NTILES * SLOT, folder)
        publish(joinpath(scratch, "frames-$seed.bin"), frames)
        println("track ", seed)
        flush(stdout)
        GC.gc()
    end
    check_tracks(scratch, folder, reg.support, FLOOR_SEEDS)
end

# Probe-free images provide an independent ordinary intensity estimator.
function floor_calibration(reg, caldir, scratch, folder)
    (; fields, maps) = probe_maps(reg, caldir)
    s = reg.s
    calibrate_probes(s, fields, maps, scratch, folder)
    base = map(ARMS) do arm
        camera = camera_for(s, arm)
        image = frame(s, camera, s.flat)
        J = stack(d -> response(s, camera, s.flat, d), eachcol(fields))
        (; image, J)
    end
    publish(joinpath(scratch, "base.bin"), NamedTuple{ARMS}(base))
end

function wait_for(path)
    isfile(path) || timedwait(() -> isfile(path), 3600; pollint=1) == :ok ||
        error("missing $path")
    return deserialize(path)
end

function render_arm(s, arm, pupil, pair)
    camera = camera_for(s, arm)
    expose(δ) = frame(s, camera, Float32.(pupil .+ δ))
    return (; zero=frame(s, camera, pupil), plus=expose(pair.plus), minus=expose(pair.minus))
end

function render_slot(s, frames, maps, tile)
    times = (tile-1)*SLOT+1:tile*SLOT
    pair = maps[mod1(tile, length(maps))]
    data = map(ARMS) do arm
        samples = [render_arm(s, arm, frames[t], pair) for t in times]
        columns(side) = stack(x -> pixels(x[side]), samples)
        NamedTuple{SIDES}(map(columns, SIDES))
    end
    return NamedTuple{ARMS}(data)
end

# Use different frames, probe directions and skies for the native checks.
const ANCHORS = ((89, 1, 2), (90, 2, 19), (91, 7, 40), (92, 8, 76))

function native_floor(reg, caldir, scratch, label)
    maps = probe_maps(reg, caldir).maps
    for (seed, tile, k) in ANCHORS
        pupil = fetch_track(scratch, seed)[(tile-1)*SLOT+k]
        pair = maps[mod1(tile, length(maps))]
        for arm in ARMS
            sample = render_arm(reg.s, arm, pupil, pair)
            publish(joinpath(scratch, "$label-$seed-$arm.bin"), map(pixels, sample))
        end
        println("native ", seed)
        flush(stdout)
    end
end

function save_anchors(data, seed, tile, scratch)
    for (sky, slot, k) in ANCHORS
        (sky, slot) == (seed, tile) || continue
        for arm in ARMS
            sample = map(images -> images[:, k], data[arm])
            publish(joinpath(scratch, "cu-$seed-$arm.bin"), sample)
        end
    end
end
