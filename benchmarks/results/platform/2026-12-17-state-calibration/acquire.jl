const SKY_SEEDS = (73, 74)
const STARTS = (5, 105, 205, 305)
const LAG = 4

function sky_tracks(reg, root, target, execution, scratch, folder)
    ctrl = controller(root)
    for seed in SKY_SEEDS
        frames = fast_track(root, reg, ctrl, target, execution, seed, last(STARTS)+39, folder)
        path = joinpath(scratch, "frames-$seed.bin")
        serialize(path * ".tmp", frames)
        mv(path * ".tmp", path)
        println("sky ", seed)
        flush(stdout)
        GC.gc()
    end
    check_tracks(scratch, folder, reg.support, SKY_SEEDS)
end

# For a 1 nm push-pull separation, the image difference is the
# derivative per nm. Never inject the signal into the sensitivity probes.
function response(s, camera, pupil, direction)
    δ = reshape(direction, size(pupil))
    sample(h) = frame(s, camera, Float32.(pupil .+ h .* δ))
    return pixels(sample(0.5) - sample(-0.5))
end

function camera_block(s, camera, frames, shifted, fields, times)
    derivatives = zeros(Float32, length(graph_output(camera, :intensity)), 4,
        length(times) + LAG)
    for (k, t) in enumerate(first(times)-LAG:last(times)), j in axes(fields, 2)
        derivatives[:, j, k] = response(s, camera, frames[t], view(fields, :, j))
    end
    base = [frame(s, camera, frames[t]) for t in times]
    signal = [frame(s, camera, shifted[t]) for t in times]
    return (; derivatives, base, signal, times)
end

block_path(scratch, seed, start, arm) = joinpath(scratch, "$seed-$start-$arm.bin")

function record_blocks(reg, caldir, scratch)
    fields = directions(reg, caldir, probe_ids)
    s = reg.s
    serialize(joinpath(scratch, "nominal.bin"), observation(s, s.flat))
    for seed in SKY_SEEDS
        frames = fetch_track(scratch, seed)
        shifted, _ = inject(frames, fields)
        for start in STARTS
            for (arm, camera, times) in ((:low, s.llowfs, start:start+39),
                    (:f, s.scc, start:start+19), (:u, s.unfringed, start+20:start+39))
                data = camera_block(s, camera, frames, shifted, fields, times)
                serialize(block_path(scratch, seed, start, arm), data)
                println("recorded ", seed, " ", start, " ", arm)
                flush(stdout)
            end
            GC.gc()
        end
    end
end

# Independent native samples of both arms and a central derivative on
# every camera. Reuse the exact CPU and GPU graph input orientation.
function native_inputs(reg, caldir, scratch, label)
    fields = directions(reg, caldir, probe_ids)
    frames = fetch_track(scratch, first(SKY_SEEDS))
    shifted, _ = inject(frames, fields)
    s = reg.s
    start = first(STARTS)
    for (arm, camera, t, j) in ((:low, s.llowfs, start, 1), (:f, s.scc, start, 3),
            (:u, s.unfringed, start+20, 3))
        base = frame(s, camera, frames[t])
        signal = frame(s, camera, shifted[t])
        derivative = response(s, camera, frames[t], view(fields, :, j))
        serialize(joinpath(scratch, "$label-$arm.bin"), (; base, signal, derivative, j))
        println("native ", label, " ", arm)
        flush(stdout)
    end
end
