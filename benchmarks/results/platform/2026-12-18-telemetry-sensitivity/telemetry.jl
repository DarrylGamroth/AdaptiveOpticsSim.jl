const TRAIN = (77, 78)
const TEST = (79, 80)
const BLOCKS = 5

function publish(path, data)
    serialize(path * ".tmp", data)
    mv(path * ".tmp", path)
end

function collect_residuals(reg, root, target, execution, scratch, folder)
    ctrl = controller(root)
    for seed in (TRAIN..., TEST...)
        r = fill(NaN32, size(ctrl.K, 1), BLOCKS * SAMPLES)
        record(i, v) = copyto!(view(r, :, i), v)
        frames = fast_track(root, reg, ctrl, target, execution, seed, size(r, 2),
            folder; record_residual=record)
        @assert all(isfinite, r)
        publish(joinpath(scratch, "residual-$seed.bin"), r)
        publish(joinpath(scratch, "frames-$seed.bin"), frames)
        println("track ", seed)
        flush(stdout)
        GC.gc()
    end
    check_tracks(scratch, folder, reg.support, (TRAIN..., TEST...))
end
