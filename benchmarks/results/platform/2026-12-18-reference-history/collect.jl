const TRAIN = (81, 82, 83, 84)
const TEST = (85, 86)
const BLOCKS = 5
const LEAD = 8

function publish(path, data)
    serialize(path * ".tmp", data)
    mv(path * ".tmp", path)
end

function record_tracks(reg, root, target, execution, scratch, folder)
    ctrl = controller(root)
    n = LEAD + BLOCKS * SAMPLES
    for seed in (TEST..., TRAIN...)
        r = fill(NaN32, size(ctrl.K, 1), n)
        c = fill(NaN32, size(ctrl.W, 1) + size(ctrl.T, 1) + 2, n)
        record_residual(i, v) = copyto!(view(r, :, i), v)
        record_command(i, w, t, tilt) = copyto!(view(c, :, i), vcat(w, t, tilt))
        frames = fast_track(root, reg, ctrl, target, execution, seed, n, folder;
            record_residual, record_command)
        @assert all(isfinite, r) && all(isfinite, c)
        publish(joinpath(scratch, "history-$seed.bin"), (; r, c))
        publish(joinpath(scratch, "frames-$seed.bin"), frames[LEAD+1:end])
        println("recorded ", seed)
        flush(stdout)
        GC.gc()
    end
    check_tracks(scratch, folder, reg.support, (TRAIN..., TEST...))
end
