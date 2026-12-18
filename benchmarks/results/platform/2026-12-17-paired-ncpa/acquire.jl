function anchor(s, frames, low=exposure(s, s.llowfs, frames, 1:4))
    f = frame(s, s.scc, frames[1])
    u = frame(s, s.unfringed, frames[21])
    return (; low, f, u)
end

function paired_tracks(reg, caldir, scratch, label)
    fields = directions(reg, caldir, probe_ids)
    for seed in test_tracks
        frames = fetch_track(scratch, seed)
        if label != "cu"
            resize!(frames, 40)
        end
        shifted, a = inject(frames, fields)
        s = reg.s
        if label == "cpu"
            ref = (; base=anchor(s, frames), shifted=anchor(s, shifted))
        else
            base = exposures(s, frames)
            println("baseline ", label, " ", seed)
            flush(stdout)
            pair = (; base, shifted=exposures(s, shifted), a)
            serialize(joinpath(scratch, "paired-$label-$seed.bin"), pair)
            ref = (; base=anchor(s, frames, first(base.low)),
                shifted=anchor(s, shifted, first(pair.shifted.low)))
        end
        serialize(joinpath(scratch, "ref-$label-$seed.bin"), ref)
        println("paired ", label, " ", seed)
        flush(stdout)
        GC.gc()
    end
end
