# Average detected intensities, never OPD, over each complete exposure.
function exposure(s, camera, frames, steps)
    image = zeros(Float64, size(graph_output(camera, :intensity)))
    for t in steps
        image .+= frame(s, camera, frames[t])
    end
    return Float32.(image ./ length(steps))
end

function exposures(s, frames)
    length(frames) % 20 == 0 || throw(ArgumentError("incomplete exposure"))
    low = [exposure(s, s.llowfs, frames, t-3:t) for t in 4:4:length(frames)]
    scc = [exposure(s, isodd(i) ? s.scc : s.unfringed, frames, t-19:t)
        for (i, t) in enumerate(20:20:length(frames))]
    return (; low, scc)
end

function acquire_tracks(reg, scratch, label, seeds)
    s = reg.s
    flat = observation(s, s.flat)
    serialize(joinpath(scratch, "flat-$label.bin"), flat)
    for seed in seeds
        path = joinpath(scratch, "frames-$seed.bin")
        timedwait(() -> isfile(path), 1200; pollint=1) == :ok || error("missing $path")
        frames = deserialize(path)
        if label == "cpu"
            # Anchor a complete 2 ms exposure and one sample of each chop
            # state in the slower CPU reference. Replay full tracks separately.
            images = (; low=exposure(s, s.llowfs, frames, 1:4),
                f=frame(s, s.scc, frames[1]), u=frame(s, s.unfringed, frames[21]))
        else
            images = exposures(s, frames)
            if seed in (71, 72)
                reference = (; low=first(images.low), f=frame(s, s.scc, frames[1]),
                    u=frame(s, s.unfringed, frames[21]))
                serialize(joinpath(scratch, "anchor-$label-$seed.bin"), reference)
            end
        end
        prefix = label == "cpu" ? "anchor" : "images"
        serialize(joinpath(scratch, "$prefix-$label-$seed.bin"), images)
        println("acquired ", label, " ", seed)
        flush(stdout)
    end
end
