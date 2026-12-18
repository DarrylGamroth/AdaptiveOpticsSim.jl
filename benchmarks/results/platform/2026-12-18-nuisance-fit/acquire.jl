const TEST_SKIES = (93, 94, 95, 96)

function test_tracks!(reg, root, target, execution, scratch, folder)
    ctrl = controller(root)
    for seed in TEST_SKIES
        frames = fast_track(root, reg, ctrl, target, execution, seed,
            ROTATIONS * WINDOW, folder)
        publish(joinpath(scratch, "frames-$seed.bin"), frames)
        println("track ", seed)
        flush(stdout)
        GC.gc()
    end
    check_tracks(scratch, folder, reg.support, TEST_SKIES)
end

# Sample the same instant in every arm, keeping the absolute clock
# across the two windows so the 5 Hz phase never restarts.
sample_step(r, k) = (r-1) * WINDOW + sample_indices(WINDOW, STRATA)[k]

function injection(t, which)
    a, b, c, d = signal((t - 0.5) * period_s)
    which == :base && return zeros(4)
    which == :fixed && return [a, 0.0, c, 0.0]
    which == :drift && return [0.0, b, 0.0, d]
    throw(ArgumentError("unknown injection"))
end

function is_anchor(seed, r, k)
    index = seed - first(TEST_SKIES)
    return r == 1 + index % 2 && k == 1 + 4index + 2(index % 2)
end

function acquire_cases(reg, fields, pupil, t)
    function render(which)
        which == :base && return observation(reg.s, pupil)
        offset = reshape(fields * injection(t, which), size(pupil))
        return observation(reg.s, Float32.(pupil .+ offset))
    end
    return NamedTuple{CASES}(map(render, CASES))
end

function observe_test(reg, caldir, scratch, label)
    fields = directions(reg, caldir, probe_ids)
    flat = observation(reg.s, reg.s.flat)
    publish(joinpath(scratch, "flat-$label.bin"), flat)
    fixed = acquire_cases(reg, fields, reg.s.flat, 51)
    @assert fixed.base == flat
    publish(joinpath(scratch, "check-$label.bin"), fixed)
    observe_windows(reg, fields, scratch, label)
end

function observe_windows(reg, fields, scratch, label)
    for seed in TEST_SKIES
        track = fetch_track(scratch, seed)
        for r in 1:ROTATIONS, k in 1:STRATA
            label == "amd" || is_anchor(seed, r, k) || continue
            path = shot_path(scratch, label, seed, r, k)
            isfile(path) && continue
            t = sample_step(r, k)
            data = acquire_cases(reg, fields, track[t], t)
            publish(path, data)
            if label != "amd" || k % 4 == 0
                println("observed ", seed, " ", r, " ", k)
                flush(stdout)
            end
        end
        GC.gc()
    end
end
