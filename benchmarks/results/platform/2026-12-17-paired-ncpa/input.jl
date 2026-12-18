const probe_ids = (1, 2, 29, 30)
const calibration_tracks = (31, 32, 33, 34)
const test_tracks = (72, 71)
const period_s = 0.0005
const frequency_hz = 5.0

function make_tracks(root, reg, scratch, folder, target, execution)
    ctrl = controller(root)
    seeds = (test_tracks..., calibration_tracks...)
    for seed in seeds
        steps = seed in test_tracks ? 320 : 40
        frames = fast_track(root, reg, ctrl, target, execution, seed, steps, folder)
        path = joinpath(scratch, "frames-$seed.bin")
        serialize(path * ".tmp", frames)
        mv(path * ".tmp", path)
        println("track ", seed, " ", steps)
        flush(stdout)
        GC.gc()
    end
    check_tracks(scratch, folder, reg.support, seeds)
end

# Columns are the same physical pupil directions used by the original
# push-pull calibration. They enter only the downstream path.
function directions(reg, caldir, indices)
    cmds = read_image(joinpath(caldir, "commands.fits"))
    fields = map(indices) do j
        opd = reg.s.response.surface(1f-8 .* cmds[:, j]) - reg.s.flat
        shape = Float64.(opd) ./ 10
        @assert isapprox(std(shape[reg.support]; corrected=false), 1e-9; rtol=1e-4)
        shape
    end
    return reduce(hcat, vec.(fields))
end

function signal(t, frequency=frequency_hz)
    phase = 2π * frequency * t
    return (0.10, -0.10 * sin(phase), -0.10, 0.10 * cos(phase))
end

function inject(frames, fields; dt=period_s)
    # Use the midpoint of each GPI2 sample. Accumulate OPD in metres in
    # Float64 before storing it at the native Float32 graph boundary.
    a = stack(collect(signal((t - 0.5) * dt)) for t in eachindex(frames))
    shifted = map(eachindex(frames)) do t
        opd = reshape(fields * view(a, :, t), size(frames[t]))
        Float32.(frames[t] .+ opd)
    end
    return shifted, a
end

function fetch_track(scratch, seed)
    file = joinpath(scratch, "frames-$seed.bin")
    timedwait(() -> isfile(file), 1800; pollint=2) == :ok || error("missing $file")
    return deserialize(file)
end
