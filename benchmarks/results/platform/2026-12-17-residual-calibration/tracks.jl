function fast_track(root, reg, ctrl, target, execution, seed, steps, folder;
        record_residual=(step, residual) -> nothing,
        record_command=(step, w, t, tilt) -> nothing)
    declaration = IC.load_simulation(joinpath(root, "gpi2/generated/simulation.yaml"))
    configured = IC.settings(declaration, Dict("atmosphere" => Dict("rng_seed" => seed)))
    document = IC.graph_document(declaration, configured; simulation_graph="production")
    config(name) = only(node["config"] for node in document["nodes"] if node["name"] == name)
    @assert config("atmosphere")["rng_seed"] == seed
    config("detector")["rng_seed"] = 1000 + seed
    g = IC.prepare_system((; declaration, configured, document); target, execution).graph
    check_capture(execution, g)
    return corrected_frames(g, ctrl, reg.support, mkpath(joinpath(folder, "seed-$seed"));
        warm=128, count=steps, record_residual, record_command)
end

function generate_tracks(root, reg, ctrl, target, execution, folder, scratch, seeds)
    for seed in seeds
        steps = seed in 31:34 ? 160 : 80
        frames = fast_track(root, reg, ctrl, target, execution, seed, steps, folder)
        path = joinpath(scratch, "frames-$seed.bin")
        serialize(path * ".tmp", frames)
        mv(path * ".tmp", path)
        println("track ", seed, " ", length(frames))
        flush(stdout)
        GC.gc()
    end
    check_tracks(scratch, folder, reg.support, seeds)
end

# Piston and values on the unilluminated grid can dominate a raw field
# norm. Check distinctness on the same pupil used for the modal targets.
function check_tracks(scratch, folder, support, seeds)
    length(unique(seeds)) == length(seeds) || error("duplicate seed")
    first_fields = [first(deserialize(joinpath(scratch, "frames-$seed.bin")))
        for seed in seeds]
    pupil = wavefronts(first_fields, support)
    open(joinpath(folder, "distinctness.csv"), "w") do io
        println(io, "seed,other,raw_ratio,pupil_ratio,correlation")
        for i in eachindex(seeds), j in 1:i-1
            x, y = view(pupil, :, i), view(pupil, :, j)
            ratio = norm(x - y) / max(norm(x), norm(y))
            raw = relative(first_fields[i], first_fields[j])
            println(io, join((seeds[i], seeds[j], raw, ratio, cor(x, y)), ','))
            @assert ratio > 0.1
        end
    end
end
