# Check the linearity and reuse assumptions on the actual exported plans.
using YAML, Test

function inspect_plan(io, root, profile)
    document = YAML.load_file(joinpath(root, "optics/generated", profile, "sky.yaml"))
    paths = document["propagations"]
    anchors = document["wavelengths"]
    for path in paths
        prefix = path["prefix"]
        mirror(op) = op["kind"] == "live_screen" && op["input"] == "dm_opd"
        index = only(findall(mirror, prefix))
        @test prefix[index]["lam"] == anchors[path["anchor_index"]+1]
        @test only(findall(op -> op["kind"] == "normalize", prefix)) < index
        for suffix in (prefix[index+1:end], path["closed"], path["only"])
            @test all(op -> op["kind"] ∉ ("normalize", "live_screen"), suffix)
        end
    end
    function fingerprint(path)
        prefix = path["prefix"]
        i = only(findall(op -> get(op, "input", "") == "dm_opd", prefix))
        return (path["entrance"], prefix[1:i])
    end
    n = length(unique(fingerprint, paths))
    @test n == length(anchors)
    row = (profile, length(paths), n, length(document["fast_paths"]),
        length(document["channels"]), document["grid"], document["image_size"])
    println(io, join(row, ','))
end

open(ARGS[2], "w") do io
    println(io, "model,paths,distinct_dm_prefixes,fast_paths,channels,grid,image")
    for profile in ("fitted", "fitted-no-ghosts")
        inspect_plan(io, ARGS[1], profile)
    end
end
