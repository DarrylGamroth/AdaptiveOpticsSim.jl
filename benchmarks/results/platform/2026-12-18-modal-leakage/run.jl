# Run the primary device first, then CPU against the same optical inputs.
include("setup.jl")
include("split.jl")
include("acquire.jl")
include("project.jl")
include("averaging.jl")
include("summarize.jl")

source = backend == "cpu" ? get(ENV, "CAL2_SOURCE", "amd") : backend
if backend != "cpu"
    floor_tracks(reg, root, target, execution, scratch, folder)
end
replay(reg, caldir, scratch, backend)
check_injection(reg, caldir, scratch, folder, backend, source)
project_replays(device, backend, source, scratch, folder)
if backend != "cpu"
    compare_averaging(device, backend, reg, caldir, scratch, folder)
else
    check_pupils(scratch, folder, source)
    verify_triplets(scratch, folder, source)
    compare_projections(folder, source)
    window_scores(folder, joinpath(@__DIR__, "../2026-12-18-atmospheric-floor"))
    summarize(folder)
end
