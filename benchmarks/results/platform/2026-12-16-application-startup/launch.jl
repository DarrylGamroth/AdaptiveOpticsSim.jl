using TOML

# Match GraphStartup.configure_owner! for a simulation entry point.
function load_warmup(root, definition, selection)
    pushfirst!(LOAD_PATH, root)
    push!(DEPOT_PATH, joinpath(root, "depot"))
    try
        warmup = Base.require(Main, :ExportedGraphWarmup)
        warmup.compiled || error("missing or stale application cache")
        spec = TOML.parsefile(joinpath(root, "ExportedGraphWarmup", "src", "selection.toml"))
        spec["path"] == realpath(definition) && spec["selection"] == selection ||
            error("application cache does not match the requested graph")
    finally
        pop!(DEPOT_PATH)
        popfirst!(LOAD_PATH)
    end
end

root = popfirst!(ARGS)
start = time_ns()
load_warmup(root, ARGS[3], ARGS[4])
println("warmup_ms,", (time_ns() - start) / 1e6)
include(joinpath(@__DIR__, "..", "2026-12-15-radeon-memory", "configuration_graph.jl"))
