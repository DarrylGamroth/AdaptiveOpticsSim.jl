using TOML

# A cache miss loads source in a newer world under --compiled-modules=existing.
function require_cache(name, description)
    workload = Base.require(Main, name)
    Base.invokelatest(getproperty, workload, :compiled) ||
        error("missing or stale $description cache")
end

# Match GraphStartup.configure_owner! for a simulation entry point.
function load_warmup(root, definition, selection)
    pushfirst!(LOAD_PATH, root)
    push!(DEPOT_PATH, joinpath(root, "depot"))
    try
        require_cache(:ExportedGraphWarmup, "application")
        spec = TOML.parsefile(joinpath(root, "ExportedGraphWarmup", "src", "selection.toml"))
        spec["path"] == realpath(definition) && spec["selection"] == selection ||
            error("application cache does not match the requested graph")
        if get(spec, "mode", "host") == "qualified"
            require_cache(:QualifiedGraphWarmup, "qualified graph")
            println("qualified_cache,loaded")
        end
    finally
        pop!(DEPOT_PATH)
        popfirst!(LOAD_PATH)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    root = popfirst!(ARGS)
    start = time_ns()
    load_warmup(root, ARGS[3], ARGS[4])
    println("warmup_ms,", (time_ns() - start) / 1e6)
    include(joinpath(@__DIR__, "..", "2026-12-15-radeon-memory", "configuration_graph.jl"))
end
