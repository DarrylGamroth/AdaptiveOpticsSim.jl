using PipeWireAORTC, TOML

const Startup = PipeWireAORTC.GraphStartup

# Supply the owner interface used by the registered RTC installer. An AOS
# simulation has a definition and graph selection instead of controller flags.
struct SimulationOwner
    arguments::Vector{String}
end
Startup.owner_arguments(owner::SimulationOwner) = owner.arguments
function Base.getindex(::SimulationOwner, key::String)
    key == "role" && return "simulation"
    key == "argv" && return ["julia", "--threads=1", "-e"]
    throw(KeyError(key))
end

function stage(root, name)
    source = mkpath(joinpath(root, name, "src"))
    cp(joinpath(@__DIR__, name * ".jl"), joinpath(source, name * ".jl"))
    return source
end

function install(directory, definition, selection, mode="host")
    mode in ("host", "qualified") || error("expected host or qualified")
    ispath(directory) && error("use a fresh private staging directory")
    owner = SimulationOwner([realpath(definition), selection, mode])
    root = joinpath(directory, Startup.DIRECTORY, owner["role"])
    source = stage(root, "ExportedGraphWarmup")
    mode == "qualified" && stage(root, "QualifiedGraphWarmup")
    open(joinpath(source, "selection.toml"), "w") do io
        TOML.print(io, Dict("path" => first(owner.arguments), "selection" => selection,
            "mode" => mode))
    end
    println("workload,", Startup.workload_directory(directory, owner))
    julia = joinpath(Sys.BINDIR, Base.julia_exename())
    start = time_ns()
    println("install_start_ns,", start)
    Startup.precompile!(julia, directory, dirname(Base.active_project()), [owner])
    println("install_ms,", (time_ns() - start) / 1e6)
    println("depot_bytes,", sum(filesize(joinpath(d, f))
        for (d, _, files) in walkdir(Startup.cache_depot(root)) for f in files))
end

install(ARGS...)
