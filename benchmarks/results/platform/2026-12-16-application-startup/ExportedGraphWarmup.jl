module ExportedGraphWarmup

using AdaptiveOpticsSim, AdaptiveOpticsSimPipeWireHIL, PipeWireAORTC, Proper, AMDGPU
using AdaptiveOpticsSim.AlgorithmGraphs, AdaptiveOpticsSim.Backends
using FITSIO, LinearAlgebra, TOML

const IC = PipeWireAORTC.InstrumentConfiguration
const compiled = Base.generating_output()

function __init__()
    println("warmup_loaded_ns,", time_ns())
end

function resolve(path, selection)
    declaration = IC.load_simulation(path)
    configured = IC.settings(declaration, NamedTuple())
    document = IC.graph_document(declaration, configured; simulation_graph=selection)
    return (; declaration, configured, document)
end

# Run only during cache construction. Bind host data and exercise the same
# factories as prepare_system without constructing device resources.
function warm(path, selection)
    model = resolve(path, selection)
    (; declaration, configured, document) = model
    optics = Base.get_extension(PipeWireAORTC, :PipeWireAORTCOpticsExt)
    factories = optics.configured_graph_node_types(declaration.directory)
    names = unique(vcat(optics.runtime_binding_names(document),
        optics.configuration_binding_names(document, factories)))
    bindings = optics.prepare_bindings(declaration, configured, names)
    definition = load_algorithm_graph(document; bindings, node_types=factories)
    AlgorithmGraphs.GraphCore._admitted_graph_nodes(definition)

    target = Backends.AcceleratorComputeDevice(Backends.AMDGPUBackend(), 1)
    policy = (; target, execution=CapturedGraphExecution())
    precompile(Core.kwcall, (typeof(policy), typeof(IC.prepare_system), typeof(model))) ||
        error("could not precompile simulation preparation")
    return nothing
end

# GraphStartup runs this independently, even when the cache already exists.
function qualify(args)
    path, selection = args
    BLAS.set_num_threads(1)
    Backends.set_fft_provider_threads!(1)
    AMDGPU.allowscalar(false)
    target = Backends.compute_device(AMDGPU.zeros(Float32, 1))
    system = IC.prepare_system(resolve(path, selection); target, execution=CapturedGraphExecution())
    graph = system.graph
    @assert captured_graph_node_count(graph) == length(graph.nodes) > 0
    step_graph!(graph)
    reset_graph!(graph)
    AMDGPU.synchronize()
    @assert !any(k -> k.name in ("CUDA", "CUDACore"), keys(Base.loaded_modules))
    return nothing
end

if compiled
    # GraphStartup uses an implicit package environment. PrecompileTools
    # is a transitive dependency in the resolved environment.
    const PrecompileTools = Base.require(Base.PkgId(
        Base.UUID("aea7be01-6a6a-4083-8856-8a6e6704d82a"), "PrecompileTools"))
    function workload()
        spec = joinpath(@__DIR__, "selection.toml")
        Base.include_dependency(spec; track_content=true)
        inputs = TOML.parsefile(spec)
        for file in (Base.active_project(), joinpath(dirname(Base.active_project()),
                "Manifest.toml"), inputs["path"])
            Base.include_dependency(file; track_content=true)
        end
        warm(inputs["path"], inputs["selection"])
    end
    @eval PrecompileTools.@compile_workload workload()
end

end
