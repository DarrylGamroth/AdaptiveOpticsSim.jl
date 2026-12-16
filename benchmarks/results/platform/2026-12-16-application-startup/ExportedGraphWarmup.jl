module ExportedGraphWarmup

using AdaptiveOpticsSim, AdaptiveOpticsSimPipeWireHIL, PipeWireAORTC, Proper, AMDGPU
using AdaptiveOpticsSim.AlgorithmGraphs, AdaptiveOpticsSim.Backends
using FITSIO, LinearAlgebra, Serialization, TOML

const IC = PipeWireAORTC.InstrumentConfiguration
const compiled = Base.generating_output()

function __init__()
    Base.generating_output() || println("warmup_loaded_ns,", time_ns())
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

# Julia knows which abstract argument slots are deliberate @nospecialize
# bindings and which belong to incomplete inference results.
function collect_signatures!(signatures, candidates)
    for method in candidates, instance in Base.specializations(method)
        isdefined(instance, :cache) || continue
        signature = instance.specTypes
        signature isa DataType || continue
        Base.isprecompilable(signature) && push!(signatures, signature)
    end
    return signatures
end

# Limit discovery to the preparation and capture boundaries reached during
# this qualification. Their concrete array and owner types depend on binding.
function graph_signatures()
    core = AlgorithmGraphs.GraphCore
    trains = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimProperExt)
    sensors = AdaptiveOpticsSim.WavefrontSensors
    acquire = AdaptiveOpticsSim.Detectors.prepare_detector_acquisition
    signatures = Set{DataType}()
    for f in (core._prepare_exact_nodes, core._prepare_exact_node,
            Backends._capture_prepared_device_graph, trains._propagate_train_field!,
            AdaptiveOpticsSim.Optics._prepare_optical_train, trains._resample_mask,
            trains._prepare_grid_interpolation, trains._prepare_train_capture!,
            sensors._prepare_pyramid_modulation, sensors._prepare_pyramid_modulation_batch,
            AdaptiveOpticsSim.Atmospheres._advance_by_with_rng!, acquire)
        collect_signatures!(signatures, methods(f))
    end
    # Keyword wrappers carry the bound train plan and the whole_train policy.
    for f in (trains._prepare_optical_train, trains._prepare_runtime_opd_train, acquire)
        collect_signatures!(signatures, methods(Core.kwcall, (NamedTuple, typeof(f), Vararg)))
    end
    return signatures
end

function compile_qualified(system, policy, previous)
    core = AlgorithmGraphs.GraphCore
    owners = map(node -> node.owner, values(system.graph.nodes))
    signatures = setdiff!(graph_signatures(), previous)
    push!(signatures, Tuple{typeof(Core.kwcall), typeof(policy),
        typeof(prepare_algorithm_graph), typeof(system.definition)})
    push!(signatures, Tuple{typeof(foreach), typeof(core.enqueue_captured_graph_node!),
        typeof(owners)})
    for signature in signatures
        parameters = signature.parameters
        callee = first(parameters) === typeof(Core.kwcall) ? parameters[3] : first(parameters)
        println("signature,", nameof(callee))
    end

    # Only type signatures cross into the cache builder. Keep the temporary
    # Julia serialization private to this install and this Julia executable.
    mktempdir() do directory
        file = joinpath(directory, "signatures")
        serialize(file, collect(signatures))
        withenv("AOS_QUALIFICATION_SIGNATURES" => file) do
            qualified = Base.require(Main, :QualifiedGraphWarmup)
            qualified.compiled || error("Julia did not build the qualified cache")
        end
    end
    println("signature_count,", length(signatures))
    return nothing
end

# GraphStartup runs this independently, even when the cache already exists.
function qualify(args)
    path, selection, mode = args
    BLAS.set_num_threads(1)
    Backends.set_fft_provider_threads!(1)
    AMDGPU.allowscalar(false)
    target = Backends.compute_device(AMDGPU.zeros(Float32, 1))
    policy = (; target, execution=CapturedGraphExecution())
    model = resolve(path, selection)
    previous = mode == "qualified" ? graph_signatures() : nothing
    system = IC.prepare_system(model; policy...)
    graph = system.graph
    @assert captured_graph_node_count(graph) == length(graph.nodes) > 0
    step_graph!(graph)
    reset_graph!(graph)
    AMDGPU.synchronize()
    @assert !any(k -> k.name in ("CUDA", "CUDACore"), keys(Base.loaded_modules))
    if mode == "qualified"
        println("signature_start_ns,", time_ns())
        compile_qualified(system, policy, previous)
        println("signature_end_ns,", time_ns())
    end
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
