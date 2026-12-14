# Offline plant graphs. Keep all substitutions in the benchmark process.
include("../fourier_pixels/run.jl")
include("../../../test/instrument_replay.jl")

struct CandidateNode{Variant,Node} end

struct CandidateReplay{Owner,F}
    owner::Owner
    submit!::F
end

AG.graph_node_ports(::Type{CandidateNode{D,N}}, config) where {D,N} =
    AG.graph_node_ports(N, config)

function AG.prepare_graph_node(::Type{CandidateNode{D,N}}, config, props,
        inputs::NamedTuple, outputs::NamedTuple,
        parameters::NamedTuple, target) where {D,N}
    owner = AG.prepare_graph_node(N, config, props, inputs, outputs, parameters, target)
    return CandidateReplay(owner, prepare_candidate(D, owner, target))
end

function prepare_candidate(factory, owner, target)
    p = owner.prepared
    @assert p.plan.pixel_integration isa SH.ShackHartmannFourierIntegration
    return with_fft(p, factory(detector_arguments(p)...))
end

AG.graph_node_capture_capability(r::CandidateReplay) = AG.graph_node_capture_capability(r.owner)
AG.enqueue_captured_graph_node!(r::CandidateReplay) = r.submit!()
AG.reset_graph_node!(r::CandidateReplay) = AG.reset_graph_node!(r.owner)

uses_fourier(node) = AG._node_type(node) <: AG.ShackHartmannRateNode{Float32} &&
    node.config.detector_sampling === :fourier

function substitute(definition, variant, eligible=uses_fourier)
    nodes = map(definition.nodes) do node
        eligible(node) || return node
        replacement = CandidateNode{variant,AG._node_type(node)}
        algorithm_node(AG._node_name(node), replacement, node.config; node.props)
    end
    return algorithm_graph(nodes; definition.name, definition.inputs, definition.outputs,
        definition.links, definition.delayed_links, definition.parameters)
end

function runner(graph)
    @assert captured_graph_node_count(graph) == length(graph.nodes)
    nodes = C.nodes(graph.execution.captured.graph)
    kernels = count(n -> C.nodetype(n) == C.CU_GRAPH_NODE_TYPE_KERNEL, nodes)
    @assert kernels > 0
    return (; graph, kernels, nodes=length(nodes))
end

# step_graph! completes the frame, so these are individual service times.
function record_steps!(times, graph)
    before = C.alloc_stats.alloc_bytes
    host = @allocated for i in eachindex(times)
        start = time_ns()
        step_graph!(graph)
        times[i] = time_ns() - start
    end
    device = C.alloc_stats.alloc_bytes - before
    return (; host, device)
end

function measure_steps!(times, graph)
    (; host, device) = record_steps!(times, graph)
    @assert host == device == 0 (host, device)
    return nothing
end

# Use the same view type for warm-up and measurement. Keep process-wide
# timer allocations in the recorded total.
function sampling_times(graph, steps)
    times = zeros(Int, steps)
    record_steps!(view(times, 1:8), graph)
    bytes = record_steps!(view(times, 1:steps), graph)
    return (; p50=median(times) / 1000, p95=quantile(times, 0.95) / 1000,
        bytes.host, bytes.device)
end

function measure_graphs(label, paths; block=24, rounds=12)
    # Rotate which graph goes first. Each graph advances by the same number
    # of steps, including the warm-up and the allocation counter warm-up.
    samples = map(_ -> zeros(Int, block, rounds), paths)
    for (path, times) in zip(paths, samples)
        for _ in 1:12
            step_graph!(path.graph)
        end
        measure_steps!(view(times, :, 1), path.graph)
    end
    for round in 1:rounds, slot in 1:length(paths)
        i = mod1(slot + round - 1, length(paths))
        measure_steps!(view(samples[i], :, round), paths[i].graph)
    end
    for (name, path) in pairs(paths)
        times = vec(samples[name])
        println(label, " ", name, " graphs=1 aos_nodes=", length(path.graph.nodes),
            " cuda_nodes=", path.nodes, " kernels=", path.kernels,
            " host=0 device=0 p50_us=", median(times) / 1000,
            " p95_us=", quantile(times, 0.95) / 1000, " ns=", times)
    end
    flush(stdout)
end

# Preserve every other node, edge, delay and input. Check the same matched
# CPU screens, mirror commands, detector conversion and reset for each path.
function measure_case(root, name; pupil_resolution=480)
    case = instrument_case(root, name; pupil_resolution)
    target = B.compute_device(CUDA.zeros(Float32, 1))
    cpu = IC.prepare_system(case.model; target=B.HostComputeDevice(),
        execution=StreamGraphExecution()).graph
    execution = CapturedGraphExecution()
    system = IC.prepare_system(case.model; target, execution)
    definition = system.definition
    label = case.revolt ? "$(name)_$(pupil_resolution)" : name
    check_instrument!(cpu, system.graph, case, label)
    baseline = runner(system.graph)
    function candidate(detector, key)
        reset_graph!(cpu)
        graph = prepare_algorithm_graph(substitute(definition, detector); target, execution)
        check_instrument!(cpu, graph, case, "$(label)_$(key)")
        return runner(graph)
    end
    paths = if any(uses_fourier, definition.nodes)
        for node in filter(uses_fourier, definition.nodes)
            p = AG.prepared_graph_node(system.graph, AG._node_name(node)).prepared
            println("FFT stack ", size(p.workspace.fft_stack), " spots ",
                size(p.workspace.sampled_spot_cube))
        end
        (; aos=baseline, tile=candidate(tile_detector, :tile), dx=candidate(dx_detector, :dx))
    else
        (; aos=baseline)
    end
    measure_graphs("replay_$label", paths)
    return nothing
end

function configured_system(root, name)
    directory = joinpath(root, name)
    plant = YAML.load_file(joinpath(directory, "simulation", "configuration.yaml"))["plant"]
    target = B.compute_device(CUDA.zeros(Float32, 1))
    return IC.prepare_system(joinpath(directory, plant["definition"]);
        settings=plant["settings"], simulation_graph=get(plant, "graph", "production"),
        target, execution=CapturedGraphExecution())
end

function measure_configured(root, name)
    system = configured_system(root, name)
    graph = system.graph
    for node in system.definition.nodes
        AG._node_type(node) <: AG.ShackHartmannRateNode || continue
        println("Configured detector sampling ", node.config.detector_sampling)
    end
    step_graph!(graph)
    frame = Array(graph_output(graph, Symbol(system.declaration.document["hil"]["frame_output"])))
    @assert all(isfinite, frame) && any(!iszero, frame)
    measure_graphs("configured_$name", (; aos=runner(graph)))
    return nothing
end

function applications(args)
    root = abspath(first(args))
    CUDA.allowscalar(false)
    BLAS.set_num_threads(1)
    B.set_fft_provider_threads!(1)
    @show VERSION pkgversion(PipeWireAORTC) pkgversion(Proper) pkgversion(CUDA)
    @show pkgversion(MathDx) pkgversion(ct) CUDA.name(CUDA.device())
    @show readchomp(`git -C $root rev-parse HEAD`)
    names = length(args) == 1 ? INSTRUMENTS : args[2:end]
    @testset "Instrument replays" begin
        @testset "Offline graph $name" for name in names
            println("Begin ", name)
            flush(stdout)
            @assert name in INSTRUMENTS
            if name == "cal2"
                @testset "$branch" for branch in ("llowfs", "scc", "scc_unfringed")
                    GC.gc()
                    CUDA.reclaim()
                    measure_graphs("cal2_$branch", (; aos=runner(replay_cal2(root, branch))))
                end
            else
                if name != "gpi2-optical"
                    @testset "Configured plant" begin
                        measure_configured(root, name)
                    end
                end
                resolutions = name == "revolt-classic" ? (240, 480) : (480,)
                @testset "Parity replay" for resolution in resolutions
                    GC.gc()
                    CUDA.reclaim()
                    measure_case(root, name; pupil_resolution=resolution)
                end
            end
            GC.gc()
            CUDA.reclaim()
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    applications(ARGS)
end
