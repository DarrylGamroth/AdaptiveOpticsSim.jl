include("graph.jl")
include("../../../../test/instruments/screens.jl")
using Statistics

const OpticalTrains = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimProperExt)

build(definition, source) = prepare_algorithm_graph(definition; target, execution, reuse=source)

function trial(iteration, definition, source, products, reference)
    label = isnothing(source) ? "fresh" : "shared"
    g = measure(iteration, label, build, definition, source)
    check_graph(g)
    for pass in 1:2
        pass == 2 && reset_graph!(g)
        step_graph!(g)
        for (key, expected) in zip(products, reference)
            @assert Array(graph_output(g, key)) == expected
        end
    end
    return nothing
end

function replay!(times, graph)
    for i in eachindex(times)
        t0 = time_ns()
        step_graph!(graph)
        times[i] = (time_ns() - t0) / 1e6
    end
end

function replay_stats(graph)
    times = zeros(64)
    replay!(times, graph)
    device = copy(AMDGPU.alloc_stats)
    bytes = @allocated replay!(times, graph)
    delta = copy(AMDGPU.alloc_stats) - device
    println("replay,", median(times), ",", bytes, ",", delta.alloc_bytes)
end

function check_cpu(model, graph, key, products, reference)
    host = IC.prepare_system(model; target=Backends.HostComputeDevice(),
        execution=StreamGraphExecution()).graph
    reset_graph!(graph)
    if hasproperty(graph.nodes, :atmosphere)
        # Keep the timed first frame as the reference. Transfer only the
        # initial phases to the CPU, after every timed measurement.
        screens = instrument_screens(graph)
        println("matching_initial_screens,", instrument_screens(host) == screens)
        stage_screens!(host, screens)
        @assert instrument_screens(host) == screens
    end
    step_graph!(host)
    step_graph!(graph)
    field(g) = OpticalTrains._scalar_train(AlgorithmGraphs.prepared_graph_node(g, key)).workspace.wavefront.field
    expected = ComplexF64.(field(host))
    error = norm(ComplexF64.(Array(field(graph))) - expected) / norm(expected)
    println("field,", error)
    valid = error < 5e-4
    for (name, image) in zip(products, reference)
        cpu = Float64.(graph_output(host, name))
        @assert image == Array(graph_output(graph, name))
        relative = norm(image - cpu) / norm(cpu)
        flux = abs(sum(Float64, image) / sum(cpu) - 1)
        println("image,", name, ",", relative, ",", flux, ",", sum(Float64, image))
        valid &= relative < 5e-4 && flux < 5e-5
    end
    @assert valid
end

function compare_builds(path, name, key, products)
    model = measure(1, "declaration", declaration_for, path, name)
    system = measure(1, "system", build_system, model)
    graph = system.graph
    println("captured,", check_graph(graph))
    measure(1, "frame", step_graph!, graph)
    reference = map(name -> Array(graph_output(graph, name)), products)
    for iteration in 1:7
        for reuse in (iseven(iteration), isodd(iteration))
            GC.gc(true)
            trial(iteration, system.definition, reuse ? graph : nothing, products, reference)
        end
    end
    replay_stats(graph)
    check_cpu(model, graph, key, products, reference)
end

compare_builds(ARGS[1], ARGS[2], Symbol(ARGS[3]), Tuple(Symbol.(ARGS[4:end])))
@assert !any(pkg -> pkg.name in ("CUDA", "CUDACore"), keys(Base.loaded_modules))
