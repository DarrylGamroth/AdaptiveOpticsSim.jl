# Run in a fresh process per graph. Save reference data outside the checkout.
# See the accompanying README for the instrument environment and arguments.
include("graph.jl")
using Serialization

const Trains = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimProperExt)

cpu_seconds() = ccall(:clock, Clong, ()) / 1e6
function phase(stage, f, args...)
    println(stderr, "STAGE ", stage)
    flush(stderr)
    jit = Base.jit_total_bytes()
    cpu = cpu_seconds()
    value = measure(1, stage, f, args...)
    cpu = cpu_seconds() - cpu
    jit = Base.jit_total_bytes() - jit
    println("counters,", stage, ",", cpu, ",", jit)
    println(stderr, "END ", stage)
    flush(stderr)
    return value
end

function snapshot(graph, key, products)
    node = AlgorithmGraphs.prepared_graph_node(graph, key)
    field = Array(Trains._scalar_train(node).workspace.wavefront.field)
    images = map(name -> Array(graph_output(graph, name)), products)
    @assert all(isfinite, field) && !iszero(norm(field))
    @assert all(im -> all(isfinite, im) && sum(Float64, im) > 0, images)
    return (; field, images)
end

function replay_series!(times, graph)
    for i in eachindex(times)
        start = time_ns()
        step_graph!(graph)
        times[i] = time_ns() - start
    end
    return nothing
end

function benchmark(directory, mode, path, name, key, products)
    GC.gc(true)
    model = phase("declaration", declaration_for, path, name)
    system = phase("system", build_system, model)
    graph = system.graph
    println("nodes,", check_graph(graph))
    phase("frame", step_graph!, graph)
    first = snapshot(graph, key, products)
    for iteration in 2:6
        measure(iteration, "reset", reset_graph!, graph)
        measure(iteration, "replay", step_graph!, graph)
        @assert snapshot(graph, key, products) == first
    end
    GC.gc(true)
    rerun = phase("reconfigure", declaration_for, path, name)
    @assert isequal(model, rerun)
    again = phase("rebuild", build_system, model)
    @assert check_graph(again.graph) == check_graph(graph)
    step_graph!(again.graph)
    @assert snapshot(again.graph, key, products) == first
    file = joinpath(directory, name * ".ref")
    if mode == "save"
        @assert !ispath(file)
        serialize(file, (; model, first))
    else
        @assert mode == "check"
        baseline = deserialize(file)
        @assert isequal(baseline.model, model)
        @assert baseline.first == first
    end
    @assert !any(p -> p.name in ("CUDA", "CUDACore"), keys(Base.loaded_modules))
    println("verified,", name, ",", join(map(x -> sum(Float64, x), first.images), ","))
    flush(stdout)
    samples = zeros(UInt64, 64)
    replay_series!(samples, graph)
    device = copy(AMDGPU.alloc_stats)
    bytes = @allocated replay_series!(samples, graph)
    delta = copy(AMDGPU.alloc_stats) - device
    println("sustained,", bytes, ",", delta.alloc_bytes, ",", join(samples, ","))
    reset_graph!(graph)
    step_graph!(graph)
    @assert snapshot(graph, key, products) == first
    return nothing
end

benchmark(ARGS[1:4]..., Symbol(ARGS[5]), Tuple(Symbol.(ARGS[6:end])))
