# Run once in a fresh process per graph with the instrument dependencies loaded
# from the benchmark environment. The device must be idle during the run.
const load_start = time_ns()
using AdaptiveOpticsSim, AdaptiveOpticsSimPipeWireHIL, PipeWireAORTC, Proper, AMDGPU
using AdaptiveOpticsSim.AlgorithmGraphs, AdaptiveOpticsSim.Backends
using LinearAlgebra, FITSIO
println("imports_ms,", (time_ns() - load_start) / 1e6)

const IC = PipeWireAORTC.InstrumentConfiguration
BLAS.set_num_threads(1)
Backends.set_fft_provider_threads!(1)
AMDGPU.allowscalar(false)
const init_start = time_ns()
const target = Backends.compute_device(AMDGPU.zeros(Float32, 1))
AMDGPU.synchronize()
println("device_ms,", (time_ns() - init_start) / 1e6)
const execution = CapturedGraphExecution()

function declaration_for(path, name)
    declaration = IC.load_simulation(path)
    configured = IC.settings(declaration, NamedTuple())
    document = IC.graph_document(declaration, configured; simulation_graph=name)
    return (; declaration, configured, document)
end

build_system(model) = IC.prepare_system(model; target, execution)
build_graph(definition) = prepare_algorithm_graph(definition; target, execution)

# Include first-call compilation of each operation within its own interval.
function measure(iteration, stage, f, args...)
    AMDGPU.synchronize()
    before = copy(AMDGPU.alloc_stats)
    sample = @timed begin
        result = Base.invokelatest(f, args...)
        AMDGPU.synchronize()
        result
    end
    device = copy(AMDGPU.alloc_stats) - before
    println(join((iteration, stage, sample.time * 1e3, sample.compile_time * 1e3,
        sample.gctime * 1e3, sample.bytes, device.alloc_bytes, device.alloc_count), ','))
    flush(stdout)
    return sample.value
end

function check_graph(graph)
    @assert captured_graph_node_count(graph) == length(graph.nodes) > 0
    return length(graph.nodes)
end

function sample_graph(iteration, path, name, product)
    model = measure(iteration, "declaration", declaration_for, path, name)
    system = measure(iteration, "system", build_system, model)
    graph = system.graph
    count = check_graph(graph)
    measure(iteration, "frame", step_graph!, graph)
    reference = Array(graph_output(graph, product))
    @assert all(isfinite, reference) && sum(Float64, reference) > 0
    measure(iteration, "reset", reset_graph!, graph)
    measure(iteration, "replay", step_graph!, graph)
    @assert reference == Array(graph_output(graph, product))
    println("verified,", count, ",", product, ",", sum(Float64, reference))
    return system.definition
end

function run(path, name, product)
    println("iteration,stage,wall_ms,compile_ms,gc_ms,host_bytes,device_bytes,device_allocs")
    definition = nothing
    for iteration in 1:6
        GC.gc(true)
        definition = sample_graph(iteration, path, name, product)
    end
    # Rebuild from a resolved definition to isolate AOS from the instrument loader.
    for iteration in 1:6
        GC.gc(true)
        check_graph(measure(iteration, "graph", build_graph, definition))
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    run(ARGS[1], ARGS[2], Symbol(ARGS[3]))
    @assert !any(pkg -> pkg.name in ("CUDA", "CUDACore"), keys(Base.loaded_modules))
end
