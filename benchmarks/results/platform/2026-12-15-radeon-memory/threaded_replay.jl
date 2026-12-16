# Run from the AOS root with the instrument project active and an empty reference directory.
# julia -t N threaded_replay.jl <reference-directory> cpu|amd <fft-threads>...
# Run cpu 1 with -t1 first. Later processes compare against those snapshots.
const reference_dir = abspath(ARGS[1])
const radeon = ARGS[2] == "amd"
const workers = parse.(Int, ARGS[3:end])
const save_reference = !radeon && Threads.nthreads() == 1 && workers == [1]
const block_size = 16

using AdaptiveOpticsSim, AdaptiveOpticsSimPipeWireHIL, PipeWireAORTC, Proper
using AdaptiveOpticsSim.AlgorithmGraphs, AdaptiveOpticsSim.Backends
using LinearAlgebra, FFTW, FITSIO, Serialization
if radeon
    using AMDGPU
    AMDGPU.allowscalar(false)
    const target = Backends.compute_device(AMDGPU.zeros(Float32, 1))
    const policy = CapturedGraphExecution()
    AMDGPU.synchronize()
else
    @assert ARGS[2] == "cpu"
    const target = Backends.HostComputeDevice()
    const policy = StreamGraphExecution()
end
const instruments = PipeWireAORTC.InstrumentConfiguration
const trains = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimProperExt)
BLAS.set_num_threads(1)
include(joinpath(pwd(), "test/instruments/screens.jl"))

function snapshot(graph, key, products)
    node = AlgorithmGraphs.prepared_graph_node(graph, key)
    field = Array(trains._scalar_train(node).workspace.wavefront.field)
    images = map(name -> Array(graph_output(graph, name)), products)
    @assert all(isfinite, field) && !iszero(norm(field))
    @assert all(im -> all(isfinite, im) && sum(Float64, im) > 0, images)
    return (; field, images)
end

function errors(actual, reference)
    field = ComplexF64.(reference.field)
    field_error = norm(actual.field - field) / norm(field)
    image_error, flux_error = 0.0, 0.0
    for (image, ref) in zip(actual.images, reference.images)
        expected = Float64.(ref)
        image_error = max(image_error, norm(image - expected) / norm(expected))
        flux_error = max(flux_error, abs(sum(Float64, image) / sum(expected) - 1))
    end
    return (field_error, image_error, flux_error)
end

function restore!(graph, screens)
    reset_graph!(graph)
    isempty(screens) || stage_screens!(graph, screens)
    return nothing
end

function replay!(ns, graph)
    for i in eachindex(ns)
        start = time_ns()
        step_graph!(graph)
        ns[i] = time_ns() - start
    end
    return nothing
end

# On Linux clock() sums CPU microseconds across all threads in this process.
cpu_time() = ccall(:clock, Clong, ()) / 1e6

function benchmark!(graph, fft, name, key, products, screens, file)
    @assert FFTW.get_num_threads() == fft
    n = length(graph.nodes)
    captured = radeon ? captured_graph_node_count(graph) : 0
    @assert !radeon || n == captured > 0
    restore!(graph, screens)
    isempty(screens) || @assert instrument_screens(graph) == screens
    step_graph!(graph)
    initial = snapshot(graph, key, products)
    restore!(graph, screens)
    ns = zeros(UInt64, block_size)
    replay!(ns, graph)
    last = snapshot(graph, key, products)
    if save_reference
        @assert !isfile(file)
        serialize(file, (; initial, last))
    end
    ref = deserialize(file)
    err = max.(errors(initial, ref.initial), errors(last, ref.last))
    println("check,", name, ",", fft, ",", n, ",", captured, ",", join(err, ","))
    flush(stdout)
    @assert err[1] < 5e-4 && err[2] < 5e-4 && err[3] < 5e-5
    cpu_time()
    for block in 1:4
        restore!(graph, screens)
        stats = radeon ? copy(AMDGPU.alloc_stats) : nothing
        cpu = cpu_time()
        sample = @timed replay!(ns, graph)
        cpu = cpu_time() - cpu
        device = radeon ? (copy(AMDGPU.alloc_stats) - stats).alloc_bytes : 0
        @assert snapshot(graph, key, products) == last
        println(join(("block", name, fft, block, sample.bytes, device, sample.compile_time,
            sample.gctime, cpu, sample.time, ns...), ","))
        flush(stdout)
    end
    restore!(graph, screens)
    step_graph!(graph)
    @assert snapshot(graph, key, products) == initial
    println("verified,", name, ",", fft)
    flush(stdout)
end

function run_instrument(path, name, key, products, order)
    definition = instruments.load_simulation(path)
    settings = instruments.settings(definition, NamedTuple())
    document = instruments.graph_document(definition, settings; simulation_graph=name)
    model = (; declaration=definition, configured=settings, document)
    input_file = joinpath(reference_dir, name * ".input")
    for fft in order
        GC.gc(true)
        Backends.set_fft_provider_threads!(fft)
        println("preparing,", name, ",", fft)
        flush(stdout)
        system = instruments.prepare_system(model; target, execution=policy)
        graph = system.graph
        if save_reference
            screens = hasproperty(graph.nodes, :atmosphere) ? instrument_screens(graph) : ()
            @assert !isfile(input_file)
            serialize(input_file, (; model, screens))
        end
        input = deserialize(input_file)
        @assert isequal(input.model, model)
        benchmark!(graph, fft, name, key, products, input.screens,
            joinpath(reference_dir, name * ".ref"))
    end
end

@assert !isempty(workers) && all(t -> 1 <= t <= Threads.nthreads(), workers)
@assert !radeon || workers == [1]
println(join(("run", ARGS[2], VERSION, Threads.nthreads(), FFTW.get_provider(),
    BLAS.get_num_threads()), ","))
flush(stdout)
const definitions = joinpath(pwd(), "../adaptive-optics-simulations")
run_instrument(joinpath(definitions, "spiders/generated/fitted-no-ghosts/definition.yaml"),
    "llowfs", :llowfs, (:intensity,), workers)
run_instrument(joinpath(definitions, "gpi2/generated/simulation.yaml"), "optical-reference",
    :science_relay, (:science_relay_intensity, :photon_rate), reverse(workers))
@assert !any(k -> k.name in ("CUDA", "CUDACore"), keys(Base.loaded_modules))
@assert radeon == any(k -> k.name == "AMDGPU", keys(Base.loaded_modules))
