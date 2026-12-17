# Compare the same generated production document with and without observed partial sums.
using AdaptiveOpticsSim, AdaptiveOpticsSim.AlgorithmGraphs
using PipeWireAORTC, Proper, YAML, FITSIO, AdaptiveOpticsSimPipeWireHIL
using LinearAlgebra
import AdaptiveOpticsSim.Backends
const IC = PipeWireAORTC.InstrumentConfiguration
const device, directory, results = ARGS
if device == "cpu"
    const Storage = Array
elseif device == "cu"
    import CUDA
    CUDA.allowscalar(false)
    const Storage = CUDA.CuArray
    const stats = CUDA.CUDACore.alloc_stats
elseif device == "amd"
    import AMDGPU
    AMDGPU.allowscalar(false)
    const Storage = AMDGPU.ROCArray
    const stats = AMDGPU.alloc_stats
end
BLAS.set_num_threads(1)
Backends.set_fft_provider_threads!(1)

function build(observe)
    declaration = IC.load_simulation(joinpath(directory, "gpi2/generated/simulation.yaml"))
    configured = IC.settings(declaration, NamedTuple())
    document = IC.graph_document(declaration, configured; simulation_graph="production")
    if observe
        for name in ("woofer_composition", "tweeter_composition")
            push!(document["outputs"], Dict("name"=>name, "source"=>name * ".pupil_opd"))
        end
    end
    target = Backends.compute_device(Storage(zeros(Float32, 1)))
    execution = device == "cpu" ? StreamGraphExecution() : CapturedGraphExecution()
    graph = IC.prepare_system((; declaration, configured, document); target, execution).graph
    for name in (:woofer_composition, :tweeter_composition)
        owner = AlgorithmGraphs.prepared_graph_node(graph, name)
        @assert (owner isa AlgorithmGraphs._DeferredOPDSum) == !observe
    end
    @assert device == "cpu" || captured_graph_node_count(graph) == length(graph.nodes)
    return graph
end

const products = (:atmosphere_opd, :woofer_opd, :tweeter_opd, :tiptilt_opd,
    :pupil_opd, :photon_rate, :detector_frame, :frame)

function sequence!(graph)
    reset_graph!(graph)
    return map(1:3) do i
        for name in (:woofer, :tweeter, :tiptilt)
            input = graph_input(graph, name)
            command = zeros(eltype(input), size(input))
            command[1] = (i - 1) * (name == :tiptilt ? 2f-9 : 0.002f0)
            copyto!(input, command)
            Backends.synchronize_backend!(Backends.execution_style(input))
        end
        step_graph!(graph)
        frame = NamedTuple{products}(map(k -> copy(Array(graph_output(graph, k))), products))
        @assert all(x -> all(isfinite, x), frame) && sum(frame.photon_rate) > 0
        @assert frame.pupil_opd == ((frame.atmosphere_opd + frame.woofer_opd) +
            frame.tweeter_opd) + frame.tiptilt_opd
        frame
    end
end

function compare_cpu(frames)
    for (i, frame) in enumerate(frames), name in products
        product = frame[name]
        path = joinpath(results, "$i-$name.bin")
        if device == "cpu"
            write(path, product)
        else
            ref = read!(path, similar(product))
            diff = Float64.(product) .- ref
            err = norm(diff) / max(norm(Float64.(ref)), eps())
            flux = abs(sum(Float64, product) - sum(Float64, ref)) / max(sum(abs, Float64.(ref)), eps())
            if name ∉ (:detector_frame, :frame)
                @assert err < 1e-5
                name === :photon_rate && @assert flux < 1e-6
            end
            println("parity,$i,$name,$err,$flux")
        end
    end
end

calls() = device == "cpu" ? 0 : stats.alloc_count
stamp() = device == "amd" ? AMDGPU.memory_stats().last_updated : 0
function measure!(times, graph)
    timestamp = stamp()
    count = calls()
    bytes = @allocated for i in eachindex(times)
        start = time_ns()
        step_graph!(graph)
        times[i] = time_ns() - start
    end
    return bytes, calls() - count, timestamp != stamp()
end

function run()
    # Swap construction order on a repeat to control for placement effects.
    graphs = get(ENV, "LAZY_FIRST", "0") == "1" ?
        (lazy=build(false), eager=build(true)) : (eager=build(true), lazy=build(false))
    frames = sequence!(graphs.eager)
    @assert frames[1].pupil_opd != frames[2].pupil_opd
    @assert frames == sequence!(graphs.lazy) == sequence!(graphs.eager) == sequence!(graphs.lazy)
    compare_cpu(frames)
    println("nodes=", length(graphs.lazy.nodes), " capture=", device != "cpu")
    times = zeros(Int, device == "cpu" ? 2 : 8)
    GC.gc(true)
    for g in graphs
        measure!(times, g)
    end
    open(joinpath(results, "$device.csv"), "w") do io
        println(io, "mode,pair,host_bytes,device_calls,refresh,ns")
        for pair in 1:6
            for mode in (isodd(pair) ? (:eager, :lazy) : (:lazy, :eager))
                host, count, refresh = measure!(times, graphs[mode])
                println(io, join((mode, pair, host, count, refresh, join(times, ' ')), ','))
                flush(io)
                @assert count == 0
                @assert host == 0 || refresh
            end
        end
    end
    for name in products
        @assert Array(graph_output(graphs.eager, name)) == Array(graph_output(graphs.lazy, name))
    end
end
run()
