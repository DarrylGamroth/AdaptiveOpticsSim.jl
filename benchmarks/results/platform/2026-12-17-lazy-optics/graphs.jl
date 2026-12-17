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

const W = AdaptiveOpticsSim.WavefrontSensors
const reflect_mask = Ref(false)

# Half-sample centering reflects around (n+1)/2. Reject any departure
# from symmetry, including a single differently rounded coefficient.
struct CenterReflection <: AbstractVector{Int}
    n::Int
end
Base.size(axis::CenterReflection) = (axis.n,)
Base.@propagate_inbounds function Base.getindex(axis::CenterReflection, i::Int)
    @boundscheck checkbounds(axis, i)
    return min(i, axis.n + 1 - i)
end

function reflected(mask, prototype)
    host = mask isa Transpose ? permutedims(Array(parent(mask))) : Array(mask)
    n = size(host, 1)
    axis = CenterReflection(n)
    half = cld(n, 2)
    block = host[1:half, 1:half]
    isequal(view(block, axis, axis), host) || return mask
    data = similar(prototype, half, half)
    copyto!(data, block)
    return view(data, axis, axis)
end

# Select once at preparation. This experiment does not change package defaults.
function W._pyramid_workspace(product::Type{W.PyramidOpticalFrontEnd},
        plan::W.PyramidPropagationPlan, prototype, phase_size, mask, phasor, intensity, batch)
    if reflect_mask[]
        compact = reflected(mask, prototype)
        @assert compact !== mask
        mask = compact
    end
    return invoke(W._pyramid_workspace, Tuple{Type{W.PyramidOpticalFrontEnd},Vararg{Any,7}},
        product, plan, prototype, phase_size, mask, phasor, intensity, batch)
end

function build(name, compact)
    reflect_mask[] = compact
    root = joinpath(directory, name)
    plant = YAML.load_file(joinpath(root, "simulation", "configuration.yaml"))["plant"]
    path = joinpath(root, plant["definition"])
    model = get(plant, "graph", "production")
    target = Backends.compute_device(Storage(zeros(Float32, 1)))
    execution = device == "cpu" ? StreamGraphExecution() : CapturedGraphExecution()
    graph = IC.prepare_system(path; settings=plant["settings"], simulation_graph=model,
        target, execution).graph
    captured = captured_graph_node_count(graph)
    @assert device == "cpu" || captured == length(graph.nodes)
    sensor = name == "gpi2" ? :pyramid : :pwfs
    ws = AlgorithmGraphs.prepared_graph_node(graph, sensor).prepared.workspace
    mask = ws.pyramid_mask
    @assert (mask isa SubArray) == compact
    println(name, " compact=", compact, " mask_bytes=", sizeof(parent(mask)),
        " captured=", captured, "/", length(graph.nodes))
    flush(stdout)
    return graph
end

function sequence!(graph, name)
    reset_graph!(graph)
    command = name == "gpi2" ? :woofer : :pdm_command
    products = name == "gpi2" ?
        (:photon_rate, :pupil_opd, :frame, :science_relay_intensity, :detector_frame) :
        (:pwfs_photon_rate, :pupil_opd, :pwfs_frame)
    return map(1:2) do i
        input = graph_input(graph, command)
        values = zeros(eltype(input), size(input))
        values[1] = (i - 1) * 0.002f0
        AlgorithmGraphs.copyto_graph_input!(graph, command, values)
        step_graph!(graph)
        frame = map(k -> copy(Array(graph_output(graph, k))), products)
        @assert all(x -> all(isfinite, x), frame) && sum(frame[1]) > 0
        frame
    end
end

function compare_cpu(frames, name)
    for (i, frame) in enumerate(frames)
        rate = frame[1]
        path = joinpath(results, "$name-$i.bin")
        device == "cpu" && write(path, rate)
        ref = read!(path, similar(rate))
        diff = Float64.(rate) .- ref
        err = norm(diff) / norm(Float64.(ref))
        flux = abs(sum(diff)) / sum(Float64, ref)
        println(name, " sample=", i, " rel_l2=", err, " rel_flux=", flux)
        @assert err < 3e-5 && flux < 1e-6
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

function bench(io, name)
    graphs = (dense=build(name, false), compact=build(name, true))
    frames = sequence!(graphs.dense, name)
    @assert frames[1][1] != frames[2][1]
    @assert frames == sequence!(graphs.compact, name) == sequence!(graphs.dense, name)
    @assert frames == sequence!(graphs.compact, name)
    compare_cpu(frames, name)
    times = zeros(Int, device == "cpu" ? 1 : 6)
    GC.gc(true)
    for g in graphs
        measure!(times, g)
    end
    for pair in 1:6
        for mode in (isodd(pair) ? (:dense, :compact) : (:compact, :dense))
            host, count, refresh = measure!(times, graphs[mode])
            println(io, join((name, mode, pair, host, count, refresh, join(times, ' ')), ','))
            flush(io)
            @assert count == 0
            @assert host == 0 || refresh
        end
    end
    @assert frames == sequence!(graphs.compact, name) == sequence!(graphs.dense, name)
end

open(joinpath(results, "graphs-$device.csv"), "w") do io
    println(io, "instrument,mask,pair,host_bytes,device_calls,refresh,ns")
    for name in ("gpi2", "revolt-copper")
        bench(io, name)
        GC.gc(true)
    end
end
