# Offline GPI2 frame and node timing. Run once per backend and revision.
using AdaptiveOpticsSim, AdaptiveOpticsSimPipeWireHIL, Proper, YAML, PipeWireAORTC
using AdaptiveOpticsSim.AlgorithmGraphs
using Statistics, LinearAlgebra, Serialization

const AG = AdaptiveOpticsSim.AlgorithmGraphs
const B = AdaptiveOpticsSim.Backends
const IC = PipeWireAORTC.InstrumentConfiguration
const backend = ARGS[1]
const scenario = joinpath(ARGS[2], "gpi2/generated/simulation.yaml")
const directory = mkpath(ARGS[3])
const reference = ARGS[4] == "record"
@assert ARGS[4] in ("record", "compare")
BLAS.set_num_threads(1)
B.set_fft_provider_threads!(1)
if backend == "cuda"
    using CUDA
    CUDA.allowscalar(false)
    const target = B.compute_device(CUDA.zeros(Float32, 1))
    const execution = CapturedGraphExecution()
elseif backend == "cpu"
    const target = B.compute_device(zeros(Float32, 1))
    const execution = StreamGraphExecution()
else
    error("Expected cpu or cuda")
end

if backend == "cuda"
    @eval device_bytes(b) = CUDA.@allocated cycle!(b)
else
    device_bytes(b) = 0
end

# Match adaptive-optics-simulations/tools/benchmark-gpi-cuda.jl.
function cycle!(boundary)
    sequence = step_hil_frame!(boundary)
    commands = hil_command_buffer(boundary)
    phase = Float32(sequence % UInt64(1024)) * (2f0 * Float32(pi) / 1024f0)
    commands.woofer[40] = 2f-8 * sin(phase)
    commands.tweeter[900] = 3f-8 * cos(phase)
    commands.tiptilt[1] = 1f-7 * sin(phase)
    commands.tiptilt[2] = 1f-7 * cos(phase)
    adopt_hil_command!(boundary, sequence)
    return sequence
end

@noinline function node_us(node)
    start = time_ns()
    AG.enqueue_graph_node!(node.owner)
    return (time_ns() - start) * 1e-3
end

# Diagnostic only. Separate captures expose node boundaries and add launches.
function node_times(graph)
    nodes = values(graph.nodes)
    if backend == "cpu"
        samples = [map(node_us, nodes) for _ in 1:12]
        return [median(getindex.(samples[3:end], i)) for i in eachindex(nodes)]
    end
    ctx = graph.context
    return B._with_prepared_device_execution_context(ctx) do
        captures = map(nodes) do node
            B._capture_prepared_device_graph(ctx) do
                AG.enqueue_captured_graph_node!(node.owner)
            end
        end
        events = [CUDA.CuEvent() for _ in 1:(length(nodes) + 1)]
        samples = map(1:35) do _
            CUDA.record(first(events))
            for i in eachindex(captures)
                B._launch_prepared_device_graph!(captures[i], ctx)
                CUDA.record(events[i + 1])
            end
            CUDA.synchronize(last(events))
            [CUDA.elapsed(events[i], events[i + 1]) * 1e6 for i in eachindex(nodes)]
        end
        [median(getindex.(samples[6:end], i)) for i in eachindex(nodes)]
    end
end

function check_products(b, mode, graph)
    camera = copy(hil_frame_buffer(b))
    @assert eltype(camera) == UInt16 && size(camera) == (242, 240)
    @assert maximum(camera) > 0 && all(iszero, view(camera, 241:242, :))
    name = mode == "pwfs-dm-planes" ? :pwfs_pupil_field : :science_relay_intensity
    rate = Array(graph_output(graph, :photon_rate))
    products = mode == "production" ? (rate,) : (rate, Array(graph_output(graph, name)))
    @assert all(x -> all(isfinite, x) && norm(x) > 0, products)
    path = joinpath(directory, "$backend-$mode")
    if reference
        serialize(path, (camera, products...))
    else
        expected = deserialize(path)
        @assert length(expected) == length(products) + 1
        errors = map(products, Base.tail(Tuple(expected))) do observed, saved
            norm(observed - saved) / norm(saved)
        end
        println(mode, " relative errors ", errors, " changed pixels ", count(camera .!= first(expected)))
        @assert maximum(errors) < 1e-4
    end
end

function measure(b, mode, graph)
    @assert cycle!(b) == 1
    frame = copy(hil_frame_buffer(b))
    reset_hil_boundary!(b)
    @assert cycle!(b) == 1 && frame == hil_frame_buffer(b)
    for _ in 1:6
        cycle!(b)
    end
    check_products(b, mode, graph)
    n = backend == "cpu" ? 12 : 80
    host = @allocated cycle!(b)
    println(mode, " host_B=", host, " device_B=", device_bytes(b))
    for _ in 1:3
        samples = [(@elapsed cycle!(b)) * 1e3 for _ in 1:n]
        println(mode, " ms ", (minimum(samples), median(samples), maximum(samples)))
    end
    @assert !graph_failed(graph)
    println(mode, " µs ", collect(zip(keys(graph.nodes), round.(node_times(graph); digits=2))))
    flush(stdout)
end

function prepare_system(mode)
    file = mode == "production" ? joinpath(ARGS[2], "gpi2/simulation/definition.yaml") : scenario
    return IC.prepare_system(file; target, execution, simulation_graph=mode,
        settings=Dict{String,Int}())
end

for mode in ("optical-reference", "production", "dm-plane-reference", "pwfs-dm-planes")
    if length(ARGS) == 5
        system = B.with_measured_ffts(; wisdom_path=ARGS[5]) do
            prepare_system(mode)
        end
    else
        system = prepare_system(mode)
    end
    measure(system.boundary, mode, system.graph)
    GC.gc(true)
end
