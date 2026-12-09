using AdaptiveOpticsSim
using AdaptiveOpticsSim.AlgorithmGraphs
using AdaptiveOpticsSim.Backends
using LinearAlgebra, SHA, TOML

const BACKEND = ARGS[1]
const WIDTH = 352
const EXPOSURE = 0.01f0
const SEED = UInt64(0x1810)
const WARMUP = 256
const FRAMES = 2_000
const BLOCKS = 4
const CONFIGS = (
    (name="neither", dark=0f0, cic=0f0),
    (name="dark_only", dark=50f0, cic=0f0),
    (name="cic_only", dark=0f0, cic=0.1f0),
    (name="both", dark=50f0, cic=0.1f0),
)

if BACKEND == "cuda"
    import CUDA
    const Accelerator = CUDA
    const BackendArray = CUDA.CuArray
    Backends.disable_scalar_backend!(Backends.CUDABackendTag)
elseif BACKEND == "amdgpu"
    import AMDGPU
    const Accelerator = AMDGPU
    const BackendArray = AMDGPU.ROCArray
    Backends.disable_scalar_backend!(Backends.AMDGPUBackendTag)
else
    error("expected cuda or amdgpu")
end

function detector_graph(input, config)
    detector = emccd_detector_acquisition_node(
        :detector;
        rows=WIDTH,
        columns=WIDTH,
        normalized_pupil_sampling=1 / WIDTH,
        wavelength_m=0.75f-6,
        exposure_duration_s=EXPOSURE,
        quantum_efficiency=0.75f0,
        gain=1f0,
        dark_current_e_per_pixel_s=config.dark,
        clock_induced_charge_e_per_pixel_frame=config.cic,
        photon_noise=true,
        rng_seed=SEED,
        photon_rate_schema="org.adaptiveopticssim.bench.detector-rate.f32/1",
        frame_schema="org.adaptiveopticssim.bench.detector-frame.f32/1",
    )
    definition = algorithm_graph(
        (detector,);
        name=Symbol(config.name),
        inputs=(graph_input(:rate, :detector => :photon_rate, input),),
        outputs=(graph_output(:frame, :detector => :frame),),
    )
    return prepare_algorithm_graph(definition;
        target=compute_device(input), execution=CapturedGraphExecution())
end

function native_nodes(graph)
    if BACKEND == "cuda"
        driver = CUDA.CUDACore
        kinds = [driver.nodetype(node) for node in driver.nodes(graph)]
    else
        hip = AMDGPU.HIP
        n = Ref{Csize_t}(0)
        hip.hipGraphGetNodes(graph, C_NULL, n)
        nodes = Vector{hip.hipGraphNode_t}(undef, n[])
        hip.hipGraphGetNodes(graph, nodes, n)
        kind = Ref{hip.hipGraphNodeType}()
        kinds = map(nodes) do node
            hip.hipGraphNodeGetType(node, kind)
            kind[]
        end
    end
    return string.(kinds)
end

@inline function complete_frame!(graph)
    wait_graph_step!(step_graph_async!(graph))
    return nothing
end

function replay!(graph, count)
    for _ in 1:count
        complete_frame!(graph)
    end
    return nothing
end

function fingerprint(graph)
    owner = AlgorithmGraphs.prepared_graph_node(graph, Val(:detector))
    counter = only(Array(owner.rng.state.draw_sequence))
    frame = Array(graph_output(graph, Val(:frame)))
    return Dict("draw_sequence" => counter,
        "frame_sha256" => bytes2hex(sha256(reinterpret(UInt8, vec(frame)))))
end

function verify_frames!(graph, config)
    reset_graph!(graph)
    frames = map(1:4) do i
        complete_frame!(graph)
        observed = fingerprint(graph)
        stages = 1 + (config.dark > 0) + (config.cic > 0)
        @assert observed["draw_sequence"] == i * stages
        observed
    end
    @assert length(Set(frame["frame_sha256"] for frame in frames)) == length(frames)
    reset_graph!(graph)
    complete_frame!(graph)
    after_reset = fingerprint(graph)
    @assert after_reset == first(frames)
    return Dict("frames" => frames, "after_reset" => after_reset)
end

function measure!(times_ns, graph)
    for i in eachindex(times_ns)
        start_ns = time_ns()
        complete_frame!(graph)
        times_ns[i] = time_ns() - start_ns
    end
    return nothing
end

function replay_allocations(graph)
    stats = BACKEND == "cuda" ? CUDA.CUDACore.alloc_stats : AMDGPU.alloc_stats
    calls, bytes = stats.alloc_count, stats.alloc_bytes
    host_bytes = @allocated replay!(graph, WARMUP)
    return (; host_bytes, device_allocations=stats.alloc_count - calls,
        device_bytes=stats.alloc_bytes - bytes)
end

function measure_block!(times_ns, graph)
    replay!(graph, WARMUP)
    measure!(view(times_ns, 1:1), graph)
    measure!(times_ns, graph)
    # Keep allocation instrumentation outside the latency sample.
    replay!(graph, 1)
    allocations = replay_allocations(graph)
    device_before = Int(Accelerator.used_memory())
    replay!(graph, WARMUP)
    device_after = Int(Accelerator.used_memory())
    return Dict("host_bytes" => allocations.host_bytes, "allocation_frames" => WARMUP,
        "device_allocations" => allocations.device_allocations, "device_bytes" => allocations.device_bytes,
        "device_used_before" => device_before, "device_used_after" => device_after)
end

function main(output)
    BLAS.set_num_threads(1)
    Backends.set_fft_provider_threads!(1)
    @assert Threads.nthreads() == 1
    Accelerator.functional() || error("no functional $BACKEND device")
    Accelerator.versioninfo()
    input = BackendArray([1000f0 + 100f0 * sinpi(Float32(i + j) / WIDTH)
        for i in 1:WIDTH, j in 1:WIDTH])
    graphs = map(config -> detector_graph(input, config), CONFIGS)
    results = collect(map(graphs, CONFIGS) do graph, config
        entry = verify_frames!(graph, config)
        entry["native_nodes"] = native_nodes(graph.execution.captured.graph)
        entry["dark_current_e_per_pixel_s"] = config.dark
        entry["cic_e_per_pixel_frame"] = config.cic
        entry["blocks"] = Dict[]
        config.name => entry
    end)
    raw = [Vector{Int}(undef, FRAMES) for _ in graphs]
    # Rotate workload order so each case runs at each position once.
    for block in 1:BLOCKS, offset in eachindex(graphs)
        i = mod1(block + offset - 1, length(graphs))
        metrics = measure_block!(raw[i], graphs[i])
        push!(results[i].second["blocks"], metrics)
        open(output * ".csv", "a") do io
            for duration_ns in raw[i]
                println(io, CONFIGS[i].name, ',', block, ',', duration_ns)
            end
        end
    end
    metrics = Dict(
        "backend" => BACKEND, "backend_version" => string(pkgversion(Accelerator)),
        "julia" => string(VERSION), "julia_threads" => Threads.nthreads(),
        "aos_source" => pkgdir(AdaptiveOpticsSim),
        "aos_commit" => readchomp(`git -C $(pkgdir(AdaptiveOpticsSim)) rev-parse HEAD`),
        "ka_version" => string(pkgversion(AdaptiveOpticsSim.KernelAbstractions)),
        "seed" => Int(SEED), "width" => WIDTH, "height" => WIDTH,
        "exposure_s" => EXPOSURE, "warmup_frames" => WARMUP,
        "sample_frames_per_block" => FRAMES, "blocks" => BLOCKS,
        "cases" => Dict(results),
    )
    open(io -> TOML.print(io, metrics; sorted=true), output * ".toml", "w")
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    open(io -> println(io, "case,block,elapsed_ns"), ARGS[2] * ".csv", "w")
    main(ARGS[2])
end
