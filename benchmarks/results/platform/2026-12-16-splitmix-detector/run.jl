if ARGS[1] == "amdgpu"
    import AMDGPU
end
include(joinpath(@__DIR__, "..", "2026-12-09-detector-poisson", "frames.jl"))
using Statistics

function run_detector(io, graph, config)
    captured = captured_graph_node_count(graph)
    @assert captured > 0
    checks = verify_frames!(graph, config)
    samples = Vector{Int}(undef, FRAMES)
    replay!(graph, WARMUP)
    measure!(view(samples, 1:2), graph)
    replay_allocations(graph)
    reset_graph!(graph)
    for block in 1:BLOCKS
        replay!(graph, WARMUP)
        measure!(samples, graph)
        frame = fingerprint(graph)
        alloc = replay_allocations(graph)
        println(io, join((BACKEND, config.name, block, captured,
            median(samples) / 1000, quantile(samples, 0.95) / 1000, maximum(samples) / 1000,
            alloc.host_bytes, alloc.device_bytes, alloc.device_allocations,
            frame["draw_sequence"], checks["frames"][block]["frame_sha256"],
            frame["frame_sha256"]), ','))
        flush(io)
    end
end

function benchmark(path)
    @assert Threads.nthreads() == 1
    @assert Accelerator.functional()
    Backends.set_fft_provider_threads!(1)
    @show VERSION pkgversion(Accelerator) pkgdir(AdaptiveOpticsSim)
    open(path, "w") do io
        println(io, "backend,case,block,nodes,median_us,p95_us,max_us,host_bytes,device_bytes,device_calls,draw,initial_sha256,warmed_sha256")
        for rate in (1.75f0, 25f0, 80f0, 7.5f0)
            config = rate == 7.5f0 ? last(CONFIGS) : first(CONFIGS)
            case = merge(config, (; name="rate_$(rate)_$(config.name)"))
            flux = rate / (0.75f0 * EXPOSURE)
            input = BackendArray(fill(flux, WIDTH, WIDTH))
            run_detector(io, detector_graph(input, case), case)
            println("verified ", case.name)
            flush(stdout)
        end
    end
end

benchmark(ARGS[2])
