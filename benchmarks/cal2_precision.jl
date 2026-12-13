# Closed-loop latency of one captured branch, including completion. Keep the
# input resident throughout each run. Validate the initial output separately.
include("../test/cal2_hcipy.jl")

function replay_cost(graph)
    for _ in 1:5
        step_graph!(graph)
    end
    CUDA.synchronize()
    host = @allocated step_graph!(graph)
    device = CUDA.@allocated step_graph!(graph)
    return host, device
end

function measure_branch(io, path, packet, branch, profile)
    T = profile == "reference" ? Float64 : Float32
    graph = cal2_graph(path, T, false, true)
    amplitude, inputs = cal2_inputs(packet, T)
    image = expose!(graph, amplitude, inputs.gpi)
    @test all(isfinite, image) && minimum(image) >= 0 && sum(image) > 0
    replay_cost(graph)
    host, device = replay_cost(graph)
    @test host == device == 0
    samples = zeros(UInt64, 32)
    CUDA.synchronize()
    for block in 1:3
        for i in eachindex(samples)
            start = time_ns()
            step_graph!(graph)
            CUDA.synchronize()
            samples[i] = time_ns() - start
        end
        for (i, elapsed) in enumerate(samples)
            println(io, join((profile, branch, block, i, elapsed, host, device), ','))
        end
        flush(io)
    end
    @test Array(graph_output(graph, :intensity)) == image
end

function benchmark_cal2(root, output, destination)
    BLAS.set_num_threads(1)
    AdaptiveOpticsSim.Backends.set_fft_provider_threads!(1)
    CUDA.allowscalar(false)
    packet = read!(joinpath(output, "packet.bin"), zeros(Float32, 2, 240, 240))
    open(destination, "w") do io
        println(io, "profile,branch,block,sample,elapsed_ns,host_bytes,device_bytes")
        for profile in ("matched", "camera", "reference")
            dir = profile == "camera" ? "camera-cred2-f32" : ""
            for branch in ("scc", "scc_unfringed", "llowfs")
                path = joinpath(root, "cal2", "generated", dir, branch * ".yaml")
                measure_branch(io, path, packet, branch, profile)
                GC.gc()
                CUDA.reclaim()
            end
        end
    end
end

benchmark_cal2(ARGS...)
