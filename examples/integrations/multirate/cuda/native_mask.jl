# Separate correctness and CUPTI pass. Never use profiled frame times
# for selection. Compare the continuous rate before detector sampling.
using Test
include("../instruments/cuda_reuse.jl")

function check_native_loop(folder, strategy, spec, digest, expected)
    begin_pool!()
    loop = build_loop(spec, strategy)
    sensor = AlgorithmGraphs.prepared_graph_node(loop.plant.graph, Val(:pwfs)).prepared
    batch = sensor.workspace.modulation_batch
    rate = sensor.output.values
    if strategy == "whole"
        @test !(batch.fft_workspace isa CU.NativeMaskWorkspace)
    else
        ws = batch.fft_workspace
        @test ws isa CU.NativeMaskWorkspace
        @test_throws ArgumentError CU.WavefrontSensors._resize_pyramid_modulation_fft(
            ws, batch.field_stack)
    end
    samples = Matrix{Float32}[]
    for i in 1:8
        fill!(rate, Float32(NaN))
        fence!()
        device_frames!(loop, i:i)
        sample = Array(rate)
        @test all(isfinite, sample) && maximum(sample) > 0
        if !isnothing(expected)
            @test isequal(sample, expected[i])
        end
        push!(samples, sample)
    end
    @test samples[1] != samples[end]
    profile_range!(folder, strategy) do
        device_frames!(loop, 9:20)
    end
    device_frames!(loop, 21:FRAMES)
    fence!()
    actual = history_digest(loop.history)
    @test actual == digest
    @test peak_used() <= DEVICE_LIMIT
    record!(joinpath(folder, "checks.csv"), (; strategy, actual, valid=actual == digest,
        equal_rates=isnothing(expected) || isequal(samples, expected), peak=peak_used()))
    return samples
end

@testset "Captured native CUDA modulation and detector history" begin
    backend, root, folder, refs = ARGS
    backend == "cuda" || error("CUDA required")
    ispath(folder) && error("supply an unused output directory")
    mkpath(folder)
    name, pin = last(CASES)
    spec = inputs_for(joinpath(root, name), pin)
    digest = read(joinpath(refs, name * ".sha256"), String)
    reference = check_native_loop(folder, "whole", spec, digest, nothing)
    for strategy in ("mask", "intensity", "endpoints")
        check_native_loop(folder, strategy, spec, digest, reference)
    end
end
