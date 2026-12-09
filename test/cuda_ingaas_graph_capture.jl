# Run explicitly in a project containing CUDA and this checkout:
# JULIA_NUM_THREADS=1 julia --startup-file=no --project=<environment> test/cuda_ingaas_graph_capture.jl
using Test
using AdaptiveOpticsSim
using AdaptiveOpticsSim.Optics
using AdaptiveOpticsSim.Backends
using AdaptiveOpticsSim.Detectors
using AdaptiveOpticsSim.AlgorithmGraphs
using CUDA
using LinearAlgebra

CUDA.allowscalar(false)
BLAS.set_num_threads(1)
Backends.set_fft_provider_threads!(1)

function cuda_ingaas_definition(rate; kwargs...)
    config = merge((rows=size(rate, 1), columns=size(rate, 2),
            pixel_sampling_m=(12e-6, 14e-6), spectral_channel=:capture_test_band,
            exposure_duration_s=0.125, quantum_efficiency=0.5, gain=2,
            rng_seed=0x1984, photon_rate_schema="test.ingaas.cuda-photon-rate.f32/1",
            frame_schema="test.ingaas.cuda-frame.f32/1", photon_noise=false),
        (; kwargs...))
    return algorithm_graph((ingaas_detector_acquisition_node(:detector; config...),);
        name=:cuda_ingaas_capture,
        inputs=(graph_input(:rate, :detector => :photon_rate, rate),),
        outputs=(graph_output(:frame, :detector => :frame),))
end

function compare_cuda_ingaas_capture(rate, target; stochastic=false, kwargs...)
    definition = cuda_ingaas_definition(rate; kwargs...)
    stream = prepare_algorithm_graph(definition; target, execution=StreamGraphExecution())
    captured = prepare_algorithm_graph(definition; target, execution=CapturedGraphExecution())
    @test captured_graph_node_count(captured) == 1
    owner = AlgorithmGraphs.prepared_graph_node(captured, Val(:detector))
    @test owner.prepared.detector.params.sensor isa InGaAsSensor
    @test AlgorithmGraphs.graph_node_capture_capability(owner) isa
        AlgorithmGraphs.GraphNodeCaptureSafe
    initial_rate = Array(rate)
    first_frame = nothing
    first_draw = UInt64(0)
    for frame_index in 1:2
        if frame_index == 2
            copyto!(rate, 1.75f0 .* initial_rate)
            CUDA.synchronize() # Caller publishes input before retained graph streams read it.
        end
        step_graph!(stream)
        step_graph!(captured)
        expected = Array(graph_output(stream, Val(:frame)))
        actual = Array(graph_output(captured, Val(:frame)))
        @test actual ≈ expected rtol=2e-5 atol=1e-6
        @test all(isfinite, actual)
        @test size(actual) == size(initial_rate)
        draw = only(Array(owner.rng.state.draw_sequence))
        if frame_index == 1
            first_frame = actual
            first_draw = draw
        else
            @test actual != first_frame
            if stochastic
                @test draw > first_draw > 0
            else
                @test draw == first_draw == 0
            end
        end
    end
    copyto!(rate, initial_rate)
    CUDA.synchronize()
    reset_graph!(stream)
    reset_graph!(captured)
    @test all(iszero, Array(graph_output(captured, Val(:frame))))
    @test only(Array(owner.rng.state.draw_sequence)) == 0
    step_graph!(stream)
    step_graph!(captured)
    @test Array(graph_output(captured, Val(:frame))) == first_frame
    @test Array(graph_output(captured, Val(:frame))) ≈
        Array(graph_output(stream, Val(:frame))) rtol=2e-5 atol=1e-6
    return nothing
end

@testset "CUDA InGaAs stream acquisition storage and allocations" begin
    for T in (Float32, Float64)
        host_rate = reshape(T.(0:322), 17, 19)
        rate = CuArray(host_rate)
        target = compute_device(rate)
        graph = prepare_algorithm_graph(cuda_ingaas_definition(rate; T);
            target, execution=StreamGraphExecution())
        owner = AlgorithmGraphs.prepared_graph_node(graph, Val(:detector))
        detector = Detectors.detector_acquisition_detector(owner.prepared)
        bin_buffer = detector.workspace.bin_buffer
        frame = output_frame(detector)
        output = graph_output(graph, Val(:frame))

        step_graph!(graph)
        @test Array(bin_buffer) == host_rate .* T(0.0625)
        @test Array(frame) == Array(output) == host_rate .* T(0.125)
        fill!(output, T(-1))
        @test Array(frame) == host_rate .* T(0.125)

        host_rate .*= T(2)
        AlgorithmGraphs.copyto_graph_input!(graph, :rate, host_rate)
        step_graph!(graph)
        stats = CUDA.CUDACore.alloc_stats
        device_allocations = stats.alloc_count
        for _ in 1:8
            step_graph!(graph)
        end
        @test stats.alloc_count == device_allocations
        @test graph_step_sequence(graph) == 10
        @test detector.workspace.bin_buffer === bin_buffer
        @test output_frame(detector) === frame
        @test graph_output(graph, Val(:frame)) === output
        @test Array(rate) == host_rate
        @test Array(bin_buffer) == host_rate .* T(0.0625)
        @test Array(frame) == Array(output) == host_rate .* T(0.125)

        reset_graph!(graph)
        @test graph_step_sequence(graph) == 0
        @test all(iszero, Array(frame)) && all(iszero, Array(output))
        step_graph!(graph)
        @test Array(output) == host_rate .* T(0.125)
    end
end

@testset "CUDA InGaAs stream with unaligned photon rate" begin
    host_rate = reshape(Float32.(1:12), 3, 4)
    bytes = Vector{UInt8}(undef, sizeof(host_rate) + 1)
    bytes[1] = 0
    copyto!(bytes, 2, reinterpret(UInt8, vec(host_rate)), 1, sizeof(host_rate))
    storage = CuArray(bytes)
    CUDA.synchronize()
    GC.@preserve storage begin
        address = reinterpret(CUDA.CuPtr{Float32}, pointer(storage, 2))
        rate = unsafe_wrap(CuArray, address, size(host_rate))
        target = compute_device(rate)
        graph = prepare_algorithm_graph(cuda_ingaas_definition(rate);
            target, execution=StreamGraphExecution())
        step_graph!(graph)
        @test Array(graph_output(graph, Val(:frame))) == host_rate .* 0.125f0
    end
end

@testset "CUDA InGaAs acquisition graph capture" begin
    rate = CuArray(reshape(Float32.(10:57), 8, 6))
    target = compute_device(rate)
    compare_cuda_ingaas_capture(rate, target) # Null glow and deterministic acquisition.
    compare_cuda_ingaas_capture(rate, target;
        stochastic=true, photon_noise=true, readout_noise=true, readout_noise_e=0.7)
    compare_cuda_ingaas_capture(rate, target;
        stochastic=true, photon_noise=true, readout_noise=true, readout_noise_e=0.7,
        dark_current_e_per_pixel_s=2, glow_e_per_pixel_s=3,
        bits=10, full_well_e=100)
    for unsupported in ((persistence_model=ExponentialPersistence(0.1, 0.5),),
            (nonlinearity_model=SaturatingFrameNonlinearity(0.01),),
            (bits=32, full_well_e=100))
        definition = cuda_ingaas_definition(rate; unsupported...)
        @test_throws AlgorithmGraphError prepare_algorithm_graph(definition;
            target, execution=CapturedGraphExecution())
    end
end
