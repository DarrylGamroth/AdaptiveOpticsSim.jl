# JULIA_NUM_THREADS=1 julia --startup-file=no --project=<CUDA environment> test/cuda_external_pupil_execution.jl
using Test, AdaptiveOpticsSim, CUDA
using AdaptiveOpticsSim.AlgorithmGraphs
import AdaptiveOpticsSim.Backends
CUDA.allowscalar(false)

include("external_exposure_execution_fixture.jl")

function delayed_exposure_writer(cycles)
    start = CUDA.clock(UInt64)
    while CUDA.clock(UInt64)-start < cycles
    end
    return nothing
end

target = Backends.compute_device(CUDA.zeros(Float32,1))
test_external_exposure_pipeline(target)
test_external_pupil_validation(target)
test_external_pupil_aliased_intensity(target)
test_external_pupil_sampling_accessor(target)

writer = CUDA.CuStream(;flags=CUDA.STREAM_NON_BLOCKING)
CUDA.@cuda stream=writer delayed_exposure_writer(UInt64(0))
CUDA.synchronize(writer)
function mutate_later_exposure!(later,value,unrelated_stream)
    if unrelated_stream
        CUDA.stream!(writer) do
            CUDA.@cuda stream=writer delayed_exposure_writer(UInt64(100_000_000))
            fill!(later,value)
        end
    else
        fill!(later,value)
    end
    return nothing
end
test_external_exposure_callback_mutation(target,mutate_later_exposure!,
    () -> CUDA.synchronize(writer))

test_external_exposure_callback_failure(target)

const EXTERNAL_PUPIL_TEST_DOMAIN = ntuple(_ -> UInt8(1), 16)

function external_pupil_step_host_bytes(emit::F, owner, opd, amplitude, sequence) where {F}
    return @allocated @assert step_external_pupil!(emit, owner, opd, amplitude,
        ModelTimestamp(2 * (sequence - 1)), ModelDuration(2);
        domain=EXTERNAL_PUPIL_TEST_DOMAIN, generation=UInt64(1), sequence=UInt64(sequence))
end

@testset "CUDA external pupil emission waits for a pending detector stream" begin
    owner, _ = exposure_execution_owner(target)
    opd, amplitude = zeros(Float32, 4, 4), ones(Float32, 4, 4)
    response = owner.observations.first.response.graph
    stream = response.context.stream
    completed_at_callback = Ref(false)
    function emit(name, frame, metadata)
        name === :first && (completed_at_callback[] = CUDA.isdone(stream))
        return nothing
    end
    # The cooperative CUDA wait also services Julia timers. Warm libuv's
    # callback before a background timer first fires inside @allocated.
    wait(Timer(0))
    for sequence in 1:2:9
        external_pupil_step_host_bytes(emit, owner, opd, amplitude, sequence)
        completed_at_callback[] = false
        CUDA.@cuda stream=stream delayed_exposure_writer(UInt64(100_000_000))
        @test !CUDA.isdone(stream)
        host_bytes = external_pupil_step_host_bytes(emit, owner, opd, amplitude, sequence + 1)
        @test completed_at_callback[]
        # The first emission warms the pending wait on this stream.
        sequence == 1 || @test host_bytes == 0
    end
    @test graph_step_sequence(response) == 5
    @test all(==(4f0), Array(graph_output(response, :frame)))
end
