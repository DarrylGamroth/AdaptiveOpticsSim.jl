# Run once per fresh process with an isolated CUDA_CACHE_PATH set before launch.
using CUDA, LinearAlgebra, Statistics, Test
import AdaptiveOpticsSim.Backends as B

function pair!(a, f, b)
    B.enqueue_fft_plan!(a, f)
    B.enqueue_fft_plan!(a, b)
    CUDA.synchronize()
end

function replay(label)
    CUDA.allowscalar(false)
    input = [ComplexF32(cispi(i / 33 - j / 41)) for i in 1:640, j in 1:640]
    a = CuArray(input)
    CUDA.synchronize()
    # Include first cuFFT use and any Julia specialization inside setup.
    setup = @elapsed begin
        f = B._prepare_inplace_fft(B.plan_fft_backend!(a))
        b = B._prepare_inplace_fft(B.plan_ifft_backend!(a))
        CUDA.synchronize()
    end
    first_call = @elapsed pair!(a, f, b)
    times = [(@elapsed pair!(a, f, b)) * 1e6 for _ in 1:31]
    err = norm(Array(a) - input) / norm(input)
    @test err < 5e-5
    println(join((label, 1e3setup, 1e3first_call, minimum(times), median(times),
        maximum(times), err), ','))
end

replay(only(ARGS))
