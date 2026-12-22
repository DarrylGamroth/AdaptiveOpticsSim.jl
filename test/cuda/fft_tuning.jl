module CUDAFFTTuningTests

using AdaptiveOpticsSim, AdaptiveOpticsSim.Optics, LinearAlgebra, Random, Test
import CUDA

const Provider = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimCUDAExt)

@testset "CUDA FFT tuning" begin
    CUDA.allowscalar(false)
    # An isolated long trial must not decide the choice.
    for (a, b, expected) in ((1, 2, false), (2, 1, true), (1, 1, false))
        visits = Symbol[]
        function trial!(id)
            push!(visits, id)
            length(visits) == 1 && return 100
            return id === :native ? a : b
        end
        @test Provider._choose_fft!(trial!, :native, :axes) == expected
        @test visits[1:4] == [:native, :axes, :axes, :native]
        @test count(==(:axes), visits) == count(==(:native), visits) == 7
    end
    for T in (ComplexF32, ComplexF64), n in (31, 128)
        rng = Xoshiro(399)
        input = randn(rng, T, n, n)
        transfer = cispi.(randn(rng, real(T), n, n))
        dest = CUDA.CuArray(input)
        h = CUDA.CuArray(transfer)
        default() = Optics._prepare_fresnel_fft(dest)
        @test default() isa Optics._NativeFresnelFFT
        picked = Backends.with_fft_tuning(default, Backends.CUDABackend())
        @test Array(dest) == input
        @test default() isa Optics._NativeFresnelFFT
        for fft in (picked, Provider._axis_fresnel_fft(dest), default())
            for sign in (-1, 1)
                copyto!(dest, sign .* input)
                Optics._enqueue_fresnel!(dest, h, fft)
                expected = Backends.FFTW.ifft(Backends.FFTW.fft(sign .* input) .* transfer)
                @test Array(dest) ≈ expected rtol=(T === ComplexF32 ? 3e-5 : 2e-12)
            end
            @test Array(h) == transfer
        end
        @test_throws ErrorException Backends.with_fft_tuning(Backends.CUDABackend()) do
            error("interrupted preparation")
        end
        @test !Provider._tune_ffts[]
    end
end

end
