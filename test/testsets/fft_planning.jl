@testset "Scoped measured FFT planning" begin
    provider = Backends.FFTW
    workers = provider.get_num_threads()
    for T in (ComplexF32, ComplexF64), dims in ((1, 2), (2,), 1)
        values = reshape(T[complex(sin(i), cos(2i)) for i in 1:210], 7, 10, 3)
        original = copy(values)
        reference = provider.fft(original, dims)
        forward, inverse, backward = Backends.with_measured_ffts() do
            (Backends.plan_fft_backend!(values, dims),
                Backends.plan_ifft_backend!(values, dims),
                Backends.plan_bfft_backend!(values, dims))
        end
        @test values == original
        @test provider.get_num_threads() == workers
        if !Sys.isapple() && provider.fftw_provider == "fftw"
            @test forward.flags == backward.flags == provider.MEASURE
            @test inverse.p.flags == provider.MEASURE
            @test Backends.plan_fft_backend!(values, dims).flags == provider.ESTIMATE
        end
        for sign in (1, -1)
            values .= sign .* original
            @test forward * values ≈ sign .* reference
            @test inverse * values ≈ sign .* original
            values .= reference
            @test backward * values ≈ prod(size(original, d) for d in dims) .* original
        end
    end
    @test_throws ErrorException Backends.with_measured_ffts() do
        error("interrupted preparation")
    end
    if !Sys.isapple() && provider.fftw_provider == "fftw"
        flags() = Backends.plan_fft_backend!(zeros(ComplexF64, 8)).flags
        @test flags() == provider.ESTIMATE
        outside = Task(flags)
        Backends.with_measured_ffts() do
            schedule(outside)
            @test fetch(outside) == provider.ESTIMATE
            @test fetch(Threads.@spawn flags()) == provider.MEASURE
            @test Backends.with_measured_ffts(flags) == provider.MEASURE
            @test flags() == provider.MEASURE
        end
        @test flags() == provider.ESTIMATE
    end
end
