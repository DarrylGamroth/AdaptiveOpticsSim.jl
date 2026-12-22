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
        # Switching the layout must reuse the same kernel argument types.
        native = Optics._hadamard_layout(h)
        transposed = Optics._hadamard_layout(transpose(h))
        @test typeof(native) === typeof(transposed)
        @test native === (h, false)
        @test transposed === (h, true)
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
        @test isnothing(Provider._tune_ffts[])
    end
end

@testset "Persisted CUDA FFT choices" begin
    mktempdir() do dir
        path = joinpath(dir, "fft.tsv")
        backend = Backends.CUDABackend()
        prepare(a) = Optics._prepare_fresnel_fft(a)
        cached(f) = Backends.with_fft_tuning(f, backend; cache_path=path)
        a = CUDA.ones(ComplexF32, 64, 64)
        @test_throws ErrorException cached() do
            prepare(a)
            error("interrupted first save")
        end
        @test isempty(readdir(dir))
        first_plan = cached(() -> prepare(a))
        original = read(path, String)
        @test length(readlines(path)) == 2
        @test occursin(Provider._fft_key(a), original)
        @test Provider._fft_key(a) != Provider._fft_key(CUDA.ones(ComplexF64, 64, 64))
        b = CUDA.ones(ComplexF32, 65, 65)
        @test_throws ErrorException cached() do
            prepare(b)
            error("interrupted update")
        end
        @test read(path, String) == original
        # Force each recorded decision, including the slower candidate.
        for axes in (true, false)
            choices = Provider._read_choices(path)
            choices.axes[Provider._fft_key(a)] = axes
            Provider._save_choices(path, choices)
            result = cached() do
                fft = prepare(a)
                @test !Provider._tune_ffts[].changed[]
                return fft
            end
            @test Provider._uses_axes(result) == axes
            @test result !== first_plan
            @test all(isone, Array(a))
        end
        cached(() -> prepare(b))
        @test length(readlines(path)) == 3
        stale = replace(read(path, String), "fresnel-pair-v2" => "fresnel-pair-v1")
        write(path, stale)
        cached(() -> prepare(a))
        @test length(readlines(path)) == 4
        @test readdir(dir) == [basename(path)]
        for invalid in ("unrelated", Provider._fft_header * "\nkey\tbogus\n",
                Provider._fft_header * "\nkey\tnative\nkey\taxes\n")
            write(path, invalid)
            @test_throws ArgumentError cached(() -> error("must reject invalid file"))
            @test read(path, String) == invalid
        end
        @test_throws ArgumentError Backends.with_fft_tuning(identity, backend; cache_path=dir)
    end
end

end
