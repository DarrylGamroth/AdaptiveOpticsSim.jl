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

if !Sys.isapple() && Backends.FFTW.fftw_provider == "fftw"
    @testset "Persistent measured FFT planning" begin
        mktempdir() do dir
            path = joinpath(dir, "optics.wisdom")
            @test_throws ErrorException Backends.with_measured_ffts(; wisdom_path=path) do
                error("interrupted first preparation")
            end
            @test isempty(readdir(dir))
            inputs = (ones(ComplexF32, 13, 11), ones(ComplexF64, 13, 11))
            plans = Backends.with_measured_ffts(; wisdom_path=path) do
                map(Backends.plan_fft_backend!, inputs)
            end
            saved = read(path)
            @test !isempty(saved)
            for (plan, input) in zip(plans, inputs)
                @test all(isone, input)
                expected = zeros(eltype(input), size(input))
                expected[1] = length(input)
                @test plan * input ≈ expected
            end
            @test_throws ErrorException Backends.with_measured_ffts(; wisdom_path=path) do
                error("interrupted update")
            end
            @test read(path) == saved
            @test Backends.with_measured_ffts(() -> :ready; wisdom_path=path) === :ready
            @test readdir(dir) == [basename(path)]
            @test_throws ArgumentError Backends.with_measured_ffts(identity; wisdom_path=dir)
            write(path, "invalid")
            @test_throws ArgumentError Backends.with_measured_ffts(; wisdom_path=path) do
                error("must reject invalid wisdom before running")
            end
            @test read(path, String) == "invalid"
        end
    end
end

@testset "FFTW worker policy at startup" begin
    @test Backends.fftw_threading() === :default
    @test_throws ArgumentError Backends.configure_fftw_threading!(:unknown)
    @test_throws ArgumentError Backends.configure_fftw_threading!(:native)
    @test Backends.configure_fftw_threading!(:default) === :default
    if Backends._native_fftw()
        # Never change the worker callback of this test process.
        script = joinpath(@__DIR__, "..", "native_fftw.jl")
        project = dirname(Base.active_project())
        julia = `$(Base.julia_cmd()) --project=$project --startup-file=no --threads=2,0`
        @test success(`$julia --code-coverage=none --track-allocation=none $script`)
    end
end
