module CUDAPyramidFFTTests

using AdaptiveOpticsSim.Optics
using AdaptiveOpticsSim, AdaptiveOpticsSim.WavefrontSensors, Random, Test
import CUDA, FFTW
const Provider = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimCUDAExt)
CUDA.allowscalar(false)

@testset "CUDA Pyramid FFT layout selection" begin
    mktempdir() do dir
        backend = Backends.CUDABackend()
        path = joinpath(dir, "choices")
        cached(f) = Backends.with_fft_tuning(f, backend; cache_path=path)
        for T in (Float32, Float64)
            telescope = Telescope(resolution=16, diameter=T(8), T=T, backend=backend)
            function prepare()
                sensor = PyramidWFS(telescope; pupil_samples=4, diffraction_padding=4,
                    modulation=T(0.7), modulation_points=4, T=T)
                return WavefrontSensors.pyramid_propagation_workspace(sensor).modulation_batch
            end
            default = prepare()
            @test default.fft_workspace isa WavefrontSensors.NoPyramidModulationFFTWorkspace
            first_batch = cached(prepare)
            @test first_batch.batch_size == default.batch_size
            key = Provider._fft_key(first_batch.field_stack, "pyramid-mask-pair-v1")
            choices = Provider._read_choices(path)
            @test haskey(choices.axes, key)
            rng = Xoshiro(412)
            input = randn(rng, Complex{T}, size(first_batch.field_stack))
            mask = randn(rng, Complex{T}, 64, 64)
            reference = FFTW.bfft(FFTW.fft(input, (1, 2)) .* mask, (1, 2))
            for axes in (true, false)
                choices.axes[key] = axes
                Provider._save_choices(path, choices)
                batch = cached() do
                    result = prepare()
                    @test !Provider._tune_ffts[].changed[]
                    return result
                end
                @test batch.field_stack !== first_batch.field_stack
                workspace = batch.fft_workspace
                @test (workspace isa WavefrontSensors.PyramidTransposeFFTWorkspace) == axes
                copyto!(batch.field_stack, input)
                weights = CUDA.CuArray(mask)
                WavefrontSensors._pyramid_fft_mask_bfft!(workspace, batch, weights,
                    Backends.execution_style(weights), Backends.launch_kernel_async!,
                    Backends.enqueue_fft_plan!)
                @test Array(batch.field_stack) ≈ reference rtol=(T === Float32 ? 3e-5 : 2e-12)
                @test Array(weights) == mask
                resized = WavefrontSensors._resize_pyramid_modulation_batch(batch,
                    CUDA.zeros(Complex{T}, 67, 67))
                @test typeof(resized) === typeof(batch)
                @test resized.batch_size == batch.batch_size
            end
            @test typeof(prepare()) === typeof(default)
        end
    end
end

end
