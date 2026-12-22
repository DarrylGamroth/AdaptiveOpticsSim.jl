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

@testset "Packed forward transform restores physical axes at detection" begin
    W = WavefrontSensors
    style = Backends.execution_style(CUDA.zeros(ComplexF32, 1, 1))
    facts = (; capability=v"8.6", l2_bytes=5 * 1024^2)
    select(device, n, width, points) =
        Provider._pyramid_preference(style, device, n, points, width).fft
    policy = select(facts, 960, 240, 24)
    @test policy isa Provider.PackedForwardPyramidFFT
    @test select(facts, 960, 239, 24) === style
    @test select(facts, 960, 240, 23) === style
    @test select(facts, 961, 240, 24) === style
    @test select(merge(facts, (; capability=v"8.9")), 960, 240, 24) === style
    @test select(merge(facts, (; l2_bytes=4 * 1024^2)), 960, 240, 24) === style
    @test Backends.with_fft_tuning(Backends.CUDABackend()) do
        field = CUDA.zeros(ComplexF32, 32, 32)
        W._pyramid_fft_layout(policy, field, 3, 3 * sizeof(field)) isa Provider.TunedPyramidFFT
    end

    rng = Xoshiro(427)
    for (n, width) in ((32, 8), (35, 12))
        count = 3
        field = CUDA.zeros(ComplexF32, n, n)
        batch = W._pyramid_batch_workspace(field, (; count, fft=policy),
            CUDA.zeros(ComplexF32, width, width), CUDA.ones(Float32, count))
        ws = batch.fft_workspace
        @test W._pyramid_batch_storage(batch).spectrum_bytes == n * width * count * 8
        @test last(W._pyramid_modulation_batch_workspace_binding(batch)) === ws
        resized = W._resize_pyramid_modulation_batch(batch, CUDA.zeros(ComplexF32, n+2, n+2))
        @test typeof(resized) === typeof(batch)
        @test size(resized.fft_workspace.columns) == (n+2, width, count)
        @test resized.fft_workspace.columns !== ws.columns

        # An asymmetric complex mask detects a swapped or conjugated focal axis.
        input = zeros(ComplexF32, n, n, count)
        active = div(n - width, 2) .+ (1:width)
        input[active, active, :] .= randn(rng, ComplexF32, width, width, count)
        mask = randn(rng, ComplexF32, n, n)
        pupil = FFTW.ifft(FFTW.fft(input, (1, 2)) .* mask, (1, 2))
        expected = dropdims(sum(abs2, pupil; dims=3); dims=3)
        weights = W._pyramid_mask_storage(ws, field)
        W._copy_pyramid_mask!(weights, mask)
        copyto!(W._pyramid_fft_input(ws, batch.field_stack), input[:, active, :])
        fill!(batch.field_stack, ComplexF32(NaN))
        planes = W._pyramid_intensity_input!(ws, batch, weights, style,
            Backends.launch_kernel_async!, Backends.enqueue_fft_plan!)
        out = CUDA.fill(NaN32, n, n)
        destination = W._pyramid_intensity_destination(ws, out)
        for first_point in (1, 4)
            Backends.launch_kernel_async!(style, W.pyramid_modulation_batch_intensity_kernel!,
                destination, planes, inv(Float32(n*n)), first_point; ndrange=size(out))
            @test Array(out) ≈ (first_point == 1 ? expected : 2 * expected) rtol=3e-5
        end
        @test Array(parent(weights)) == permutedims(mask)
    end
end

end
