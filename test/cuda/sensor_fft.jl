module CUDASensorFFTTests

using AdaptiveOpticsSim, AdaptiveOpticsSim.Optics, AdaptiveOpticsSim.WavefrontSensors
using Random, Test
import CUDA, FFTW
const Provider = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimCUDAExt)
CUDA.allowscalar(false)

@testset "CUDA sensor FFT replacement" begin
    mktempdir() do dir
        backend = Backends.CUDABackend()
        path = joinpath(dir, "choices")
        cached(f) = Backends.with_fft_tuning(f, backend; cache_path=path)
        rng = Xoshiro(413)
        for T in (Float32, Float64)
            tel = Telescope(resolution=16, diameter=T(8), T=T, backend=backend)
            pupil = PupilFunction(tel; T=T, backend=backend)
            sensor = BiOEdgeWFS(tel; pupil_samples=4, diffraction_padding=4, T=T)
            ws = WavefrontSensors.bi_o_edge_propagation_workspace(sensor)
            default = typeof(ws.fft_plan)
            choices = Provider._read_choices(path)
            for (side, axes) in ((96, true), (64, false), (96, true))
                values = CUDA.zeros(Complex{T}, side, side)
                for planner in (Backends.plan_fft_backend!, Backends.plan_ifft_backend!)
                    choices.axes[Provider._fft_key(values, Provider._plane_key(planner))] = axes
                end
                Provider._save_choices(path, choices)
                cached() do
                    WavefrontSensors.ensure_bi_o_edge_buffers!(sensor, side, pupil)
                    @test !Provider._tune_ffts[].changed[]
                end
                @test typeof(ws.fft_plan) === default
                @test (ws.fft_plan.plan isa Provider.AxisCuFFT) == axes
                @test (ws.ifft_plan.plan isa Provider.AxisCuFFT) == axes
                input = randn(rng, Complex{T}, side, side)
                for (plan, reference) in ((ws.fft_plan, FFTW.fft(input)),
                        (ws.ifft_plan, FFTW.ifft(input)))
                    copyto!(values, input)
                    Backends.execute_fft_plan!(values, plan)
                    @test Array(values) ≈ reference rtol=(T === Float32 ? 3e-5 : 2e-12)
                end
            end
            mla = MicrolensArray(; n_lenslets=2, diffraction_padding=4, T)
            prepared = cached() do
                prepare_microlens_propagation(mla, 32; T, backend)
            end
            clone = Optics._prepare_microlens_propagation_like(prepared)
            @test typeof(clone) === typeof(prepared)
            original = Optics.microlens_propagation_workspace(prepared)
            copied = Optics.microlens_propagation_workspace(clone)
            @test copied.fft_stack !== original.fft_stack
            @test copied.fft_stack_plan.plan isa CUDA.cuFFT.CuFFTPlan
        end
    end
end

end
