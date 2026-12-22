using AdaptiveOpticsSim, AdaptiveOpticsSim.Optics, AdaptiveOpticsSim.WavefrontSensors
using LinearAlgebra, Statistics, Test
import CUDA
const Provider = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimCUDAExt)
CUDA.allowscalar(false)
BLAS.set_num_threads(1)
Backends.set_fft_provider_threads!(1)

function replay!(captured, context)
    Backends._with_prepared_device_execution_context(context) do
        Backends._launch_prepared_device_graph!(captured, context)
        Backends._synchronize_context_blocking!(context)
    end
    return nothing
end

function prepare_rate_graph(sensor, source, pupil, frontend)
    front = frontend(sensor, source)
    rate = photon_rate_map(front, pupil)
    prepared = prepare_wfs_optics(front, pupil, rate)
    context = Backends._prepare_device_execution_context(rate.values)
    CUDA.synchronize()
    captured = Backends._with_prepared_device_execution_context(context) do
        WavefrontSensors.enqueue_wfs_optical_products!(rate, pupil, prepared)
        Backends._synchronize_context_blocking!(context)
        Backends._capture_prepared_device_graph(context) do
            WavefrontSensors.enqueue_wfs_optical_products!(rate, pupil, prepared)
        end
    end
    return (; prepared, sensor, captured, context, values=rate.values)
end

function capture_rate(sensor, source, pupil, expected, frontend)
    owner = prepare_rate_graph(sensor, source, pupil, frontend)
    (; captured, context) = owner
    GC.@preserve owner begin
        replay!(captured, context)
        actual = Array(owner.values)
        err = norm(actual - expected) / norm(expected)
        @test err < (eltype(actual) === Float32 ? 3e-5 : 2e-12)
        # Warm again after host readback before checking steady-state replay.
        replay!(captured, context)
        for _ in 1:3
            @test @allocated(replay!(captured, context)) == 0
            @test CUDA.@allocated(replay!(captured, context)) == 0
        end
        return (; owner..., err)
    end
end

function rate_inputs(T, n)
    source = Source(band=:custom, wavelength=T(0.75e-6), photon_irradiance=T(10), T=T)
    function inputs(backend)
        tel = Telescope(resolution=n, diameter=T(8), T=T, backend=backend)
        pupil = PupilFunction(tel; T=T, backend=backend)
        copyto!(pupil.opd, [T(4e-8 * sinpi((i + 2j) / n)) for i in 1:n, j in 1:n])
        return tel, pupil
    end
    cpu, host = inputs(Backends.CPUBackend())
    gpu, device = inputs(Backends.CUDABackend())
    return source, cpu, host, gpu, device
end

function replay_medians(trials)
    times = zeros(length(trials), 33)
    # Rotate order across rounds to distribute clock and load changes.
    for round in axes(times, 2), offset in 0:(length(trials) - 1)
        index = mod1(round + offset, length(trials))
        trial = trials[index]
        times[index, round] = 1e6 * @elapsed replay!(trial.captured, trial.context)
    end
    return median.(eachrow(times))
end
