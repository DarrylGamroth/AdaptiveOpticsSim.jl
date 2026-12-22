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

function capture_rate(sensor, source, pupil, expected)
    front = PyramidOpticalFrontEnd(sensor, source)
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
    GC.@preserve prepared sensor begin
        replay!(captured, context)
        actual = Array(rate.values)
        err = norm(actual - expected) / norm(expected)
        @test err < (eltype(actual) === Float32 ? 3e-5 : 2e-12)
        @test @allocated(replay!(captured, context)) == 0
        @test CUDA.@allocated(replay!(captured, context)) == 0
        return (; prepared, sensor, captured, context, err)
    end
end

function compare(T, n, points, path)
    source = Source(band=:custom, wavelength=T(0.75e-6), photon_irradiance=T(10), T=T)
    function inputs(backend)
        tel = Telescope(resolution=n, diameter=T(8), T=T, backend=backend)
        pupil = PupilFunction(tel; T=T, backend=backend)
        copyto!(pupil.opd, [T(4e-8 * sinpi((i + 2j) / n)) for i in 1:n, j in 1:n])
        return tel, pupil
    end
    cpu, host = inputs(Backends.CPUBackend())
    gpu, device = inputs(Backends.CUDABackend())
    build(tel) = PyramidWFS(tel; pupil_samples=div(n, 4), diffraction_padding=4,
        modulation=T(0.7), modulation_points=points, phase_mask_rotation_rad=T(0.17), T=T)
    front = PyramidOpticalFrontEnd(build(cpu), source)
    rate = photon_rate_map(front, host)
    form_wfs_optical_products!(rate, host, prepare_wfs_optics(front, host, rate))
    cached() = Backends.with_fft_tuning(() -> build(gpu), Backends.CUDABackend(); cache_path=path)
    sensor = cached()
    batch = WavefrontSensors.pyramid_propagation_workspace(sensor).modulation_batch
    choices = Provider._read_choices(path)
    key = Provider._fft_key(batch.field_stack, "pyramid-mask-pair-v1")
    choice = choices.axes[key]
    hit = capture_rate(cached(), source, device, rate.values)
    function forced(axes)
        choices.axes[key] = axes
        Provider._save_choices(path, choices)
        return capture_rate(cached(), source, device, rate.values)
    end
    trials = (forced(false), forced(true), hit)
    times = zeros(3, 33)
    # Rotate order across rounds to distribute clock and load changes.
    for round in axes(times, 2), offset in 0:2
        index = mod1(round + offset, 3)
        trial = trials[index]
        times[index, round] = 1e6 * @elapsed replay!(trial.captured, trial.context)
    end
    native, transposed, cached_time = median.(eachrow(times))
    println(join((T, n, size(batch.field_stack, 1), points, batch.batch_size,
        choice ? "axes" : "native", native, transposed, cached_time, sizeof(batch.field_stack),
        maximum(trial.err for trial in trials)), ','))
end

println("type,pupil,side,points,batch,choice,native_us,axes_us,hit_us,spectrum_B,error")
mktempdir() do dir
    for T in (Float32, Float64), (n, points) in ((16, 4), (32, 4), (64, 8), (128, 12))
        compare(T, n, points, joinpath(dir, "choices"))
    end
end
