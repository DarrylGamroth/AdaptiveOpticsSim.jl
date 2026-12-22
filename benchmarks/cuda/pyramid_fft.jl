include("sensor_replay.jl")

function compare(T, n, points, path)
    source, cpu, host, gpu, device = rate_inputs(T, n)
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
    hit = capture_rate(cached(), source, device, rate.values, PyramidOpticalFrontEnd)
    function forced(axes)
        choices.axes[key] = axes
        Provider._save_choices(path, choices)
        return capture_rate(cached(), source, device, rate.values, PyramidOpticalFrontEnd)
    end
    trials = (forced(false), forced(true), hit)
    native, transposed, cached_time = replay_medians(trials)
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
