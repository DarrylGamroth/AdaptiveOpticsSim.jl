include("sensor_replay.jl")

function compare(T, n, path)
    source, cpu, host, gpu, device = rate_inputs(T, n)
    build(tel) = BiOEdgeWFS(tel; pupil_samples=div(n, 4), diffraction_padding=4, T)
    front = BiOEdgeOpticalFrontEnd(build(cpu), source)
    rate = photon_rate_map(front, host)
    form_wfs_optical_products!(rate, host, prepare_wfs_optics(front, host, rate))
    trial(sensor) = capture_rate(sensor, source, device, rate.values, BiOEdgeOpticalFrontEnd)
    cached() = Backends.with_fft_tuning(() -> build(gpu), Backends.CUDABackend(); cache_path=path)
    sensor = cached()
    ws = WavefrontSensors.bi_o_edge_propagation_workspace(sensor)
    choices = Provider._read_choices(path)
    keys = map((Backends.plan_fft_backend!, Backends.plan_ifft_backend!)) do planner
        Provider._fft_key(ws.focal_field, Provider._plane_key(planner))
    end
    layouts = map(key -> choices.axes[key] ? "axes" : "native", keys)
    hit = trial(cached())
    function forced(axes)
        for key in keys
            choices.axes[key] = axes
        end
        Provider._save_choices(path, choices)
        return trial(cached())
    end
    trials = (trial(build(gpu)), forced(false), forced(true), hit)
    times = replay_medians(trials)
    println(join((T, n, size(ws.focal_field, 1), layouts..., times...,
        maximum(t.err for t in trials)), ','))
end

println("type,pupil,side,forward,inverse,default_us,native_us,axes_us,hit_us,error")
mktempdir() do dir
    for T in (Float32, Float64), n in (16, 32, 64, 128)
        compare(T, n, joinpath(dir, "choices"))
    end
end
