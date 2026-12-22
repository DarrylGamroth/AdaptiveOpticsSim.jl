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
    key = Provider._pyramid_key(batch.field_stack, points, n)
    choice = choices.axes[key]
    hit = capture_rate(cached(), source, device, rate.values, PyramidOpticalFrontEnd)
    function forced(layout)
        choices.axes[key] = layout
        Provider._save_choices(path * ".forced", choices)
        sensor = Backends.with_fft_tuning(() -> build(gpu), Backends.CUDABackend();
            cache_path=path * ".forced")
        return capture_rate(sensor, source, device, rate.values, PyramidOpticalFrontEnd)
    end
    build_graph() = prepare_rate_graph(build(gpu), source, device, PyramidOpticalFrontEnd)
    step!(owner) = replay!(owner.captured, owner.context)
    limit = T === Float32 ? 3e-5 : 2e-12
    error(owner) = norm(Array(owner.values) - rate.values) / norm(rate.values)
    valid(owner) = error(owner) < limit
    search() = Backends.prepare_fft_graph(build_graph, step!, valid, Backends.CUDABackend();
        cache_path=path, graph_key="pyramid-$T-$n-$points")
    miss = @timed search()
    saved = @timed search()
    graph = saved.value
    step!(graph)
    @test valid(graph)
    step!(graph)
    @test @allocated(step!(graph)) == 0
    @test CUDA.@allocated(step!(graph)) == 0
    graph_batch = WavefrontSensors.pyramid_propagation_workspace(graph.sensor).modulation_batch
    storage = WavefrontSensors._pyramid_fft_storage(graph_batch.fft_workspace)
    graph_layout = storage.callbacks === :none ? storage.layout : storage.callbacks
    trials = (forced(false), forced(true), forced(Provider.PackedColumns), hit)
    if Provider._supports_mask_store(key)
        fused = forced(Provider.FusedMask)
        ws = WavefrontSensors.pyramid_propagation_workspace(fused.sensor)
        @test WavefrontSensors._pyramid_batch_storage(ws.modulation_batch).callbacks !== :none
        trials = (trials..., fused)
    end
    times = replay_medians((trials..., graph))
    length(trials) == 4 && insert!(times, 5, NaN)
    println(join((T, n, size(batch.field_stack, 1), points, batch.batch_size,
        Provider._layout_name(choice), graph_layout, times..., 1e3miss.time, 1e3saved.time,
        max(error(graph), maximum(trial.err for trial in trials))), ','))
end

println("type,pupil,side,points,batch,operator,graph,native_us,axes_us,packed_us,hit_us,fused_us,graph_us,miss_ms,hit_ms,error")
mktempdir() do dir
    for T in (Float32, Float64), (n, points) in ((16, 4), (32, 4), (64, 8), (128, 12))
        compare(T, n, points, joinpath(dir, "choices"))
    end
    for T in (Float32, Float64)
        compare(T, 288, 4, joinpath(dir, "choices"))
        compare(T, 512, 2, joinpath(dir, "choices"))
    end
    compare(Float64, 240, 4, joinpath(dir, "choices"))
    compare(Float32, 160, 8, joinpath(dir, "choices"))
    compare(Float32, 192, 16, joinpath(dir, "choices"))
    compare(Float32, 240, 24, joinpath(dir, "choices"))
end
