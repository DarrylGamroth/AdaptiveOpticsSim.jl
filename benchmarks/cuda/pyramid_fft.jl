include("sensor_replay.jl")

if "--mathdx" in ARGS
    import MathDx
    @test pkgversion(MathDx) >= v"0.1.2"
    @test !isnothing(Provider._mathdx())
end

function kernel_count(graph)
    driver = CUDA.CUDACore
    count = Ref{Csize_t}(0)
    driver.cuGraphGetNodes(graph, C_NULL, count)
    nodes = Vector{driver.CUgraphNode}(undef, count[])
    driver.cuGraphGetNodes(graph, nodes, count)
    kernels = 0
    for node in nodes
        kind = Ref{driver.CUgraphNodeType}()
        driver.cuGraphNodeGetType(node, kind)
        if kind[] == driver.CU_GRAPH_NODE_TYPE_KERNEL
            kernels += 1
        elseif kind[] == driver.CU_GRAPH_NODE_TYPE_GRAPH
            child = Ref{driver.CUgraph}(C_NULL)
            driver.cuGraphChildGraphNodeGetGraph(node, child)
            kernels += kernel_count(child[])
        end
    end
    return kernels
end

function compare(T, n, points, path; pupil_samples=div(n, 4))
    # Release previous graph owners outside the setup and replay timings.
    GC.gc(true)
    CUDA.reclaim()
    source, cpu, host, gpu, device = rate_inputs(T, n)
    build(tel) = PyramidWFS(tel; pupil_samples, diffraction_padding=4,
        modulation=T(0.7), modulation_points=points, phase_mask_rotation_rad=T(0.17), T=T)
    front = PyramidOpticalFrontEnd(build(cpu), source)
    rate = photon_rate_map(front, host)
    form_wfs_optical_products!(rate, host, prepare_wfs_optics(front, host, rate))
    cached() = Backends.with_fft_tuning(() -> build(gpu), Backends.CUDABackend(); cache_path=path)
    setup = @timed cached()
    sensor = setup.value
    batch = WavefrontSensors.pyramid_propagation_workspace(sensor).modulation_batch
    choices = Provider._read_choices(path)
    key = Provider._pyramid_key(batch.field_stack, points, n)
    choice = choices.axes[key]
    reuse = @timed cached()
    hit = capture_rate(reuse.value, source, device, rate.values, PyramidOpticalFrontEnd)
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
    graph_layout = storage.layout === :cufftdx || storage.callbacks === :none ?
        storage.layout : storage.callbacks
    trials = (forced(false), forced(true), forced(Provider.PackedColumns), hit)
    if Provider._supports_mask_store(key)
        fused = forced(Provider.FusedMask)
        ws = WavefrontSensors.pyramid_propagation_workspace(fused.sensor)
        @test WavefrontSensors._pyramid_batch_storage(ws.modulation_batch).callbacks !== :none
        trials = (trials..., fused)
    end
    function forced_dx(layout)
        trial = forced(layout)
        trial_batch = WavefrontSensors.pyramid_propagation_workspace(trial.sensor).modulation_batch
        @test trial_batch.fft_workspace isa Provider.DxWorkspace
        return trial
    end
    if "--mathdx" in ARGS
        @test Provider._supports_mask_store(key)
        trials = (trials..., forced(Provider.FusedMaskEndpoints))
        layouts = Provider._packed_layouts(key)
        if Provider.DxSingle in layouts
            trials = (trials..., forced_dx(Provider.DxSingle))
        end
        if Provider.DxFour in layouts
            trials = (trials..., forced_dx(Provider.DxFour))
        end
    end
    times = replay_medians((trials..., graph))
    length(trials) == 4 && insert!(times, 5, NaN)
    if "--mathdx" in ARGS
        # Keep columns aligned when descriptor screening skips a candidate.
        for index in (length(trials) + 1):8
            insert!(times, index, NaN)
        end
    end
    setup_ms = "--mathdx" in ARGS ? (1e3setup.time, 1e3reuse.time) : ()
    kernels = "--mathdx" in ARGS ?
        map(i -> i <= length(trials) ? kernel_count(trials[i].captured.graph) : NaN, (1, 6, 7)) : ()
    println(join((T, n, size(batch.field_stack, 1), points, batch.batch_size,
        Provider._layout_name(choice), graph_layout, times..., 1e3miss.time, 1e3saved.time, setup_ms...,
        kernels...,
        max(error(graph), maximum(trial.err for trial in trials))), ','))
    flush(stdout)
end

extra = "--mathdx" in ARGS ? "endpoints_us,dx1_us,dx4_us," : ""
setup_columns = "--mathdx" in ARGS ? "operator_miss_ms,operator_hit_ms,native_kernels,endpoints_kernels,dx1_kernels," : ""
println("type,pupil,side,points,batch,operator,graph,native_us,axes_us,packed_us,hit_us,fused_us,$(extra)graph_us,miss_ms,hit_ms,$(setup_columns)error")
mktempdir() do dir
    if "--mathdx" in ARGS
        if "--controls" in ARGS
            for T in (Float32, Float64)
                compare(T, 250, 4, joinpath(dir, "choices"); pupil_samples=50)
                compare(T, 192, 4, joinpath(dir, "choices"))
                compare(T, 256, 4, joinpath(dir, "choices"))
            end
            return
        end
        for T in (Float32, Float64), (n, points) in ((64, 8), (240, 4), (288, 4))
            compare(T, n, points, joinpath(dir, "choices"))
        end
        compare(Float32, 256, 8, joinpath(dir, "choices"))
        compare(Float32, 240, 24, joinpath(dir, "choices"))
        return
    end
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
