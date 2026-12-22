include("sensor_replay.jl")
import FFTW, Random

function stack_case(T, planes)
    host = randn(Random.Xoshiro(417), Complex{T}, 64, 64, planes)
    input = CUDA.CuArray(host)
    function build()
        values = similar(input)
        plan = Backends._plan_workspace_fft!(Backends.plan_fft_backend!, values, (1, 2))
        context = Backends._prepare_device_execution_context(values)
        function submit!()
            copyto!(values, input)
            Backends.enqueue_fft_plan!(values, plan)
        end
        CUDA.synchronize()
        captured = Backends._with_prepared_device_execution_context(context) do
            submit!()
            Backends._synchronize_context_blocking!(context)
            Backends._capture_prepared_device_graph(submit!, context)
        end
        return (; values, input, plan, captured, context)
    end
    return build, FFTW.fft(host, (1, 2))
end

function sensor_case(T, n, pyramid)
    source, cpu, host, gpu, device = rate_inputs(T, n)
    sensor(tel) = pyramid ?
        PyramidWFS(tel; pupil_samples=div(n, 4), diffraction_padding=4,
            modulation=T(0.7), modulation_points=4, phase_mask_rotation_rad=T(0.17), T) :
        BiOEdgeWFS(tel; pupil_samples=div(n, 4), diffraction_padding=4, T)
    frontend = pyramid ? PyramidOpticalFrontEnd : BiOEdgeOpticalFrontEnd
    front = frontend(sensor(cpu), source)
    rate = photon_rate_map(front, host)
    form_wfs_optical_products!(rate, host, prepare_wfs_optics(front, host, rate))
    build() = prepare_rate_graph(sensor(gpu), source, device, frontend)
    return build, rate.values
end

run!(owner) = replay!(owner.captured, owner.context)
axis(plan) = plan isa Provider.AxisCuFFT ? "A" : "N"
function layout(owner)
    hasproperty(owner, :plan) && return axis(owner.plan)
    if owner.sensor isa BiOEdgeWFS
        ws = WavefrontSensors.bi_o_edge_propagation_workspace(owner.sensor)
        return axis(ws.fft_plan.plan) * axis(ws.ifft_plan.plan)
    end
    batch = WavefrontSensors.pyramid_propagation_workspace(owner.sensor).modulation_batch
    if batch.fft_workspace isa Provider.PackedForwardWorkspace
        return isnothing(batch.fft_workspace.store) ? "P" : "F"
    end
    return batch.fft_workspace isa WavefrontSensors.PyramidTransposeFFTWorkspace ? "A" : "N"
end

function check(owner, error, limit)
    run!(owner)
    @test @allocated(run!(owner)) == 0
    @test CUDA.@allocated(run!(owner)) == 0
    err = error(owner)
    @test err < limit
    return err
end

function compare(name, T, build, expected, dir)
    backend = Backends.CUDABackend()
    limit = T === Float32 ? 3e-5 : 2e-12
    error(owner) = norm(Array(owner.values) - expected) / norm(expected)
    valid(owner) = error(owner) < limit
    path = joinpath(dir, name * string(T))
    search(file) = Backends.prepare_fft_graph(build, run!, valid, backend;
        cache_path=file, graph_key=name)
    native = Provider._build_fft_graph(build, Dict{String,Bool}()).owner
    operator = Backends.with_fft_tuning(build, backend)
    search(nothing) # warm capture, validation, replay and comparison code
    search(path * ".warm")
    search(path * ".warm")
    GC.gc(true)
    CUDA.synchronize()
    miss = @timed search(path)
    hit = @timed search(path)
    trials = (native, operator, miss.value, hit.value)
    @test layout(miss.value) == layout(hit.value)
    err = maximum(t -> check(t, error, limit), trials)
    times = replay_medians(trials)
    println(join((name, T, layout(operator), layout(hit.value), times...,
        1e3miss.time, 1e3hit.time, err), ','))
end

println("case,type,operator,graph,native_us,operator_us,graph_us,hit_us,search_ms,hit_ms,error")
mktempdir() do dir
    for T in (Float32, Float64)
        for count in (4, 16)
            compare("stack64x$count", T, stack_case(T, count)..., dir)
        end
        for n in (16, 32, 64)
            compare("edge$(4n)", T, sensor_case(T, n, false)..., dir)
        end
        compare("pyramid64", T, sensor_case(T, 16, true)..., dir)
    end
end
