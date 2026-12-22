# The fixture names belong to this prescription. SimulationFeedback itself only
# sees explicit graph ports. Keep the existing CPU controller as the reference.
function prepare_pair(system, graph)
    FG.reset!(graph)
    FG.replace_properties!(graph, "closed-loop-correction:closed" => true)
    host = C.pyramid_controller_buffers(graph)
    device = SimulationFeedback.prepare(system, graph;
        measurements=(raw=:frame,), commands=(woofer=:woofer, tweeter=:tweeter, tiptilt=:tiptilt),
        feedback=(var"constraint-feedback"=Symbol("controller-constraint-feedback"),))
    # Inspect the actual adapter selected by FilterGraphs 0.12.1 for this benchmark.
    index = findfirst(==(:reconstruction), device.controller.node_names)
    @assert occursin("CUBLASProjection", string(typeof(device.controller.nodes[index])))
    return (; system, host, device)
end

function restart!(pair)
    SimulationFeedback.reset!(pair.device)
    AG.reset_hil_boundary!(pair.system.boundary, pair.system.driver)
    FG.reset!(pair.host.graph)
    FG.replace_properties!(pair.host.graph, "closed-loop-correction:closed" => true)
    fill!(pair.host.inputs.var"constraint-feedback", 0f0)
    @assert all(x -> all(iszero, x), pair.device.commands)
end

function process_host!(host, frame)
    copyto!(host.inputs.raw, frame)
    C.pyramid_pixels!(host)
    copyto!(host.inputs.var"constraint-feedback", host.outputs.var"controller-constraint-feedback")
    return host.outputs
end

function advance!(pair, ::Val{:host})
    (; system, host) = pair
    stamp = AG.step_hil_frame_at!(system.boundary, system.driver)
    outputs = process_host!(host, AG.hil_frame_buffer(system.boundary))
    commands = AG.hil_command_buffer(system.boundary)
    for key in keys(commands)
        copyto!(commands[key], outputs[key])
    end
    AG.adopt_hil_command!(system.boundary, stamp.sequence)
    return nothing
end

function advance!(pair, ::Val{:device})
    status = SimulationFeedback.step!(pair.device).status
    @assert status isa NamedTuple && all(values(status))
    return nothing
end

# The ideal calibration boundary takes commands before exposure. Use direct
# plant ports here so both algorithms apply frame k's demand at k+1.
function advance!(pair, ::Val{:static_host})
    AG.step_graph_at!(pair.system.graph, pair.system.driver)
    outputs = process_host!(pair.host, pair.device.measurements.raw)
    for key in keys(pair.device.commands)
        copyto!(pair.device.commands[key], outputs[key])
    end
    CUDA.synchronize()
    return nothing
end

function pupil_indices(system)
    support = IC.binding_values(system.declaration, system.configured,
        get(system.declaration.document["bindings"], "pupil_amplitude",
            Dict("kind" => "pupil_support", "resolution" => "pupil_resolution")))
    return findall(!iszero, vec(support))
end

rms_nm(opd, valid) = std(Float64.(vec(opd)[valid]); corrected=false) * 1e9

function check_commands(pair, limits)
    commands = map(Array, pair.device.commands)
    for key in keys(commands)
        low, high = limits[key]
        @assert all(x -> low <= x <= high, commands[key])
    end
    return commands
end

function probes(io, pair, limits)
    (; system) = pair
    valid = pupil_indices(system)
    xy = IC.binding_values(system.declaration, system.configured,
        Dict("kind" => "pupil_coordinates", "resolution" => "pupil_resolution"))
    x, y = eachslice(xy; dims=3)
    patterns = (tiptilt=(@. 40e-9 * x - 25e-9 * y), focus=(@. 50e-9 * (2x^2 + 2y^2 - 1)),
        astigmatism=(@. 60e-9 * (x^2 - y^2)), mixed=(@. 20e-9 * sin(6x) * cos(8y) + 30e-9 * x))
    println(io, "probe,initial_nm,host_nm,device_nm")
    for (name, disturbance) in pairs(patterns)
        before = rms_nm(disturbance, valid)
        residuals = map((Val(:static_host), Val(:device))) do method
            restart!(pair)
            copyto!(AG.graph_input(system.graph, :uncompensated_opd), Float32.(disturbance))
            CUDA.synchronize()
            history = map(1:48) do frame
                advance!(pair, method)
                check_commands(pair, limits)
                rms_nm(Array(AG.graph_output(system.graph, :pupil_opd)), valid)
            end
            @assert isapprox(first(history), before; rtol=1e-5)
            return mean(history[end-7:end])
        end
        println(io, join((name, before, residuals...), ','))
        @assert maximum(residuals) < 0.8before
        @assert abs(residuals[1] - residuals[2]) < 0.05
    end
end

function matched_frames(pair, limits)
    restart!(pair)
    # Feed both controllers precisely the same camera samples, including an
    # intervening rejection. Only device commands drive these exposures.
    peak = 0.0
    dark = CUDA.zeros(UInt16, size(pair.device.measurements.raw))
    for frame in 1:128
        advance!(pair, Val(:device))
        outputs = process_host!(pair.host, pair.device.measurements.raw)
        commands = check_commands(pair, limits)
        for key in keys(commands)
            peak = max(peak, maximum(abs, outputs[key] .- commands[key]) * 1e9)
        end
        if frame == 64
            fill!(pair.host.inputs.raw, 0)
            host = FG.process!(outputs, pair.host.graph, pair.host.inputs)
            device = FG.process_device!(error, pair.device.controller, (raw=dark,))
            @assert host === device === FGA.PyramidPixelImageInsufficientFlux
            @assert map(Array, pair.device.commands) == commands
        end
    end
    @assert peak < 0.05
    return peak
end

function trajectory(pair, method, limits, steps)
    restart!(pair)
    (; system) = pair
    valid = pupil_indices(system)
    digest = SHA.SHA2_256_CTX()
    frames = map(1:steps) do frame
        advance!(pair, method)
        @assert AG.model_time_sequence(system.driver) == frame
        check_commands(pair, limits)
        if frame == 1
            SHA.update!(digest, reinterpret(UInt8, vec(Array(pair.device.measurements.raw))))
        end
        incident = Array(AG.graph_output(system.graph, :atmosphere_opd))
        SHA.update!(digest, reinterpret(UInt8, vec(incident)))
        residual = Array(AG.graph_output(system.graph, :pupil_opd))
        return (; incident=rms_nm(incident, valid), residual=rms_nm(residual, valid))
    end
    @assert all(x -> isfinite(x.residual), frames)
    tail = frames[(steps ÷ 2 + 1):end]
    residual = getproperty.(tail, :residual)
    incident = mean(x -> x.incident, tail)
    @assert 0 < mean(residual) < incident
    return (; incident, residual=mean(residual), p95=quantile(residual, 0.95),
        worst=maximum(residual), digest=bytes2hex(SHA.digest!(digest)))
end

function measure(pair, method, steps)
    restart!(pair)
    for _ in 1:64
        advance!(pair, method)
    end
    CUDA.synchronize()
    times = map(1:steps) do _
        start = time_ns()
        advance!(pair, method)
        CUDA.synchronize()
        return (time_ns() - start) * 1e-6
    end
    @assert AG.model_time_sequence(pair.system.driver) == steps + 64
    return (; median=median(times), p95=quantile(times, 0.95), worst=maximum(times))
end

function compare_seed(io, pair, limits, seed, order)
    peak = matched_frames(pair, limits)
    methods = isodd(order) ? (:host, :device) : (:device, :host)
    results = map(method -> trajectory(pair, Val(method), limits, 512), methods)
    @assert results[1].digest == results[2].digest
    @assert abs(results[1].residual - results[2].residual) < 1
    for (method, metrics) in zip(methods, results)
        latency = measure(pair, Val(method), 512)
        println(io, join((seed, method, peak, values(metrics)..., values(latency)...), ','))
        flush(io)
    end
    return first(results).digest
end
