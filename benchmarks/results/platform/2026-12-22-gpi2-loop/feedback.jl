# Included by qualify.jl after the standard instrument gates pass.
using SHA

# The production graph and the registered controller share one model clock.
# Measure through command adoption, before staging diagnostic arrays on the host.
function cycle!(system, controller, limits, constraints)
    start = time_ns()
    stamp = AG.step_hil_frame_at!(system.boundary, system.driver)
    image_ready = time_ns()
    copyto!(controller.inputs.raw, AG.hil_frame_buffer(system.boundary))
    C.pyramid_pixels!(controller)
    filtered = time_ns()
    commands = AG.hil_command_buffer(system.boundary)
    outputs = controller.outputs
    for key in keys(commands)
        copyto!(commands[key], outputs[key])
    end
    copyto!(controller.inputs.var"constraint-feedback", outputs.var"controller-constraint-feedback")
    AG.adopt_hil_command!(system.boundary, stamp.sequence)
    finish = time_ns()
    for key in keys(commands)
        low, high = limits[key]
        @assert all(x -> low <= x <= high, outputs[key])
    end
    clipped = sum(key -> count(!iszero, outputs[key]), constraints)
    return (; stamp.sequence, plant=(image_ready - start) * 1e-6,
        controller=(filtered - image_ready) * 1e-6, total=(finish - start) * 1e-6, clipped)
end

function rms_nm(opd, valid)
    samples = Float64.(vec(opd)[valid])
    return std(samples; corrected=false) * 1e9
end

function trajectory(system, graph, recipe, rtc, steps)
    FilterGraphs.reset!(graph)
    FilterGraphs.replace_properties!(graph, "closed-loop-correction:closed" => true)
    controller = C.pyramid_controller_buffers(graph)
    commands = AG.hil_command_buffer(system.boundary)
    limits = C.reference_command_limits(recipe, rtc, keys(commands))
    constraints = Tuple(Symbol(m["name"] * "-constraint-feedback") for m in recipe["mirrors"])
    support = IC.binding_values(system.declaration, system.configured,
        get(system.declaration.document["bindings"], "pupil_amplitude",
            Dict("kind" => "pupil_support", "resolution" => "pupil_resolution")))
    valid = findall(!iszero, vec(support))
    digest = SHA.SHA2_256_CTX()
    frames = map(1:steps) do frame
        timing = cycle!(system, controller, limits, constraints)
        @assert timing.sequence == frame
        atmosphere = Array(graph_output(system, :atmosphere_opd))
        residual = Array(graph_output(system, :pupil_opd))
        SHA.update!(digest, reinterpret(UInt8, vec(atmosphere)))
        return (; timing..., incident=rms_nm(atmosphere, valid), residual=rms_nm(residual, valid))
    end
    @assert AG.model_time_sequence(system.driver) == steps
    @assert all(x -> isfinite(x.residual), frames)
    return frames, bytes2hex(SHA.digest!(digest))
end

graph_output(system, name) = AG.graph_output(system.graph, name)

function replay(recipe, rtc, training, side, seed, steps)
    settings = deepcopy(get(recipe, "settings", Dict{String,Any}()))
    atmosphere = get!(settings, "atmosphere", Dict{String,Any}())
    atmosphere["rng_seed"] = seed
    graph = Calibration.prepare_bundle_graph(bundle(training))
    try
        system = on_grid(side) do
            IC.prepare_system(joinpath(application, recipe["simulation"]); settings,
                simulation_graph="production", target, execution)
        end
        check_grid(system, side)
        @assert system.configured["atmosphere"]["rng_seed"] == seed
        return trajectory(system, graph, recipe, rtc, steps)
    finally
        FilterGraphPipeWire.close_execution(graph)
    end
end

function benchmark(io, seeds, steps)
    recipe = Calibration.read_recipe(application)
    rtc = IC.load_rtc(joinpath(application, recipe["rtc_configuration"]))
    println(io, "seed,side,training,steps,incident_nm,residual_nm,ratio,p95_nm," *
        "max_nm,feedback_entries,plant_ms,controller_ms,total_ms,p95_ms,atmosphere_sha256")
    cases = [(side, train) for side in sides for train in unique((side, first(sides)))]
    hashes = Set{String}()
    for (index, seed) in enumerate(seeds)
        expected = nothing
        for (side, training) in circshift(cases, index - 1)
            GC.gc(true)
            backend == "cuda" && CUDA.reclaim()
            frames, digest = replay(recipe, rtc, training, side, seed, steps)
            isnothing(expected) && (expected = digest)
            @assert digest == expected
            tail = frames[(steps ÷ 2 + 1):end]
            incident = mean(x -> x.incident, tail)
            residual = getproperty.(tail, :residual)
            times = getproperty.(tail, :total)
            ratio = mean(residual) / incident
            @assert 0 < ratio < 1
            values = (incident, mean(residual), ratio, quantile(residual, 0.95),
                maximum(residual), sum(x -> x.clipped, frames),
                median(getproperty.(tail, :plant)), median(getproperty.(tail, :controller)),
                median(times), quantile(times, 0.95))
            row = join((seed, side, training, steps, round.(values; sigdigits=7)..., digest), ',')
            println(io, row)
            flush(io)
            println(row)
            flush(stdout)
        end
        push!(hashes, expected)
    end
    @assert length(hashes) == length(seeds)
end

open(joinpath(work, "feedback-$backend.csv"), "w") do io
    benchmark(io, (1, 11, 21, 31), 512)
end
