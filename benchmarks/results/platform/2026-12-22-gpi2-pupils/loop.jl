include("common.jl")

function plant(n, seed)
    recipe = recipe_for(n)
    settings = Dict{String,Any}("pupil_resolution" => n,
        "atmosphere" => Dict("rng_seed" => seed))
    system = IC.prepare_system(joinpath(application, recipe["simulation"]);
        settings, simulation_graph="production", target, execution)
    check_grid(system, n)
    @assert system.configured["atmosphere"]["rng_seed"] == seed
    @assert isapprox(system.frame_period_s, 0.0005; atol=1e-10)
    return system
end

function with_loop(f, n, seed)
    recipe = recipe_for(n)
    receipt = Calibration.read_bundle(bundle(n)).report
    @assert recipe == receipt["recipe"]
    system = plant(n, seed)
    settings = IC.settings(system.declaration, recipe["settings"])
    @assert IC.prescription_identity(system.declaration, settings) ==
        receipt["source_prescription_identity"]
    rtc = IC.load_rtc(joinpath(application, recipe["rtc_configuration"]))
    limits = C.reference_command_limits(recipe, rtc, keys(AG.hil_command_buffer(system.boundary)))
    constraints = Tuple(Symbol(m["name"] * "-constraint-feedback") for m in recipe["mirrors"])
    graph = Calibration.prepare_bundle_graph(bundle(n))
    try
        FilterGraphs.reset!(graph)
        FilterGraphs.replace_properties!(graph, "closed-loop-correction:closed" => true)
        controller = C.pyramid_controller_buffers(graph)
        return f(system, controller, limits, constraints)
    finally
        FilterGraphPipeWire.close_execution(graph)
    end
end

# Same timing boundary and command delay as the original FFT padding study.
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

function aperture(system)
    mask = IC.binding_values(system.declaration, system.configured,
        system.declaration.document["bindings"]["pupil_amplitude"])
    return findall(!iszero, vec(mask))
end

function rms_nm(system, port, valid)
    samples = Float64.(vec(AG.graph_output(system.graph, port))[valid])
    return 1e9 * std(samples; corrected=false)
end
