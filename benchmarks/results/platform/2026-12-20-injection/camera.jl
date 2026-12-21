# Track an initially parallel marginal ray through the shared relay.
# At the science plane its height must vanish. The Lyot beam is curved.
function focal_distance(steps, f)
    height, slope = 1.0, 0.0
    for step in steps
        if step["op"] == "lens"
            slope -= height / step["focal_length_m"]
        elseif step["op"] == "propagate"
            height += slope * step["distance_m"]
        end
    end
    distance = inv(inv(f) - slope / height)
    @assert isfinite(distance) && distance > 0
    return distance
end

# One λ/D input tilt. Track the chief ray and the sampling of the
# Gaussian reference surfaces as in scripts/cal2_hcipy.py.
function plate_scale(config)
    λ = config["wavelength_um"] * 1e-6
    D = config["diameter_m"]
    dx = D / config["pupil_resolution"]
    n = config["resolution"]
    q = im * π * (D / 2)^2 / λ
    position, slope = 0.0, λ / D
    spherical(z) = abs(real(z)) >= imag(z)
    for step in config["steps"]
        if step["op"] == "lens"
            f = step["focal_length_m"]
            slope -= position / f
            q = inv(inv(q) - inv(f))
        elseif step["op"] == "propagate"
            d = step["distance_m"]
            position += d * slope
            spherical(q) && (dx = abs(real(q)) * λ / (n * dx))
            q += d
            spherical(q) && (dx = abs(real(q)) * λ / (n * dx))
        end
    end
    return position / dx
end

function prepare_plane(root, amplitude, branch; clear=false, science=false)
    doc = YAML.load_file(joinpath(root, "cal2/generated", branch * ".yaml"))
    config = only(doc["nodes"])["config"]
    steps = config["steps"]
    if science
        # Retain the common relay and main Lyot stop. Model an ideal
        # science focus without the downstream SCC-specific relay.
        stop = only(findall(s -> s["op"] == "circular_mask", steps))
        @assert length(steps[stop]["circles"]) == 1
        resize!(steps, stop)
        distance = focal_distance(steps, 0.3)
        push!(steps, Dict("op"=>"lens", "name"=>"science_lens", "focal_length_m"=>0.3))
        push!(steps, Dict("op"=>"propagate", "name"=>"science_focus", "distance_m"=>distance))
    end
    if clear
        deleteat!(steps, only(findall(s -> s["op"] == "circular_obscuration", steps)))
    end
    bindings = (pupil_opd=zero(amplitude), pupil_amplitude=copy(amplitude))
    graph = prepare_algorithm_graph(load_algorithm_graph(doc; bindings);
        target=B.HostComputeDevice(), execution=StreamGraphExecution())
    AlgorithmGraphs.copyto_graph_input!(graph, :pupil_amplitude, amplitude)
    return (; graph, scale=plate_scale(config))
end

function image_at(camera, pupil)
    AlgorithmGraphs.copyto_graph_input!(camera.graph, :pupil_opd, permutedims(pupil))
    step_graph!(camera.graph)
    image = copy(graph_output(camera.graph, :intensity))
    @assert all(isfinite, image) && minimum(image) >= 0
    return image
end

function cameras_for_sweep(root, reg)
    camera(name; kw...) = prepare_plane(root, reg.amplitude, name; kw...)
    return (; low=camera("llowfs"), f=camera("scc"), u=camera("scc_unfringed"),
        science=camera("scc_unfringed"; science=true),
        clear=camera("scc_unfringed"; science=true, clear=true))
end
