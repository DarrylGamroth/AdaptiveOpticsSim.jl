# Vary propagation support in memory. Keep the physical pupil, prescription,
# chopper masks, detector pitch and calibrated camera window fixed.
include("replay.jl")

function camera_model(path, branch, side)
    declaration = IC.load_simulation(path)
    configured = IC.settings(declaration)
    document = IC.graph_document(declaration, configured; simulation_graph=branch)
    config(name) = only(n for n in document["nodes"] if n["name"] == name)["config"]
    optics, pixels = config("optics"), config("camera_pixels")
    if side == :authored
        return (; declaration, configured, document), first(pixels["input_sampling_m"])
    end
    optics["resolution"] = side
    factory = AG.proper_optical_train_node_factory(; T=Float32)
    plan = AG.graph_node_configuration(factory, IC._instrument_seal(optics), (;))
    node = factory(:optics, plan, (;), (;))
    pitch = AG.optical_sampling_m(node.config)
    pixels["input_sampling_m"] = [pitch, pitch]
    pixels["input_shape"] = [side, side]
    pixels["input_center_pixel"] = fill(fld(side, 2) + 1.0, 2)
    return (; declaration, configured, document), pitch
end

function sample_camera(path, branch, side)
    GC.gc()
    CUDA.reclaim()
    model, pitch = camera_model(path, branch, side)
    target = B.compute_device(CUDA.zeros(Float32, 1))
    graph = IC.prepare_system(model; target, execution=CapturedGraphExecution()).graph
    capture = runner(graph)
    n = size(graph_input(graph, :pupil_amplitude), 1)
    x = ((1:n) .- (n + 1) / 2) ./ n
    AG.copyto_graph_input!(graph, :pupil_amplitude, Float32.(hypot.(x, transpose(x)) .< 0.5))
    function image(probe)
        opd = Float32[probe * (u - 0.4v) for u in x, v in x]
        AG.copyto_graph_input!(graph, :pupil_opd, opd)
        step_graph!(graph)
        result = Float64.(Array(graph_output(graph, :intensity)))
        @assert minimum(result) >= 0 && isfinite(sum(result)) && sum(result) > 0
        return result
    end
    images = (image(0), image(400e-9))
    @assert images[1] != images[2]
    times = zeros(Int, 32)
    measure_steps!(view(times, 1:8), graph)
    measure_steps!(view(times, :), graph)
    return (; images, pitch, capture.kernels, p50=median(times) / 1000,
        p95=quantile(times, 0.95) / 1000)
end

function compare_grid(images, reference)
    errors = map(relative_error, images, reference)
    response = relative_error(images[2] - images[1], reference[2] - reference[1])
    return (errors..., response)
end

function coarse_grids(path)
    println("branch,side,pitch_m,kernels,p50_us,p95_us,flat,tilt,response,flux")
    # Compare the former optical grid with today's calibrated camera
    # windows. Check both SCC images and their signed difference.
    branches = ("llowfs", "scc", "scc_unfringed")
    sample(side) = map(branch -> sample_camera(path, branch, side), branches)
    reference = sample(:authored)
    expected = map(-, reference[2].images, reference[3].images)
    for side in (:authored, 1024, 2048)
        samples = side === :authored ? reference : sample(side)
        for (branch, trial, ref) in zip(branches, samples, reference)
            errors = compare_grid(trial.images, ref.images)
            flux = maximum(map((a, b) -> abs(sum(a) / sum(b) - 1), trial.images, ref.images))
            println(join((branch, side, trial.pitch, trial.kernels, trial.p50, trial.p95,
                errors..., flux), ','))
        end
        fringe = map(-, samples[2].images, samples[3].images)
        println(join(("fringe", side, "", "", "", "", compare_grid(fringe, expected)..., ""), ','))
        flush(stdout)
    end
end

function camera_study(root; coarse=false)
    CUDA.allowscalar(false)
    BLAS.set_num_threads(1)
    B.set_fft_provider_threads!(1)
    directory = joinpath(root, "cal2")
    plant = YAML.load_file(joinpath(directory, "simulation", "configuration.yaml"))["plant"]
    path = joinpath(directory, plant["definition"])
    coarse && return coarse_grids(path)
    println("branch,side,reference,pitch_m,kernels,p50_us,p95_us,flat,tilt,flux,response,pitch_image,pitch_flux")
    for (branch, sizes) in (("llowfs", (3072, 4096, 5120)),
            ("scc", (2048, 3072, 4096)), ("scc_unfringed", (2048, 3072, 4096)))
        reference = sample_camera(path, branch, last(sizes))
        authored = sample_camera(path, branch, :authored)
        for side in (:authored, sizes...)
            if side == :authored
                trial = authored
            else
                trial = side == last(sizes) ? reference : sample_camera(path, branch, side)
            end
            images = trial.images
            ref = reference.images
            flat, tilt, response = compare_grid(images, ref)
            flux = maximum(map((a,b) -> abs(sum(a) / sum(b) - 1), images, ref))
            pitch_errors = if side == sizes[2]
                (maximum(map(relative_error, images, authored.images)),
                    maximum(map((a,b) -> abs(sum(a) / sum(b) - 1), images, authored.images)))
            else
                ("", "")
            end
            println(join((branch, side, last(sizes), trial.pitch, trial.kernels,
                trial.p50, trial.p95, flat, tilt, flux, response, pitch_errors...), ','))
            flush(stdout)
        end
    end
end

length(ARGS) == 1 || (length(ARGS) == 2 && ARGS[2] == "coarse") ||
    error("usage: camera_grids.jl SIMULATIONS [coarse]")
camera_study(abspath(ARGS[1]); coarse=length(ARGS) == 2)
