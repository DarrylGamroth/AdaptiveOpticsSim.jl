# Hold the incoming pupil and DM fixed across camera models. Only the fitted
# variants share a focal-plane lattice, so compare their images to one another.
include("replay.jl")
using FITSIO, SHA

function camera_probes(root)
    declaration = IC.load_simulation(joinpath(root, "simulation", "definition-proper.yaml"))
    configured = IC.settings(declaration)
    amplitude = IC.binding_values(declaration, configured,
        declaration.document["bindings"]["pupil_amplitude"])
    source = IC.prepare_system(joinpath(root, "simulation", "definition-proper.yaml");
        simulation_graph="source").graph
    command = graph_input(source, :command)
    probes = map((0f0, 0.01f0, -0.015f0)) do probe
        fill!(command, 0)
        command[100] = probe
        command[200] = -2probe
        step_graph!(source)
        # Only the source pupil is in [x,y]. DM OPD and transmission use [y,x].
        (; pupil_opd=permutedims(graph_output(source, :pupil_opd)),
            dm_opd=copy(graph_output(source, :dm_opd)), pupil_amplitude=amplitude)
    end
    @test iszero(first(probes).dm_opd) && !iszero(last(probes).dm_opd)
    return probes
end

function fitted_graph(root, branch, model, inputs, array, execution)
    path = joinpath(root, "optics", "generated", "fitted", branch * ".yaml")
    document = YAML.load_file(path)
    config = only(document["nodes"])["config"]
    # Substitute the compiled prescription only in the offline definition.
    # Preserve the camera window, live grids and declared output branch.
    digest = bytes2hex(open(sha256, model))
    if model == joinpath(root, config["model_path"])
        @test digest == config["model_sha256"]
    end
    config["model_path"] = model
    config["model_sha256"] = digest
    bindings = map(array, inputs)
    definition = load_algorithm_graph(document; bindings)
    return prepare_algorithm_graph(definition; target=B.compute_device(bindings.dm_opd), execution)
end

function response!(graph, probe)
    for (key, value) in pairs(probe)
        AG.copyto_graph_input!(graph, key, value)
    end
    step_graph!(graph)
    image = Array(graph_output(graph, :intensity))
    @test minimum(image) >= 0 && 0 < sum(Float64, image) < Inf
    return Float64.(image)
end

function evaluate_camera(root, name, branch, model, probes)
    cpu = fitted_graph(root, branch, model, first(probes), Array, StreamGraphExecution())
    gpu = fitted_graph(root, branch, model, first(probes), CuArray, CapturedGraphExecution())
    path = runner(gpu)
    reference = map(probe -> response!(cpu, probe), probes)
    result = map(probe -> response!(gpu, probe), probes)
    image = maximum(map(relative_error, result, reference))
    flux = maximum(map((a, b) -> abs(sum(a) / sum(b) - 1), result, reference))
    @test image < 5e-4 && flux < 5e-5
    @test result[1] != result[2] != result[3]
    reset_graph!(gpu)
    @test response!(gpu, first(probes)) == first(result)
    times = sampling_times(gpu, 64)
    @test times.host == times.device == 0
    println("camera ", join((name, branch, path.kernels, times.p50, times.p95,
        times.host, times.device, image, flux), ','))
    flush(stdout)
    return reference
end

function check_program(reference, model, name)
    for key in ("grid", "image_size", "crop_start", "mode", "configuration", "dm_base",
            "lod", "dx_output", "centre", "live")
        @test model[key] == reference[key]
    end
    for key in ("spiders_sim_revision", "spectre_revision", "artifact_sha256",
            "removed_fitted_screens", "retained_fitted_screens", "fitted_pixel_mtf")
        @test model["provenance"][key] == reference["provenance"][key]
    end
    @test !model["provenance"]["fitted_pixel_mtf"]
    if name == :fitted
        @test model["ghosts"] && length(model["labels"]) == 13
    else
        @test !model["ghosts"] && model["labels"] == ["main"]
    end
    if name == :fast
        @test length(model["wavelengths"]) == length(model["channels"]) == 1
    else
        @test model["wavelengths"] == reference["wavelengths"]
        @test model["channels"] == reference["channels"]
    end
end

function fitted_region(root, program="fitted")
    path = joinpath(root, "optics", "generated", program, "bindings.yaml")
    binding = YAML.load_file(path)["fitted_scc_pixel_mask"]
    file = joinpath(root, binding["path"])
    @test bytes2hex(open(sha256, file)) == binding["sha256"]
    mask = FITS(file, "r") do fits
        permutedims(read(fits[binding["hdu"]]), Tuple(binding["axes"]))
    end
    @test count(!iszero, mask) == 12_703
    return .!iszero.(mask)
end

function fidelity(root, directory)
    CUDA.allowscalar(false)
    BLAS.set_num_threads(1)
    B.set_fft_provider_threads!(1)
    paths = (; fitted=joinpath(root, "optics", "generated", "fitted", "sky.yaml"),
        noghost=joinpath(directory, "noghost", "model.yaml"),
        fast=joinpath(directory, "fast", "model.yaml"))
    reference = YAML.load_file(paths.fitted)
    probes = camera_probes(root)
    region = fitted_region(root)
    results = map(keys(paths)) do name
        path = paths[name]
        model = YAML.load_file(path)
        check_program(reference, model, name)
        println("model ", name, " ", bytes2hex(open(sha256, path)))
        fringed, unfringed = map(("scc", "scc_unfringed")) do branch
            GC.gc()
            CUDA.reclaim()
            evaluate_camera(root, name, branch, path, probes)
        end
        @test all(map(!=, fringed, unfringed))
        fringe = map(-, fringed, unfringed)
        (; fringed, unfringed, fringe, selected_fringe=map(frame -> frame[region], fringe))
    end
    for (a, b) in ((2, 1), (3, 2), (3, 1))
        for quantity in keys(first(results))
            trial = results[a][quantity]
            baseline = results[b][quantity]
            errors = map(relative_error, trial, baseline)
            println("difference ", join((keys(paths)[a], keys(paths)[b], quantity, errors...), ','))
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    @testset "Fitted camera sampling" begin
        fidelity(joinpath(abspath(ARGS[1]), "spiders"), abspath(ARGS[2]))
    end
end
