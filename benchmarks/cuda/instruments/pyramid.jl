# Sensor sampling study. Preserve the detector lattice, aperture and modulation
# radius. Use unit irradiance and monochromatic OPD probes in waves.
include("replay.jl")

function sensor_config(root, name)
    case = instrument_case(root, name)
    node = only(filter(n -> haskey(n["config"], "modulation_points"),
        case.model.document["nodes"]))
    return node["config"]
end

function pyramid_graph(config, opd, points, execution)
    resolution = size(opd, 1)
    node = pyramid_rate_node(:sensor; resolution, modulation_points=points,
        telescope_diameter_m=config["telescope_diameter_m"],
        central_obstruction_ratio=get(config, "central_obstruction_ratio", 0),
        pupil_samples=config["pupil_samples"], n_pix_edge=config["n_pix_edge"],
        n_pix_separation=config["n_pix_separation"], modulation=config["modulation"],
        source_wavelength_m=config["source_wavelength_m"], source_photon_irradiance_m2_s=1,
        opd_schema="test.opd/1", photon_rate_schema="test.rate/1", T=Float32)
    definition = algorithm_graph((node,);
        inputs=(graph_input(:opd, :sensor => :opd, opd),),
        outputs=(graph_output(:rate, :sensor => :photon_rate),))
    return prepare_algorithm_graph(definition; target=B.compute_device(opd), execution)
end

function probe_sensor(graph, wavelength, n)
    x = ((1:n) .- (n + 1) / 2) ./ n
    ramp = [u - 0.4v for u in x, v in x]
    ripple = [sinpi(2 * (7u - 3v)) for u in x, v in x]
    function image(waves)
        AG.copyto_graph_input!(graph, :opd, Float32.(wavelength .* waves))
        step_graph!(graph)
        rate = Float64.(Array(graph_output(graph, :rate)))
        @assert all(isfinite, rate) && minimum(rate) >= 0 && sum(rate) > 0
        return rate
    end
    flat = image(zeros(n, n))
    # Central differences retain sign and orientation across all four faces.
    response(mode) = image(mode ./ 32) - image(mode ./ -32)
    return (; flat, tilt=response(ramp), ripple=response(ripple))
end

function check_sensor(config, n, points)
    cpu = pyramid_graph(config, zeros(Float32, n, n), points, StreamGraphExecution())
    gpu = pyramid_graph(config, CUDA.zeros(Float32, n, n), points, CapturedGraphExecution())
    @assert captured_graph_node_count(gpu) == 1
    reference = probe_sensor(cpu, config["source_wavelength_m"], n)
    observed = probe_sensor(gpu, config["source_wavelength_m"], n)
    errors = map(relative_error, observed, reference)
    flux = abs(sum(observed.flat) / sum(reference.flat) - 1)
    @info "Pyramid CPU comparison" n points errors flux
    @assert maximum(errors) < 5e-4 && flux < 5e-5
end

function sample_sensor(config, n, points)
    GC.gc()
    CUDA.reclaim()
    graph = pyramid_graph(config, CUDA.zeros(Float32, n, n), points, CapturedGraphExecution())
    path = runner(graph)
    data = probe_sensor(graph, config["source_wavelength_m"], n)
    reset_graph!(graph)
    @assert probe_sensor(graph, config["source_wavelength_m"], n) == data
    return (; data, path.kernels, sampling_times(graph, 64)...)
end

function compare_samples(label, axis, config, values)
    n, m = config["resolution"], config["modulation_points"]
    reference = last(values)
    function sample(k)
        if axis === :angles
            return sample_sensor(config, n, k)
        elseif axis === :pupil
            return sample_sensor(config, k, m)
        end
        return sample_sensor(config, k...)
    end
    ref = sample(reference)
    for k in values
        trial = k == reference ? ref : sample(k)
        errors = map(relative_error, trial.data, ref.data)
        flux = abs(sum(trial.data.flat) / sum(ref.data.flat) - 1)
        value(x) = axis === :combined ? join(x, 'x') : x
        println(join((label, axis, value(k), value(reference), trial.kernels, trial.p50, trial.p95,
            errors.flat, errors.tilt, errors.ripple, flux, trial.host, trial.device), ','))
        flush(stdout)
    end
end

function pyramid_study(root)
    CUDA.allowscalar(false)
    BLAS.set_num_threads(1)
    B.set_fft_provider_threads!(1)
    println("sensor,sweep,value,reference,kernels,p50_us,p95_us,flat,tilt,ripple,flux,host_bytes,device_bytes")
    for name in ("revolt-copper", "gpi2-optical")
        config = sensor_config(root, name)
        n, m = config["resolution"], config["modulation_points"]
        check_sensor(config, n, m)
        compare_samples(name, :angles, config, (m ÷ 2, 3m ÷ 4, m, 2m, 4m))
        compare_samples(name, :pupil, config, (n ÷ 2, 3n ÷ 4, n, 3n ÷ 2, 2n))
        if name == "revolt-copper"
            fast = YAML.load_file(joinpath(root, name, "simulation", "sampling.yaml"))["fast"]
            preset = (fast["pupil_resolution"], fast["modulation_points"])
            check_sensor(config, preset...)
            compare_samples(name, :combined, config,
                ((n, m), (n ÷ 2, 2m), preset, (n, 2m), (2n, 4m)))
        end
    end
    directory = joinpath(root, "revolt-copper", "simulation")
    presets = YAML.load_file(joinpath(directory, "sampling.yaml"))
    target = B.compute_device(CUDA.zeros(Float32, 1))
    for mode in ("default", "fast")
        GC.gc()
        CUDA.reclaim()
        system = IC.prepare_system(joinpath(directory, "definition.yaml");
            settings=presets[mode], target, execution=CapturedGraphExecution())
        graph = system.graph
        path = runner(graph)
        step_graph!(graph)
        frame = Array(graph_output(graph, :pwfs_frame))
        @assert all(isfinite, frame) && any(!iszero, frame)
        times = sampling_times(graph, 256)
        @info "Copper plant" mode path.kernels times
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    pyramid_study(abspath(only(ARGS)))
end
