# Replay the configured number of pupil samples, excluding source generation.
# Usage: exposures.jl cuda SIMULATIONS [CONFIGURATION_RELATIVE_TO_SPIDERS]
const CONFIGURATION = length(ARGS) == 3 ? pop!(ARGS) : "simulation/configuration.yaml"
include("../../../test/spiders_external_pupil.jl")

function default_plant(definition, settings, chopping, target, dm)
    plant = IC.prepare_external_pupil(definition; settings, target, chopping)
    for branch in branch_graphs(plant)
        AG.copyto_graph_input!(branch, :dm_opd, dm)
    end
    return plant
end

function submit_exposure!(emit, plant, pupils, amplitude, period, exposure)
    for (index, pupil) in enumerate(pupils)
        submit_pupil!(emit, plant, pupil, amplitude, period, (exposure - 1) * length(pupils) + index)
    end
    return nothing
end

function exposure_products(plant, pupils, amplitude, period)
    frames = Matrix{Float32}[]
    function emit(name, image, metadata)
        @assert metadata.duration == length(pupils) * period
        @assert name == (iseven(length(frames)) ? :llowfs : :scc)
        if name == :scc
            @assert metadata.chopped_image_kind == (length(frames) == 1 ? :fringed : :unfringed)
        end
        push!(frames, Array(image))
        return nothing
    end
    for i in 1:2
        submit_exposure!(emit, plant, pupils, amplitude, period, i)
    end
    @assert length(frames) == 4 && frames[2] != frames[4]
    return frames
end

function time_exposures!(plant, pupils, amplitude, period)
    emit, counts = count_exposures()
    for i in 3:10
        submit_exposure!(emit, plant, pupils, amplitude, period, i)
    end
    check_matched_frames!(counts, 8)
    times = zeros(Int, 64)
    before = AllocStats.alloc_bytes
    host = @allocated for i in eachindex(times)
        start = time_ns()
        submit_exposure!(emit, plant, pupils, amplitude, period, 10 + i)
        times[i] = time_ns() - start
    end
    device = AllocStats.alloc_bytes - before
    check_matched_frames!(counts, length(times))
    return (; host, device, elapsed_ns=times)
end

function configured_exposures(root, configuration)
    BLAS.set_num_threads(1)
    Backends.set_fft_provider_threads!(1)
    directory = joinpath(root, "spiders")
    config = YAML.load_file(joinpath(directory, configuration))
    selection = config["plant"]
    definition = joinpath(directory, selection["definition"])
    settings = selection["settings"]
    chop = selection["chopping"]["scc"]
    chopping = (scc=(unfringed_graph=chop["unfringed_graph"],
        initial_phase=Symbol(chop["initial_phase"])),)
    source = IC.prepare_system(definition; settings, simulation_graph=config["source_graph"])
    document = source.declaration.document
    period = round(Int, document["frame_period_s"] * 1e9)
    amplitude = IC.binding_values(source.declaration, source.configured,
        document["bindings"][config["source_amplitude_binding"]])
    function advance!(pupil)
        return advance_source!(pupil, source.graph, Symbol(config["command_input"]),
            0.01f0, Tuple(config["source_pupil_axes"]))
    end
    dm = advance!(similar(amplitude))
    cpu = default_plant(definition, settings, chopping, CPU, dm)
    target = Backends.compute_device(DeviceArray(zeros(Float32, 1)))
    gpu = default_plant(definition, settings, chopping, target, dm)
    duration = only(unique(e.duration_ns for e in values(gpu.exposures)))
    samples, remainder = divrem(duration, period)
    @assert samples > 0 && iszero(remainder)
    pupils = [similar(amplitude) for _ in 1:samples]
    for pupil in pupils
        @assert advance!(pupil) == dm
    end
    @assert samples == 1 || first(pupils) != last(pupils)
    reference = exposure_products(cpu, pupils, amplitude, period)
    result = exposure_products(gpu, pupils, amplitude, period)
    errors = map(result, reference) do image, expected
        compare(image, expected; image_rtol=1e-4, flux_rtol=2e-5)
    end
    reset_external_pupil!(gpu)
    for branch in branch_graphs(gpu)
        AG.copyto_graph_input!(branch, :dm_opd, dm)
    end
    @assert exposure_products(gpu, pupils, amplitude, period) == result
    stats = time_exposures!(gpu, pupils, amplitude, period)
    @assert stats.host == stats.device == 0
    TOML.print(stdout, Dict("host_bytes" => stats.host, "device_bytes" => stats.device,
        "sample_ns" => period, "samples" => length(pupils), "elapsed_ns" => stats.elapsed_ns,
        "image_error" => maximum(e -> e.image_error, errors),
        "flux_error" => maximum(e -> e.flux_error, errors)))
end

configured_exposures(SIMULATIONS, CONFIGURATION)
