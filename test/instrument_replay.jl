# Offline application check. See docs/backend-validation-guide.md for dependencies.
import CUDA
using AdaptiveOpticsSim
using AdaptiveOpticsSim.AlgorithmGraphs
using AdaptiveOpticsSim.Backends
using LinearAlgebra, PipeWireAORTC, Proper, YAML, Test

const IC = PipeWireAORTC.InstrumentConfiguration
const AG = AdaptiveOpticsSim.AlgorithmGraphs

function instrument_case(root, name; pupil_resolution=480)
    classic = name == "revolt-classic"
    science = name == "gpi2-optical"
    copper = name == "revolt-copper"
    revolt = classic || copper
    directory = joinpath(root, revolt ? name : "gpi2")
    # Copper publishes the production definition directly.
    plant = if copper
        Dict("definition" => "simulation/definition.yaml")
    else
        YAML.load_file(joinpath(directory, "simulation", "configuration.yaml"))["plant"]
    end
    declaration = IC.load_simulation(joinpath(directory, plant["definition"]))
    # Use the five native REVOLT layers and the three-layer GPI2 replay profile.
    settings = if science
        plant["settings"]
    elseif revolt
        (; pupil_resolution, atmosphere=(; rng_seed=1))
    else
        (; atmosphere=(; rng_seed=1, altitude_m=[0.0, 4500.0, 10000.0],
            wind_speed_m_s=[10.0, 12.0, 15.0], wind_direction_deg=[0.0, 45.0, 90.0],
            fractional_cn2=[0.55, 0.20, 0.25], layer_ids=["ground", "layer_4500", "layer_10km"]))
    end
    configured = IC.settings(declaration, settings)
    model = science ? plant["graph"] : "production"
    document = IC.graph_document(declaration, configured; simulation_graph=model)
    config(label) = only(node for node in document["nodes"] if node["name"] == label)["config"]
    sensor_name = classic ? "shwfs" : copper ? "pwfs" : "pyramid"
    sensor = config(sensor_name)
    classic && (sensor["detector_sampling"] = "fourier")
    λ = sensor["source_wavelength_m"]
    if !science
        schema = "test.relative-amplitude/1"
        merge!(config("atmosphere"), Dict("propagation" => "fresnel", "padding" => classic ? 5 : 2,
            "source_wavelength_m" => λ, "amplitude_schema" => schema))
        sensor["amplitude_schema"] = schema
        push!(document["links"], Dict("source" => "atmosphere.atmosphere_amplitude",
            "destination" => sensor_name * ".amplitude"))
        push!(document["outputs"], Dict("source" => "atmosphere.atmosphere_amplitude",
            "name" => "amplitude"))
    end

    # Isolate the absolute optical rate, charge conversion and ADC. The CPU and
    # GPU detectors use different random streams in the noisy instrument.
    detector = config("detector")
    merge!(detector, Dict("photon_noise" => false, "readout_noise" => false,
        "readout_noise_e" => 0.0, "dark_current_e_per_pixel_s" => 0.0))
    if !classic
        detector["excess_noise_factor"] = 1.0
        detector["clock_induced_charge_e_per_pixel_frame"] = 0.0
    end
    rate = revolt ? Symbol(sensor_name, "_photon_rate") : :photon_rate
    frame = revolt ? Symbol(sensor_name, "_frame") : :frame
    return (; revolt, science, rate, frame, λ, detector, fractional_codes=copper,
        model=(; declaration, configured, document))
end

function stage_screens!(graph, screens)
    sky = AG.prepared_graph_node(graph, Val(:atmosphere))
    for (layer, inputs) in zip(sky.atmosphere.layers, screens)
        for (screen, values) in zip(AdaptiveOpticsSim.Atmospheres._moving_layer_screens(layer), inputs)
            copyto!(screen.state.phase_rad, values)
        end
    end
    Backends.synchronize_backend!(Backends.execution_style(sky.pupil.opd))
end

function command!(graph, revolt, probe)
    pokes = revolt ? ((:pdm_command, 75, 1f-8),) :
        ((:woofer, 40, 2f-8), (:tweeter, 900, 3f-8), (:tiptilt, 1, 2f-8))
    for (name, index, scale) in pokes
        command = zeros(Float32, size(graph_input(graph, name)))
        command[index] = probe * scale
        AG.copyto_graph_input!(graph, name, command)
    end
end

# Wind changes the image even if replay ignores the new command. Check the
# command paths directly, including the stateful tip-tilt response.
function check_surfaces(cpu, gpu, revolt, step)
    names = revolt ? (:pdm_surface_opd,) : (:woofer_opd, :tweeter_opd, :tiptilt_opd)
    for key in names
        reference = graph_output(cpu, key)
        @test Array(graph_output(gpu, key)) ≈ reference rtol=2e-5
        if step == 1
            @test iszero(reference)
        elseif step == 3
            @test !iszero(reference)
        end
    end
end

const NVTX = CUDA.CUDATools.Profile.NVTX

function check_warmed_replay(graph, label)
    step_graph!(graph)
    @test @allocated(step_graph!(graph)) == 0
    @test CUDA.@allocated(step_graph!(graph)) == 0
    if get(ENV, "AOS_TRACE_REPLAY", "") == "1"
        CUDA.@profile external=true begin
            for _ in 1:4
                NVTX.@range label step_graph!(graph)
            end
        end
    end
end

function read_frame(graph, case)
    output(name) = Array(graph_output(graph, name))
    amplitude = case.science ? Array(graph_input(graph, :pupil_amplitude)) : output(:amplitude)
    field = amplitude .* cispi.(2 .* output(:pupil_opd) ./ Float64(case.λ))
    science = case.science ? output(:science_relay_intensity) : nothing
    rate, frame = output(case.rate), output(case.frame)
    @test all(isfinite, rate) && minimum(rate) >= 0 && sum(rate) > 0
    d = case.detector
    charge = Float64.(rate) .* (d["exposure_duration_s"] * d["quantum_efficiency"])
    if case.revolt
        codes = 2^d["bits"] - 1
        expected = clamp.(charge .* (d["gain"] * codes / d["full_well_e"]), 0, codes)
        if case.fractional_codes
            # Copper publishes fractional ADC codes in Float32.
            @test frame ≈ expected rtol=2e-6
        else
            @test maximum(abs.(expected .- frame)) <= 0.501
        end
    else
        electrons = output(:detector_frame)
        @test electrons ≈ charge .* d["gain"] rtol=2e-6
        # The declared 240² active region starts at the origin of a 242 × 240 sensor.
        expected = zeros(UInt16, 242, 240)
        expected[1:240, 1:240] .= round.(UInt16, clamp.(electrons ./ 64f0 .+ 1024f0, 0f0, 16383f0))
        @test frame == expected
    end
    return (; field, rate, frame, science)
end

function replay_instrument(root, name)
    case = instrument_case(root, name)
    cpu = IC.prepare_system(case.model; target=Backends.HostComputeDevice(),
        execution=StreamGraphExecution()).graph
    target = Backends.compute_device(CUDA.zeros(Float32, 1))
    gpu = IC.prepare_system(case.model; target, execution=CapturedGraphExecution()).graph
    return check_instrument!(cpu, gpu, case, name)
end

function check_instrument!(cpu, gpu, case, name)
    captured = captured_graph_node_count(gpu)
    @test captured == length(case.model.document["nodes"])
    sky = AG.prepared_graph_node(cpu, Val(:atmosphere))
    screens = map(sky.atmosphere.layers) do layer
        map(screen -> copy(screen.state.phase_rad), AdaptiveOpticsSim.Atmospheres._moving_layer_screens(layer))
    end
    stage_screens!(gpu, screens)
    first_cpu = first_gpu = nothing
    for (step, probe) in enumerate((0f0, 1f0, -1f0))
        for graph in (cpu, gpu)
            command!(graph, case.revolt, probe)
            step_graph!(graph)
        end
        check_surfaces(cpu, gpu, case.revolt, step)
        reference = read_frame(cpu, case)
        result = read_frame(gpu, case)
        if step == 1
            first_cpu, first_gpu = reference, result
        else
            @test result.rate != first_gpu.rate
        end
        field_error = norm(result.field - reference.field) / norm(reference.field)
        rate_error = norm(result.rate - reference.rate) / norm(reference.rate)
        flux_error = abs(sum(Float64, result.rate) / sum(Float64, reference.rate) - 1)
        @info "Instrument parity" name captured step field_error rate_error flux_error
        @test field_error < 5e-4
        @test rate_error < 5e-4
        @test flux_error < 5e-5
        if case.fractional_codes
            @test result.frame ≈ reference.frame rtol=5e-4
        else
            adc_error = maximum(abs, Int.(result.frame) .- Int.(reference.frame))
            @info "Quantized camera" name step adc_error
            @test adc_error <= 1
        end
        if case.science
            @test minimum(result.science) >= 0 && sum(result.science) > 0
            science_error = norm(result.science - reference.science) / norm(reference.science)
            science_flux = abs(sum(Float64, result.science) / sum(Float64, reference.science) - 1)
            @info "Science relay" step science_error science_flux
            @test science_error < 5e-4
            @test science_flux < 5e-5
        end
    end
    check_warmed_replay(gpu, name)
    for (graph, initial) in ((cpu, first_cpu), (gpu, first_gpu))
        reset_graph!(graph)
        stage_screens!(graph, screens)
        command!(graph, case.revolt, 0f0)
        step_graph!(graph)
        @test read_frame(graph, case) == initial
    end
end

# Each CAL2 branch has a large, distinct propagation grid. Prepare and
# compare one at a time so the test fits on a single CUDA device.
function replay_cal2(root, branch)
    directory = joinpath(root, "cal2")
    plant = YAML.load_file(joinpath(directory, "simulation", "configuration.yaml"))["plant"]
    path = joinpath(directory, plant["definition"])
    target = Backends.compute_device(CUDA.zeros(Float32, 1))
    cpu = IC.prepare_system(path; simulation_graph=branch).graph
    gpu = IC.prepare_system(path; simulation_graph=branch, target,
        execution=CapturedGraphExecution()).graph
    @test captured_graph_node_count(gpu) == length(gpu.nodes) == 2
    n = size(graph_input(cpu, :pupil_amplitude), 1)
    x = ((1:n) .- (n + 1) / 2) ./ n
    amplitude = Float32.(hypot.(x, transpose(x)) .< 0.5)
    function image(graph, probe)
        opd = Float32[probe * (i - 0.4j) for i in x, j in x]
        AG.copyto_graph_input!(graph, :pupil_amplitude, amplitude)
        AG.copyto_graph_input!(graph, :pupil_opd, opd)
        step_graph!(graph)
        return Array(graph_output(graph, :intensity))
    end
    initial = nothing
    for probe in (0, 400e-9)
        reference, result = image(cpu, probe), image(gpu, probe)
        @test all(isfinite, result) && minimum(result) >= 0 && sum(result) > 0
        image_error = norm(result - reference) / norm(reference)
        flux_error = abs(sum(Float64, result) / sum(Float64, reference) - 1)
        @info "CAL2 parity" branch probe image_error flux_error
        @test image_error < 5e-4
        @test flux_error < 5e-5
        if iszero(probe)
            initial = result
        else
            @test result != initial
        end
    end
    check_warmed_replay(gpu, "cal2_$branch")
    reset_graph!(gpu)
    @test image(gpu, 0) == initial
    return gpu
end

const INSTRUMENTS = ("revolt-classic", "revolt-copper", "gpi2", "gpi2-optical", "cal2")

if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1)
    Backends.set_fft_provider_threads!(1)
    CUDA.allowscalar(false)
    isempty(ARGS) && error("usage: instrument_replay.jl SIMULATIONS_REPOSITORY [INSTRUMENT ...]")
    root = abspath(ARGS[1])
    instruments = length(ARGS) == 1 ? INSTRUMENTS : ARGS[2:end]
    all(in(INSTRUMENTS), instruments) || error("choose an instrument from $INSTRUMENTS")
    @testset "Instrument replay ($name)" for name in instruments
        if name == "cal2"
            @testset "$branch" for branch in ("llowfs", "scc", "scc_unfringed")
                replay_cal2(root, branch)
            end
        else
            replay_instrument(root, name)
        end
    end
end
