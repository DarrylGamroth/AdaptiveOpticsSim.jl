# Run in the Copper project. Use its optical model and controller equations
# with one exposure of command delay. No RTC service or hardware is involved.
using AdaptiveOpticsSim, AdaptiveOpticsSim.AlgorithmGraphs
using AdaptiveOpticsSim.Backends
import CUDA, JSON
using LinearAlgebra, Statistics
const root, application, maps, selection, historical = abspath.(ARGS)
include(joinpath(root, "tools", "interaction_calibration", "copper_correction.jl"))
const Copper = CopperCorrection
const Replay = Copper.PyramidCalibrationReplay

function trajectory(graph, support, recipe, inputs, matrix)
    reset_graph!(graph)
    controller = Copper.new_controller(recipe, inputs, matrix)
    command = zeros(Float32, inputs.p)
    camera = zeros(Float32, Tuple(recipe.measurement["detector_shape"]))
    raw = zeros(UInt16, recipe.detector_size)
    opd = zeros(Float32, size(graph_output(graph, :pupil_opd)))
    incident = zeros(512)
    residual = similar(incident)
    clipped = saturated = 0
    first_frame = similar(raw)
    for step in eachindex(incident)
        AlgorithmGraphs.copyto_graph_input!(graph, :pdm_command, command)
        step_graph!(graph)
        copyto!(camera, graph_output(graph, :pwfs_frame))
        Copper.detector_words!(raw, camera)
        step == 1 && copyto!(first_frame, raw)
        Copper.reconstruct!(controller, raw, recipe.pixels, inputs.background)
        Copper.correct!(controller)
        command .= controller.demanded .* 1f-6
        clipped += any(!iszero, controller.clipped)
        saturated += any(>=(recipe.measurement["adc_upper_rail"]), raw)
        copyto!(opd, graph_output(graph, :atmosphere_opd))
        incident[step] = Copper.variance_nm(opd, support)
        copyto!(opd, graph_output(graph, :pupil_opd))
        residual[step] = Copper.variance_nm(opd, support)
    end
    @assert all(isfinite, residual)
    return (; first_frame, incident, residual, clipped, saturated)
end

function verify_tracking()
    BLAS.set_num_threads(1)
    Backends.set_fft_provider_threads!(1)
    CUDA.allowscalar(false)
    recipe = Replay.load_recipe(joinpath(application, "calibration", "pyramid-replay.yaml"))
    inputs = Copper.load_controller_inputs(recipe, maps, selection, historical)
    prior = joinpath(application, "generated", "pyramid-calibration")
    old = JSON.parsefile(joinpath(prior, "selection.json"))
    previous = Replay.float_array(prior, old["controller_binding"], size(inputs.latest))
    config = Copper.Simulation.Configuration
    scenario = config.bounded_yaml(joinpath(application, "scenario.yaml"))["plant"]
    target = Backends.compute_device(CUDA.zeros(Float32, 1))
    println("seeing_seed,detector_seed,controller,incident_nm,residual_nm,clipped_frames,adc_rail_frames")
    for (seeing, detector) in ((17, 117), (23, 123))
        model = Copper.Simulation.configuration(application;
            profile=scenario["profile"], mode=scenario["mode"])
        source = JSON.parsefile(joinpath(selection, "selection.json"))["capture_source"]
        @assert config.prescription_identity(model.declaration, model.configured) == source["prescription_identity"]
        node(name) = only(n for n in model.document["nodes"] if n["name"] == name)["config"]
        node("atmosphere")["rng_seed"] = seeing
        node("detector")["rng_seed"] = detector
        system = config.prepare_system(model; target, execution=CapturedGraphExecution())
        @assert captured_graph_node_count(system.graph) == length(system.graph.nodes)
        telescope = first(system.definition.nodes).config.telescope
        aperture = AdaptiveOpticsSim.Optics.prepare_telescope(telescope, Backends.HostComputeDevice())
        support = findall(vec(AdaptiveOpticsSim.Optics.pupil_mask(aperture)))
        results = map((previous, inputs.latest)) do matrix
            trajectory(system.graph, support, recipe, inputs, matrix)
        end
        @assert results[1].incident == results[2].incident
        @assert results[1].first_frame == results[2].first_frame
        for (label, result) in zip(("original", "selected"), results)
            rms(x) = sqrt(mean(view(x, 129:512)))
            println(join((seeing, detector, label, rms(result.incident), rms(result.residual),
                result.clipped, result.saturated), ','))
            flush(stdout)
        end
    end
end

verify_tracking()
