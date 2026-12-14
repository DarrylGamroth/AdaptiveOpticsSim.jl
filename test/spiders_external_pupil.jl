# Run explicitly with the SPIDERS instrument checkout and its compiler environment.
# Each camera and optical output is checked against independently stepped CPU paths.
using AdaptiveOpticsSim, AdaptiveOpticsSim.AlgorithmGraphs
using PipeWireAORTC, Proper, YAML
using LinearAlgebra, TOML
import AdaptiveOpticsSim.Backends
import AdaptiveOpticsSim.Optics

const AG = AdaptiveOpticsSim.AlgorithmGraphs
const IC = PipeWireAORTC.InstrumentConfiguration
const DOMAIN = ntuple(_ -> UInt8(1), 16)
const CPU = Backends.HostComputeDevice()

length(ARGS) in (2, 3, 4) || error(
    "usage: spiders_external_pupil.jl cpu|cuda|amdgpu SIMULATIONS_REPOSITORY [coronagraph | trace | timing FRAMES]")
const BACKEND, SIMULATIONS = ARGS[1:2]
const TRACE = length(ARGS) == 3 && ARGS[3] == "trace" && BACKEND != "cpu"
const TIMING = length(ARGS) == 4 && ARGS[3] == "timing"
const CORONAGRAPH = length(ARGS) == 3 && ARGS[3] == "coronagraph"
@assert length(ARGS) == 2 || TRACE || TIMING || CORONAGRAPH
const WARMUP_FRAMES = 64

if BACKEND in ("cuda", "amdgpu")
    include(joinpath(@__DIR__, "../benchmarks/gpu_profile_ranges.jl"))
else
    @assert BACKEND == "cpu"
    const Accelerator = nothing
end

function advance_source!(pupil, source, command_input, probe, pupil_axes)
    command = graph_input(source, command_input)
    fill!(command, 0)
    command[100] = probe
    command[200] = -2probe
    step_graph!(source)
    permutedims!(pupil, graph_output(source, :pupil_opd), pupil_axes)
    return copy(graph_output(source, :dm_opd))
end

function branch_graphs(plant)
    return (; llowfs=plant.graphs.llowfs, fringed=plant.graphs.scc,
        unfringed=plant.observations.scc.chopping.unfringed)
end

function detector_expectation(document, path, key, intensity)
    observation = document["observations"][path]
    component = document["components"][observation["detector"]]
    @assert observation["graph"] == key && component["template"] == "ingaas"
    config = component["config"]
    @assert !config["photon_noise"]
    # One held-pupil interval exactly covers one exposure. Explicitly model
    # the Float32 photon-rate input and noiseless camera's electrons per pixel.
    return Float32.(Float32.(Float64.(intensity) .* observation["normalized_to_photon_rate"]) .*
        config["quantum_efficiency"] .* document["frame_period_s"])
end

function compare(actual, expected; image_rtol, flux_rtol)
    @assert size(actual) == size(expected) && all(isfinite, actual)
    @assert all(>=(0), actual)
    total = sum(Float64, actual)
    reference = sum(Float64, expected)
    @assert total > 0 && reference > 0
    image_error = norm(Float64.(actual) .- expected) / norm(Float64.(expected))
    flux_error = abs(total - reference) / reference
    @assert image_error <= image_rtol && flux_error <= flux_rtol (image_error, flux_error)
    return (; image_error, flux_error, total, reference)
end

function submit_pupil!(emit::F, plant, pupil, amplitude, period, sequence; kwargs...) where {F}
    @assert step_external_pupil!(emit, plant, pupil, amplitude,
        ModelTimestamp((sequence - 1) * period), ModelDuration(period);
        domain=DOMAIN, generation=UInt64(1), sequence=UInt64(sequence), kwargs...)
    return nothing
end

function count_exposures()
    counts = Ref((llowfs=0, fringed=0, unfringed=0))
    function emit(name, image, metadata)
        (; llowfs, fringed, unfringed) = counts[]
        phase = get(metadata, :chopped_image_kind, nothing)
        counts[] = (; llowfs=llowfs + (name === :llowfs),
            fringed=fringed + (phase === :fringed), unfringed=unfringed + (phase === :unfringed))
        return nothing
    end
    return emit, counts
end

function matched_submission(plant, pupil, amplitude, period; kwargs...)
    emit, counts = count_exposures()
    submit(sequence) = submit_pupil!(emit, plant, pupil, amplitude, period, sequence; kwargs...)
    return submit, counts
end

function check_matched_frames!(counts, frames)
    @assert counts[] == (llowfs=frames, fringed=frames ÷ 2, unfringed=frames ÷ 2)
    counts[] = (llowfs=0, fringed=0, unfringed=0)
    return nothing
end

function check_matched_step(plant, coordinated, sequence)
    @assert AG.optical_execution_graph(plant, :llowfs) === coordinated
    @assert AG.optical_execution_graph(plant, :scc; unfringed=iseven(sequence)) === coordinated
    @assert graph_step_sequence(coordinated) == sequence - 1
    return nothing
end

function trace_replay!(plant, pupil, amplitude, period, coordinated)
    submit, counts = matched_submission(plant, pupil, amplitude, period)
    submit(5)
    submit(6)
    check_matched_frames!(counts, 2)
    llowfs = plant.graphs.llowfs
    flat = zeros(Float32, size(graph_input(llowfs, :dm_opd)))
    capture() do
        for sequence in 7:10
            mark(() -> submit(sequence), "spiders_matched")
            check_matched_step(plant, coordinated, sequence)
        end
        # Only LLOWFS sees the flat DM. Both chopping phases must now run
        # their independent graphs, including validation and publication.
        AG.copyto_graph_input!(llowfs, :dm_opd, flat)
        for sequence in 11:12
            mark(() -> submit(sequence), "spiders_independent")
            @assert AG.optical_execution_graph(plant, :llowfs) === llowfs
        end
    end
    check_matched_frames!(counts, 6)
    return (; trace_steps=6)
end

function time_matched_frames!(submit, counts, plant, coordinated, first_sequence, frames)
    @assert frames > 0 && iseven(frames)
    elapsed_ns = Vector{Int}(undef, frames)
    for index in eachindex(elapsed_ns)
        sequence = first_sequence + index - 1
        start_ns = time_ns()
        submit(sequence)
        elapsed_ns[index] = Int(time_ns() - start_ns)
        check_matched_step(plant, coordinated, sequence)
    end
    check_matched_frames!(counts, frames)
    return elapsed_ns
end

function measure_cuda_frames!(submit, counts, start, frames)
    for sequence in start:start+WARMUP_FRAMES-1
        submit(sequence)
    end
    check_matched_frames!(counts, WARMUP_FRAMES)
    elapsed_ns = Vector{Int}(undef, frames)
    first_sequence = start + WARMUP_FRAMES
    CUDA.synchronize()
    before = AllocStats.alloc_bytes
    host = @allocated for index in eachindex(elapsed_ns)
        start_ns = time_ns()
        submit(first_sequence + index - 1)
        elapsed_ns[index] = Int(time_ns() - start_ns)
    end
    device = AllocStats.alloc_bytes - before
    CUDA.synchronize()
    check_matched_frames!(counts, frames)
    return (; elapsed_ns, host, device)
end

function timing_replay!(plant, pupil, amplitude, period, coordinated, frames)
    # Only the timing control requests interleaved camera delivery.
    control = BACKEND == "cuda" && get(ENV, "AOS_CAPTURE_FRAME", "1") == "0"
    options = control ? (; interleave_callbacks=true) : (;)
    submit, counts = matched_submission(plant, pupil, amplitude, period; options...)
    if BACKEND == "cuda"
        # Warm the measurement loop separately from the measured blocks.
        measure_cuda_frames!(submit, counts, 5, 2)
        first_sequence = 5 + WARMUP_FRAMES + 2
        matched = measure_cuda_frames!(submit, counts, first_sequence, frames)
        first_sequence += WARMUP_FRAMES + frames
        check_matched_step(plant, coordinated, first_sequence - 1)
        llowfs = plant.graphs.llowfs
        AG.copyto_graph_input!(llowfs, :dm_opd, zeros(Float32, size(graph_input(llowfs, :dm_opd))))
        independent = measure_cuda_frames!(submit, counts, first_sequence, frames)
        @assert AG.optical_execution_graph(plant, :llowfs) === llowfs
        for block in (matched, independent)
            @assert block.host == block.device == 0 (block.host, block.device)
        end
        return (; capture_frame=!control, warmup_frames=WARMUP_FRAMES, matched.elapsed_ns,
            independent_ns=independent.elapsed_ns, host_bytes=matched.host,
            device_bytes=matched.device, independent_host_bytes=independent.host,
            independent_device_bytes=independent.device)
    end
    time_matched_frames!(submit, counts, plant, coordinated, 5, WARMUP_FRAMES)
    elapsed_ns = time_matched_frames!(
        submit, counts, plant, coordinated, 5 + WARMUP_FRAMES, frames)
    return (; warmup_frames=WARMUP_FRAMES, elapsed_ns)
end

# Include input staging and both camera callbacks. Keep host image readout
# and the separately stepped CPU reference outside the allocation interval.
function check_matched_allocations!(plant, pupil, amplitude, period, coordinated)
    submit, counts = matched_submission(plant, pupil, amplitude, period)
    for sequence in 5:4+WARMUP_FRAMES
        submit(sequence)
    end
    check_matched_frames!(counts, WARMUP_FRAMES)
    frames = 2_000
    first = 5 + WARMUP_FRAMES
    before = AllocStats.alloc_bytes
    host_bytes = @allocated for sequence in first:first+frames-1
        submit(sequence)
    end
    device_bytes = AllocStats.alloc_bytes - before
    check_matched_frames!(counts, frames)
    check_matched_step(plant, coordinated, first + frames - 1)
    @assert host_bytes == device_bytes == 0 (host_bytes, device_bytes)
    return (; frames, host_bytes, device_bytes)
end

function unmasked_scc(source, name, target)
    # Remove only the sampled focal mask. Keep both focal-plane propagations,
    # the apodizer, selected Lyot stop and detector crop unchanged.
    (; declaration, configured) = source
    document = IC.graph_document(declaration, configured; simulation_graph=name)
    node = only(n for n in document["nodes"] if n["name"] == "scc")
    steps = node["config"]["steps"]
    index = only(findall(s -> get(s, "name", "") == "focal_plane_mask", steps))
    mask = popat!(steps, index)
    @assert mask["op"] == "sampled_mask"
    for key in ("amplitude", "opd")
        delete!(node["bindings"], mask[key])
    end
    system = IC.prepare_system((; declaration, configured, document); target, execution=nothing)
    @assert captured_graph_node_count(system.graph) == (target == CPU ? 0 : 2)
    return system.graph, node["config"]["diameter_m"]
end

function scc_image(graph)
    return AG._with_prepared_device_execution_context(graph.context) do
        Array(graph_output(graph, :intensity))
    end
end

function scc_frame!(graph, pupil, amplitude)
    AG.copyto_graph_input!(graph, :pupil_amplitude, amplitude)
    AG.copyto_graph_input!(graph, :pupil_opd, pupil)
    step_graph!(graph)
    return scc_image(graph)
end

# Raw contrast is the mean masked intensity in a one-λ/D annulus divided
# by the peak of the on-axis clear PSF. Throughput uses the entire crop.
function check_scc_curve(masked, clear, expected, wavelength_m, diameter_m)
    step = wavelength_m / diameter_m / expected["pixels_per_lambda_d"]
    function image(samples)
        metadata = Optics.OpticalPlaneMetadata(Optics.FocalPlane(), samples;
            coordinate_domain=Optics.AngularCoordinates(), sampling=(step, step),
            spectral=Optics.MonochromaticChannel(wavelength_m),
            normalization=Optics.DimensionlessNormalization(),
            spatial_measure=Optics.CellIntegratedMeasure(),
            coherence=Optics.IncoherentIntensityAddition())
        return Optics.IntensityMap(metadata, samples)
    end
    phot = Optics.ContrastImage(image(first(masked)), image(first(clear));
        wavelength_m, diameter_m, incident_power=sum(Float64, first(clear)))
    @assert isapprox(phot.reference_peak, expected["clear_peak"]; rtol=1e-3)
    radii = expected["radii"]
    contrast = Optics.contrast_profile(phot, (first(radii)-0.5):(last(radii)+0.5))
    # This experiment compares two *cropped* images at each separation,
    # so retain the off-axis clear denominator for relative throughput.
    throughput = map(masked, clear) do image, baseline
        sum(Float64, image) / sum(Float64, baseline)
    end
    contrast_error = maximum(abs, contrast ./ expected["contrast"] .- 1)
    throughput_error = maximum(abs, throughput ./ expected["throughput"] .- 1)
    @assert contrast_error < 2e-3 && throughput_error < 1e-3 (contrast_error, throughput_error)
    return (; contrast, throughput, contrast_error, throughput_error)
end

function coronagraph_control(source, name, plant, reference, amplitude, period, target)
    refs = TOML.parsefile(joinpath(@__DIR__, "reference_propagation", "spiders.toml"))
    separations = refs[name]["separations"]
    @assert first(separations) == 0 && refs["scc"]["separations"] == separations
    _, fringed, unfringed = reference
    graphs = branch_graphs(plant)
    dm = zeros(Float32, size(graph_input(unfringed, :dm_opd)))
    for graph in (values(graphs)..., fringed, unfringed)
        AG.copyto_graph_input!(graph, :dm_opd, dm)
    end
    function chopped_pair(pupil)
        reset_external_pupil!(plant)
        frames = Matrix{Float32}[]
        for (sequence, phase) in enumerate((:fringed, :unfringed))
            function emit(channel, image, metadata)
                channel === :scc || return nothing
                @assert metadata.chopped_image_kind === phase
                @assert metadata.sequence == sequence
                push!(frames, Array(image))
                return nothing
            end
            submit_pupil!(emit, plant, pupil, amplitude, period, sequence)
        end
        @assert length(frames) == 2 && frames[1] != frames[2]
        return frames
    end

    # A source displaced by q λ/D has q waves of OPD across the pupil.
    n = size(amplitude, 1)
    λ = source.configured["wavelength_um"] * 1e-6
    pupils = [Float32[q * λ * (i - (n + 1) / 2) / n for i in 1:n, j in 1:n]
        for q in separations]
    measurements = map(separations, pupils) do q, pupil
        frames = chopped_pair(pupil)
        if q in (0, 6)
            @assert chopped_pair(pupil) == frames
        end
        map((fringed, unfringed), (graphs.fringed, graphs.unfringed),
                Tuple(frames)) do cpu, live, frame
            image = scc_frame!(cpu, pupil, amplitude)
            expected = detector_expectation(source.declaration.document, "scc", "scc_detector", image)
            compare(frame, expected; image_rtol=1e-4, flux_rtol=2e-5)
            return (; cpu=image, live=scc_image(live))
        end
    end
    metric = Union{Float64,Vector{Float64}}
    results = Dict{String,Dict{String,metric}}()
    for (branch, key) in enumerate(("scc", name))
        for (label, device) in ((:cpu, CPU), (:live, target))
            label === :live && target == CPU && continue
            control, diameter = unmasked_scc(source, key, device)
            AG.copyto_graph_input!(control, :dm_opd, dm)
            clear = map(pupil -> scc_frame!(control, pupil, amplitude), pupils)
            masked = [getproperty(pair[branch], label) for pair in measurements]
            curve = check_scc_curve(masked, clear, refs[key], λ, diameter)
            platform = label === :cpu ? "cpu" : BACKEND
            results["$(key)_$(platform)"] = Dict{String,metric}(string(k) => v for (k, v) in pairs(curve))
        end
    end
    unfringed_flux = results["$(name)_cpu"]["throughput"]
    return (; on_axis=first(unfringed_flux), off_axis=unfringed_flux[only(findall(==(6), separations))],
        curves=results)
end

function replay(instrument, target, additional_replay, observe_fields!)
    authored = YAML.load_file(joinpath(instrument, "simulation", "configuration-proper.yaml"))
    selection = authored["plant"]
    definition = joinpath(instrument, selection["definition"])
    settings = selection["settings"]
    selection_chop = selection["chopping"]["scc"]
    chopping = (scc=(unfringed_graph=selection_chop["unfringed_graph"],
        initial_phase=Symbol(selection_chop["initial_phase"])),)
    @assert chopping.scc.initial_phase === :fringed
    @assert authored["source_dm_axes"] == ["y", "x"]
    pupil_axes = Tuple(authored["source_pupil_axes"])
    command_input = Symbol(authored["command_input"])
    source = IC.prepare_system(definition; settings, simulation_graph=authored["source_graph"])
    document = source.declaration.document
    period = round(Int, document["frame_period_s"] * 1e9)
    @assert period == 10_000_000
    amplitude = IC.binding_values(source.declaration, source.configured,
        document["bindings"][authored["source_amplitude_binding"]])
    @assert size(amplitude) == (102, 102) && eltype(amplitude) === Float32

    plant = IC.prepare_external_pupil(definition; settings, target, chopping)
    @assert all(exposure -> exposure.duration_ns == period, values(plant.exposures))
    graphs = branch_graphs(plant)
    coordinated = AG.optical_execution_graph(plant, :scc)
    @assert coordinated !== graphs.fringed
    owner = AG.prepared_graph_node(coordinated, :propagation)
    prefix = owner.prefix.train.plan.steps
    @assert length(prefix) == 20 && length(coordinated.nodes) == 4
    @assert prefix[9].op === :add_opd
    captured = captured_graph_node_count(coordinated)
    @assert captured == (target == CPU ? 0 : 4)
    for observation in values(plant.observations)
        @assert captured_graph_node_count(observation.response.graph) == (target == CPU ? 0 : 1)
    end

    # Use the same compiler and frozen calibrations to build independent CPU
    # graphs, but step them directly without an external-pupil coordinator.
    reference = map(("llowfs", "scc", chopping.scc.unfringed_graph)) do name
        return IC.prepare_system(definition; settings, simulation_graph=name).graph
    end
    results = NamedTuple[]
    pupil = similar(amplitude)
    previous_dm = zeros(Float32, 128, 128)
    independent_steps = [0, 0, 0]
    shared_steps = 0
    for (sequence, probe) in enumerate((0f0, 0.01f0, -0.015f0, 0.02f0))
        dm = advance_source!(pupil, source.graph, command_input, probe, pupil_axes)
        @assert size(dm) == (128, 128) && (probe == 0 ? all(iszero, dm) : any(!iszero, dm))
        # One deliberate routing mismatch exercises the ordinary independent
        # submission path. Its LLOWFS input retains the preceding physical DM.
        shared = sequence != 3
        llowfs_dm = shared ? dm : previous_dm
        !shared && @assert llowfs_dm != dm
        kind = isodd(sequence) ? :fringed : :unfringed
        active = kind === :fringed ? 2 : 3
        for (index, (graph, cpu)) in enumerate(zip(graphs, reference))
            surface = index == 1 ? llowfs_dm : dm
            AG.copyto_graph_input!(graph, :dm_opd, surface)
            AG.copyto_graph_input!(cpu, :dm_opd, surface)
            AG.copyto_graph_input!(cpu, :pupil_opd, pupil)
            AG.copyto_graph_input!(cpu, :pupil_amplitude, amplitude)
            step_graph!(cpu)
        end
        @assert graph_output(reference[2], :intensity) != graph_output(reference[3], :intensity)

        events = Symbol[]
        function emit(name, image, metadata)
            push!(events, name)
            # The first CUDA callback sees both detectors committed. On other
            # backends the SCC observation follows the LLOWFS callback.
            scc = plant.observations.scc.response.graph
            pending = name === :llowfs && BACKEND != "cuda"
            @assert graph_step_sequence(scc) == (pending ? sequence - 1 : sequence)
            index = name === :llowfs ? 1 : active
            @assert Accelerator === nothing || Accelerator.stream() == graphs[index].context.stream
            cpu_intensity = graph_output(reference[index], :intensity)
            pixels = Array(image)
            @assert metadata.pts == (sequence - 1) * period && metadata.duration == period
            @assert metadata.sequence == sequence && metadata.generation == 1
            @assert metadata.quantity === :detector_frame
            @assert metadata.frame_schema == "org.adaptiveopticssim.detector-electrons-f32/1"
            @assert get(metadata, :chopped_image_kind, nothing) === (name === :scc ? kind : nothing)
            @assert size(pixels) == (name === :llowfs ? (256, 320) : (221, 221))
            @assert metadata.sampling_m ≈ (name === :llowfs ? 30e-6 : 15e-6)
            expected = detector_expectation(document, string(name), "$(name)_detector", cpu_intensity)
            stats = compare(pixels, expected; image_rtol=1e-4, flux_rtol=2e-5)
            push!(results, (; sequence, shared, product="detector", path=string(name),
                phase=string(get(metadata, :chopped_image_kind, :none)), stats...))
            return nothing
        end

        submit_pupil!(emit, plant, pupil, amplitude, period, sequence)
        @assert events == [:llowfs, :scc]
        if shared
            shared_steps += 1
        else
            independent_steps[1] += 1
            independent_steps[active] += 1
        end
        @assert graph_step_sequence(coordinated) == shared_steps
        for (index, (path, graph)) in enumerate(pairs(graphs))
            name = index == 1 ? :llowfs : :scc
            selected = AG.optical_execution_graph(plant, name; unfringed=index == 3)
            @assert selected === (shared ? coordinated : graph)
            @assert graph_step_sequence(graph) == independent_steps[index]
            # The joint graph publishes even the inactive chopped variant.
            # Independent propagation only produces the branch(s) used here.
            (shared || index in (1, active)) || continue
            image = scc_image(graph)
            stats = compare(image, graph_output(reference[index], :intensity);
                image_rtol=1e-4, flux_rtol=2e-5)
            push!(results, (; sequence, shared, product="relative_pixel_flux", path=string(name),
                phase=index == 1 ? "none" : string(path), stats...))
        end
        observe_fields!(sequence, shared, active, coordinated, graphs, reference)
        previous_dm = dm
    end
    @assert length(results) == 19 && shared_steps == 3
    extra = if CORONAGRAPH
        allocations = BACKEND == "cuda" ?
            check_matched_allocations!(plant, pupil, amplitude, period, coordinated) : (;)
        curves = coronagraph_control(source, chopping.scc.unfringed_graph,
            plant, reference, amplitude, period, target)
        merge(allocations, curves)
    else
        additional_replay(plant, pupil, amplitude, period, coordinated)
    end
    return (; prefix_operations=length(prefix), captured_nodes=captured, shared_steps,
        independent_steps, trace_steps=0, extra...,
        comparisons=map(row -> Dict(string(key) => value for (key, value) in pairs(row)), results))
end

function main(backend, simulations, additional_replay; observe_fields! = Returns(nothing))
    BLAS.set_num_threads(1)
    Backends.set_fft_provider_threads!(1)
    @assert Threads.nthreads() == 1
    target = if Accelerator === nothing
        CPU
    else
        @assert Accelerator.functional()
        Backends.compute_device(DeviceArray(zeros(Float32, 1)))
    end
    stats = replay(joinpath(simulations, "spiders"), target, additional_replay, observe_fields!)
    revision = readchomp(`git -C $simulations rev-parse HEAD`)
    metadata = Dict("backend" => backend, "julia" => string(VERSION),
        "accelerator_package" => Accelerator === nothing ? "none" : string(pkgversion(Accelerator)),
        "adaptive_optics_sim" => string(pkgversion(AdaptiveOpticsSim)),
        "proper" => string(pkgversion(Proper)), "rtc" => string(pkgversion(PipeWireAORTC)),
        "simulations_revision" => revision)
    TOML.print(stdout, merge(metadata, Dict(string(key) => value for (key, value) in pairs(stats)));
        sorted=true)
end

if abspath(PROGRAM_FILE) == @__FILE__
    additional_replay = if TRACE
        trace_replay!
    elseif TIMING
        frames = parse(Int, ARGS[4])
        @assert frames > 0 && iseven(frames) "timing requires a positive even frame count"
        (plant, pupil, amplitude, period, coordinated) ->
            timing_replay!(plant, pupil, amplitude, period, coordinated, frames)
    else
        (plant, pupil, amplitude, period, coordinated) -> (;)
    end
    main(BACKEND, SIMULATIONS, additional_replay)
end
