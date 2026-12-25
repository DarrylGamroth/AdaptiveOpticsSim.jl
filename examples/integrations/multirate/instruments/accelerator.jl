# Use the same driver with the 0.5.0 package and with the checkout under test.
# No transport. The device plant and the CPU controller share a frame boundary.
if get(ENV, "REVOLT_DEVICE_APPLICATION", "script") == "package"
    using AdaptiveOpticsSim.AlgorithmGraphs
    import REVOLTReplay: IC, FG, CASES, FEEDBACK, FRAMES, inputs_for, prepare_rtc,
        prepare_device_system, submit_pixels!, history_digest, YAML
else
    include("src/loop.jl")
end
include("../join.jl")
include("../device_metrics.jl")

const CORE = AlgorithmGraphs.GraphCore

# Admit precisely the pinned fork and join. Each captured graph has a private
# stream. The tail's exact inputs borrow the two outputs after both waits.
function separate_roots(system, host_mirror, overlap)
    d = system.definition
    names = CORE._node_names(d.nodes)
    @assert length(names) == 5 && names[1:3] == (:atmosphere, :pdm, :pupil_opd_composition)
    @assert isempty(d.delayed_links) && length(d.links) == 4
    @assert CORE._node_name(only(d.inputs).destination) == :pdm
    dm_link, air_link, sensor_link, detector_link = d.links
    @assert CORE._node_name(dm_link.source) == :pdm
    @assert CORE._node_name(air_link.source) == :atmosphere
    @assert all(l -> CORE._node_name(l.destination) == names[3], (dm_link, air_link))
    params(nodes) = filter(b -> CORE._node_name(b.endpoint) in nodes, d.parameters)
    captured = CapturedGraphExecution()
    air = prepare_algorithm_graph(algorithm_graph((d.nodes[1],);
        outputs=(graph_output(:air, air_link.source),), parameters=params((:atmosphere,)));
        target=TARGET, execution=captured)
    dm = algorithm_graph((d.nodes[2],); inputs=d.inputs,
        outputs=(graph_output(:surface, dm_link.source),), parameters=params((:pdm,)))
    mirror = if host_mirror
        # Copy the caller bindings once. The cold declaration is read-only.
        inputs = map(b -> graph_input(:pdm_command, b.destination, Array(b.values)), dm.inputs)
        bindings = map(b -> sparse_parameter(b.endpoint, Array(b.values)), dm.parameters)
        prepare_algorithm_graph(algorithm_graph(dm.nodes; inputs, outputs=dm.outputs,
            parameters=bindings))
    else
        prepare_algorithm_graph(dm; target=TARGET, execution=captured)
    end
    surface = graph_output(mirror, :surface)
    buffer = if host_mirror
        # Capturing the tail runs a real warm-up before the first exposure.
        staging = Backends.allocate_device_array(TARGET, eltype(surface), size(surface)...)
        fill!(staging, zero(eltype(surface)))
        fence!()
        staging
    else
        surface
    end
    rest = names[3:end]
    tail = algorithm_graph(d.nodes[3:end];
        inputs=(graph_input(:air, air_link.destination, graph_output(air, :air)),
            graph_input(:surface, dm_link.destination, buffer)),
        links=(sensor_link, detector_link), parameters=params(rest),
        outputs=filter(o -> CORE._node_name(o.source) in rest, d.outputs))
    graph = prepare_algorithm_graph(tail; target=TARGET, execution=captured)
    return (; air, mirror, graph, host_mirror, overlap)
end

struct WholePlant{G}
    graph::G
end

function submit!(plant::WholePlant, command, i)
    AlgorithmGraphs.copyto_graph_input!(plant.graph, :pdm_command, command)
    step_graph!(plant.graph)
    return nothing
end

# Use the existing grouped executor for the two independent roots. It
# already joins the two lanes before pupil composition. Only the upload
# precedes the first group, so explicitly order lane 2 after that copy.
struct GroupedPlant{G,H}
    graph::G
    uploaded::H
end

function grouped_plant(system)
    d = system.definition
    names = CORE._node_names(d.nodes)
    @assert length(names) == 5 && names[1:3] == (:atmosphere, :pdm, :pupil_opd_composition)
    @assert CORE._node_name(only(d.inputs).destination) == :pdm
    @assert isempty(d.delayed_links)
    execution = GroupedStreamGraphExecution(names[1:2], map(n -> (n,), names[3:end])...)
    graph = prepare_algorithm_graph(d; target=TARGET, execution)
    uploaded = StreamHandoff(graph.context, graph.execution.contexts[2])
    return GroupedPlant(graph, uploaded)
end

function submit!(plant::GroupedPlant, command, i)
    (; graph, uploaded) = plant
    AlgorithmGraphs.copyto_graph_input!(graph, :pdm_command, command)
    ticket = submit_branch!(graph) do execution, nodes
        signal_ready!(uploaded)
        Backends._with_prepared_device_execution_context(uploaded.consumer) do
            await_ready!(uploaded)
        end
    end
    wait_graph_step!(ticket)
    return nothing
end

function submit!(plant, command, i)
    (; air, mirror, graph) = plant
    AlgorithmGraphs.copyto_graph_input!(mirror, :pdm_command, command)
    if plant.overlap
        with_pending_step!(air) do
            step_graph!(mirror)
        end
    else
        step_graph!(air)
        step_graph!(mirror)
    end
    @assert graph_step_sequence(air) == graph_step_sequence(mirror) == i
    if plant.host_mirror
        AlgorithmGraphs.copyto_graph_input!(graph, :surface, graph_output(mirror, :surface))
    end
    step_graph!(graph)
    return nothing
end

function prepare_device_loop(spec, mode)
    system = prepare_device_system(spec, TARGET)
    @assert system.frame_period_s == 0.002f0
    @assert graph_execution_policy(system.graph) isa CapturedGraphExecution
    port = Symbol(system.declaration.document["hil"]["frame_output"])
    plant = if mode === :whole
        WholePlant(system.graph)
    elseif mode === :grouped
        grouped_plant(system)
    elseif mode === :stream
        WholePlant(prepare_algorithm_graph(system.definition; target=TARGET,
            execution=StreamGraphExecution()))
    else
        separate_roots(system, mode === :host_mirror, mode !== :split)
    end
    pixels = graph_output(plant.graph, port)
    detector = Array{eltype(pixels)}(undef, size(pixels))
    command = zeros(Float32, 277)
    rtc = prepare_rtc(spec)
    owner = FG.prepare_scheduled_inputs(rtc.graph; buffer_depth=2)
    pupil = graph_output(plant.graph, :pupil_opd)
    history = [(; raw=similar(rtc.inputs.raw), command=similar(command),
        feedback=similar(rtc.inputs[FEEDBACK]), pupil=zeros(eltype(pupil), size(pupil)))
        for _ in 1:FRAMES]
    stamps = zeros(UInt64, FRAMES + 1)
    return (; plant, spec, rtc, owner, command, pixels, detector, pupil, history, stamps)
end

function device_frames!(loop, frames=eachindex(loop.history))
    (; plant, spec, rtc, owner, command, pixels, detector, pupil, history, stamps) = loop
    stamps[first(frames)] = time_ns()
    for i in frames
        submit!(plant, command, i)
        @assert graph_step_sequence(plant.graph) == i
        copyto!(detector, pixels)
        submit_pixels!(rtc, owner, command, spec, detector, i)
        row = history[i]
        copyto!(row.raw, rtc.inputs.raw)
        copyto!(row.command, command)
        copyto!(row.feedback, rtc.inputs[FEEDBACK])
        copyto!(row.pupil, pupil)
        stamps[i + 1] = time_ns()
    end
    return nothing
end

# Equality alone admits a change in the sign of a floating-point zero.
# The release reference covers every bit of all four products.
function disagreement(history, expected)
    isnothing(expected) && return (; mismatch=0, product=:none, zeros_only=false)
    for i in eachindex(history), key in keys(history[i])
        a, b = history[i][key], expected[i][key]
        if !isequal(a, b)
            return (; mismatch=i, product=key, zeros_only=history == expected)
        end
    end
    return (; mismatch=0, product=:none, zeros_only=false)
end

function trial!(folder, name, spec, mode, trial, expected)
    start_bytes = begin_pool!()
    setup = @timed prepare_device_loop(spec, mode)
    loop = setup.value
    fence!()
    prepared = pool_used()
    result = @timed device_frames!(loop)
    fence!()
    peak = peak_used()
    peak <= 8 * 1024^3 || error("device pool budget exceeded")
    (; history, stamps) = loop
    @assert first(history).raw != last(history).raw
    @assert first(history).command != last(history).command
    @assert all(row -> all(isfinite, row.pupil), history)
    digest = history_digest(history)
    check = disagreement(history, expected)
    if !isnothing(expected)
        @assert iszero(check.mismatch) == (digest == history_digest(expected))
    end
    key = (; name, mode, trial)
    ns = diff(stamps)
    transfer_in = mode === :host_mirror ? sizeof(graph_output(loop.plant.mirror, :surface)) :
        sizeof(loop.command)
    transfer_out = sizeof(loop.detector) + sizeof(loop.pupil)
    row = (; key..., digest, check..., start_bytes, prepared, peak,
        transfer_in, transfer_out, setup_s=setup.time, setup_bytes=setup.bytes,
        run_s=result.time, run_bytes=result.bytes, gc_ms=result.gctime * 1e3,
        quantiles(ns)...)
    record!(joinpath(folder, "runs.csv"), row)
    open(joinpath(folder, "frames.csv"), "a") do io
        iszero(filesize(io)) && println(io, "name,mode,trial,frame,ns")
        for i in eachindex(ns)
            println(io, name, ',', mode, ',', trial, ',', i, ',', ns[i])
        end
    end
    println(row)
    flush(stdout)
    return history, iszero(check.mismatch)
end

function control_digest(folder, name)
    return read(joinpath(dirname(folder), "release", name * ".sha256"), String)
end

# The grouped executor also changes from captured to ordinary node execution.
# Test that difference separately with the same nodes on just one stream.
function check_streams(folder, name, spec)
    captured, _ = trial!(folder, name, spec, :whole, 0, nothing)
    @assert history_digest(captured) == control_digest(folder, name)
    serial, _ = trial!(folder, name, spec, :stream, 0, captured)
    grouped, _ = trial!(folder, name, spec, :grouped, 0, captured)
    @assert history_digest(grouped) == history_digest(serial)
    for product in keys(first(serial))
        frame = findfirst(i -> !isequal(serial[i][product], captured[i][product]),
            eachindex(serial))
        isnothing(frame) && continue
        a, b = serial[frame][product], captured[frame][product]
        different = count(!, isequal.(a, b))
        max_delta = maximum(abs, Float64.(a) .- Float64.(b))
        record!(joinpath(folder, "differences.csv"),
            (; name, product, frame, different, max_delta))
    end
    @assert history_digest(serial) == history_digest(captured)
end

function trace_instrument(folder, name, spec)
    digest = control_digest(folder, name)
    for mode in (:whole, :overlap, :grouped)
        loop = prepare_device_loop(spec, mode)
        device_frames!(loop, 1:8)
        label = name * "-" * string(mode)
        profile_range!(folder, label) do
            device_frames!(loop, 9:20)
        end
        device_frames!(loop, 21:FRAMES)
        fence!()
        actual = history_digest(loop.history)
        record!(joinpath(folder, "checks.csv"), (; name, mode, actual, valid=actual == digest))
        @assert actual == digest
    end
end

function benchmark_instrument(folder, name, spec, modes)
    expected, _ = trial!(folder, name, spec, :whole, 0, nothing)
    control = joinpath(dirname(folder), "release", name * ".sha256")
    if basename(folder) == "release"
        write(control, history_digest(expected))
    else
        control_digest(folder, name) == history_digest(expected) ||
            error("whole-graph history differs from the reference")
    end
    accepted = Symbol[:whole]
    for mode in modes
        _, valid = trial!(folder, name, spec, mode, 0, expected)
        if !valid && basename(folder) == "phase62"
            error("$name $mode changed the reference history")
        end
        valid && push!(accepted, mode)
    end
    for trial in 1:3
        for mode in (isodd(trial) ? accepted : reverse(accepted))
            _, valid = trial!(folder, name, spec, mode, trial, expected)
            valid || error("a previously admitted placement changed the trajectory")
        end
    end
end

function main(args)
    backend, root, directory, build = args
    build in ("release", "candidate", "phase61", "phase62", "trace", "streams") ||
        error("choose release, candidate, phase61, phase62, trace or streams")
    folder = joinpath(directory, backend, build)
    ispath(folder) && error("supply an unused results directory")
    mkpath(folder)
    modes = build == "release" ? () :
        build == "candidate" ? (:split, :overlap, :host_mirror) : (:overlap, :grouped)
    for (name, digest) in CASES
        spec = inputs_for(joinpath(root, name), digest)
        if build == "trace"
            trace_instrument(folder, name, spec)
        elseif build == "streams"
            check_streams(folder, name, spec)
        else
            benchmark_instrument(folder, name, spec, modes)
        end
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && main(ARGS)
