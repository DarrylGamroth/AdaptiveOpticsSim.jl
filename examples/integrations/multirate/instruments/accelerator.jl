# Use the same driver with the 0.5.0 package and with the checkout under test.
# No transport. The device plant and the CPU controller share a frame boundary.
include("src/loop.jl")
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
    system = IC.prepare_system(spec.declaration; target=TARGET)
    @assert system.frame_period_s == 0.002f0
    @assert graph_execution_policy(system.graph) isa CapturedGraphExecution
    port = Symbol(system.declaration.document["hil"]["frame_output"])
    plant = mode === :whole ? WholePlant(system.graph) :
        separate_roots(system, mode === :host_mirror, mode !== :split)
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

function device_frames!(loop)
    (; plant, spec, rtc, owner, command, pixels, detector, pupil, history, stamps) = loop
    stamps[1] = time_ns()
    for i in eachindex(history)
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

function benchmark_instrument(folder, name, spec, modes)
    expected, _ = trial!(folder, name, spec, :whole, 0, nothing)
    control = joinpath(dirname(folder), "release", name * ".sha256")
    if basename(folder) == "release"
        write(control, history_digest(expected))
    else
        read(control, String) == history_digest(expected) ||
            error("whole-graph history differs from the 0.5.0 baseline")
    end
    accepted = Symbol[:whole]
    for mode in modes
        _, valid = trial!(folder, name, spec, mode, 0, expected)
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
    build in ("release", "candidate") || error("choose release or candidate")
    folder = joinpath(directory, backend, build)
    ispath(folder) && error("supply an unused results directory")
    mkpath(folder)
    modes = build == "release" ? () : (:split, :overlap, :host_mirror)
    for (name, digest) in CASES
        spec = inputs_for(joinpath(root, name), digest)
        benchmark_instrument(folder, name, spec, modes)
    end
end

main(ARGS)
