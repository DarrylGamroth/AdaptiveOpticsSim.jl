# Preparation and replay are shared by the script and the opt-in host
# application. Bind the live target and the fence only in the caller.
include("../../join.jl")
include("../device_session.jl")
include("../../campaign_costs.jl")

const CORE = AlgorithmGraphs.GraphCore

# Admit precisely the pinned fork and join. Each captured graph has a private
# stream. The tail's exact inputs borrow the two outputs after both waits.
function separate_roots(system, host_mirror, overlap, target, synchronize::F) where {F}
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
        target, execution=captured)
    dm = algorithm_graph((d.nodes[2],); inputs=d.inputs,
        outputs=(graph_output(:surface, dm_link.source),), parameters=params((:pdm,)))
    mirror = if host_mirror
        # Copy the caller bindings once. The cold declaration is read-only.
        inputs = map(b -> graph_input(:pdm_command, b.destination, Array(b.values)), dm.inputs)
        bindings = map(b -> sparse_parameter(b.endpoint, Array(b.values)), dm.parameters)
        prepare_algorithm_graph(algorithm_graph(dm.nodes; inputs, outputs=dm.outputs,
            parameters=bindings))
    else
        prepare_algorithm_graph(dm; target, execution=captured)
    end
    surface = graph_output(mirror, :surface)
    buffer = if host_mirror
        # Capturing the tail runs a real warm-up before the first exposure.
        staging = Backends.allocate_device_array(target, eltype(surface), size(surface)...)
        fill!(staging, zero(eltype(surface)))
        synchronize()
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
    graph = prepare_algorithm_graph(tail; target, execution=captured)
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

function grouped_plant(system, target)
    d = system.definition
    names = CORE._node_names(d.nodes)
    @assert length(names) == 5 && names[1:3] == (:atmosphere, :pdm, :pupil_opd_composition)
    @assert CORE._node_name(only(d.inputs).destination) == :pdm
    @assert isempty(d.delayed_links)
    execution = GroupedStreamGraphExecution(names[1:2], map(n -> (n,), names[3:end])...)
    graph = prepare_algorithm_graph(d; target, execution)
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

# The whole-graph route never needs an external staging fence. Keep its
# specialization independent of backend-specific functions in Main.
prepare_captured_loop(spec, target) = prepare_device_loop(spec, :whole, target, nothing)

function prepare_device_loop(spec, mode, target, synchronize::F) where {F}
    system = prepare_device_system(spec, target)
    @assert system.frame_period_s == 0.002f0
    @assert graph_execution_policy(system.graph) isa CapturedGraphExecution
    port = Symbol(system.declaration.document["hil"]["frame_output"])
    plant = if mode === :whole
        WholePlant(system.graph)
    elseif mode === :grouped
        grouped_plant(system, target)
    elseif mode === :stream
        WholePlant(prepare_algorithm_graph(system.definition; target,
            execution=StreamGraphExecution()))
    else
        separate_roots(system, mode === :host_mirror, mode !== :split, target, synchronize)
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

function reset_loop(loop)
    plant = loop.plant
    if hasproperty(plant, :air)
        reset_graph!(plant.air)
        reset_graph!(plant.mirror)
    end
    reset_graph!(plant.graph)
    fill!(loop.command, 0f0)
    rtc = loop.rtc
    FG.reset!(rtc.graph)
    foreach(values(rtc.inputs)) do buffer
        fill!(buffer, zero(eltype(buffer)))
    end
    owner = FG.prepare_scheduled_inputs(rtc.graph; buffer_depth=2)
    return (; loop..., owner)
end
