using AdaptiveOpticsSim, AdaptiveOpticsSim.AlgorithmGraphs
using SHA
using PipeWireAORTC, AdaptiveOpticsSimPipeWireHIL, Proper, YAML, FITSIO, LinearAlgebra
import AdaptiveOpticsSim.Backends as B
const AG = AlgorithmGraphs
const IC = PipeWireAORTC.InstrumentConfiguration
const P = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimProperExt)
const device, revision, root, results = ARGS
if device == "cu"
    import CUDA
    CUDA.allowscalar(false)
    const Storage = CUDA.CuArray
    const stats = CUDA.CUDACore.alloc_stats
elseif device == "amd"
    import AMDGPU
    AMDGPU.allowscalar(false)
    const Storage = AMDGPU.ROCArray
    const stats = AMDGPU.alloc_stats
else
    const Storage = Array
end
BLAS.set_num_threads(1)
B.set_fft_provider_threads!(1)
calls() = device == "cpu" ? 0 : stats.alloc_count
stamp() = device == "amd" ? AMDGPU.memory_stats().last_updated : 0

function block!(io, run!::F, times, label, stage, block) where {F}
    s = stamp()
    n = calls()
    host = @allocated for i in eachindex(times)
        start = time_ns()
        run!()
        times[i] = time_ns() - start
    end
    events = calls() - n
    refresh = stamp() != s
    println(io, join((revision, device, label, stage, block, host, events, refresh,
        join(times, ' ')), ','))
    flush(io)
    @assert events == 0
    @assert host == 0 || (device == "amd" && refresh && host == 128)
end

function measure(io, run!::F, label, stage, count, control=nothing) where {F}
    times = zeros(Int, count)
    run!()
    isnothing(control) || control()
    for block in 1:4
        if !isnothing(control) && iseven(block)
            block!(io, control, times, label, "control_" * stage, block)
        end
        block!(io, run!, times, label, stage, block)
        if !isnothing(control) && isodd(block)
            block!(io, control, times, label, "control_" * stage, block)
        end
    end
end

function check(label, sample, image)
    @assert all(isfinite, image) && minimum(image) >= 0 && sum(Float64, image) > 0
    path(d) = joinpath(results, "$label-$d-$sample.bin")
    if revision == "before"
        write(path(device), image)
    else
        ref = read!(path(device), similar(image))
        @assert isequal(ref, image)
    end
    ref = read!(path("cpu"), similar(image))
    diff = Float64.(image) .- ref
    err = norm(diff) / norm(Float64.(ref))
    flux = abs(sum(diff)) / sum(Float64, ref)
    println(label, " ", sample, " rel_l2=", err, " rel_flux=", flux)
    flush(stdout)
    @assert err < 3e-5 && flux < 3e-5
end

# Compare the complex output before the camera intensity write. Keep only
# the CPU array and a digest per backend for each illumination.
function check_field(label, sample, field)
    path = joinpath(results, "$label-$sample")
    digest = bytes2hex(sha256(reinterpret(UInt8, vec(field))))
    if revision == "before"
        write("$path-$device.sha", digest)
        device == "cpu" && write("$path.bin", field)
    else
        @assert digest == read("$path-$device.sha", String)
    end
    ref = read!("$path.bin", similar(field))
    err = norm(field - ref) / norm(ref)
    println(label, " ", sample, " field_l2=", err)
    flush(stdout)
    @assert err < 3e-5
end

function entrance(graph, owner, phase, operation=P._begin_optical_train!)
    begin!() = operation(owner, phase)
    device == "cpu" && return begin!
    context = graph.context
    native = B._with_prepared_device_execution_context(context) do
        begin!()
        B._synchronize_context_blocking!(context)
        B._capture_prepared_device_graph(context) do
            begin!()
        end
    end
    count = Ref{Csize_t}(0)
    if device == "cu"
        CUDA.CUDACore.cuGraphGetNodes(native.graph, C_NULL, count)
    else
        AMDGPU.HIP.hipGraphGetNodes(native.graph, C_NULL, count)
    end
    println("Entrance native nodes ", count[])
    flush(stdout)
    return function ()
        GC.@preserve graph owner B._with_prepared_device_execution_context(context) do
            B._launch_prepared_device_graph!(native, context)
            B._synchronize_context_blocking!(context)
        end
    end
end

# The after process also alternates the two entrances on the same inputs,
# plans and scratch. This shadow graph is used only for synchronous replay.
function full_grid(train::P.OpticalTrainOwner)
    w = train.workspace
    @assert w.pupil_only
    workspace = P.OpticalTrainWorkspace(w.wavefront, w.context, w.padded_opd,
        w.padded_amplitude, false, w.masks, w.execution)
    return P.OpticalTrainOwner(train.plan, workspace, train.pupil_opd,
        train.pupil_amplitude, train.output, train.surfaces, train.finish)
end

full_grid(owner::P.RuntimeOPDTrainOwner) = P.RuntimeOPDTrainOwner(
    full_grid(owner.train), owner.interpolation, owner.inputs, owner.entrance)

function full_grid_graph(graph)
    @assert isempty(graph.delayed_links)
    train, pixels = values(graph.nodes)
    control = P._with_owner(train, full_grid(train.owner))
    nodes = NamedTuple{keys(graph.nodes)}((control, pixels))
    execution = if device == "cpu"
        graph.execution
    else
        native = B._with_prepared_device_execution_context(graph.context) do
            AG.GraphCore._capture_frame((control.owner, pixels.owner), (), (), graph.context)
        end
        typeof(graph.execution)(native, length(nodes))
    end
    return typeof(graph)(graph.name, graph.target, graph.context, nodes, execution,
        (), graph.inputs, graph.outputs, deepcopy(graph.state))
end

function trial(io, name, branch)
    label = "$name-$branch"
    println("Preparing ", label)
    flush(stdout)
    directory = joinpath(root, name)
    plant = YAML.load_file(joinpath(directory, "simulation", "configuration.yaml"))["plant"]
    target = B.compute_device(Storage(zeros(Float32, 1)))
    execution = device == "cpu" ? StreamGraphExecution() : CapturedGraphExecution()
    graph = IC.prepare_system(joinpath(directory, plant["definition"]);
        settings=plant["settings"], simulation_graph=branch, target, execution).graph
    owner = first(values(graph.nodes)).owner
    train = P._scalar_train(owner)
    w = train.workspace
    phase = isnothing(w.execution) ? nothing : w.execution.phase
    pixels = last(values(graph.nodes)).owner
    @assert train.output === pixels.input
    @assert device == "cpu" || captured_graph_node_count(graph) == length(graph.nodes) == 2
    println(label, " ", size(train.pupil_opd), " → ", size(train.output),
        " captured=", captured_graph_node_count(graph), " interpolated=",
        !isnothing(train.plan.pupil_grid))
    n = size(graph_input(graph, :pupil_amplitude), 1)
    axis = ((1:n) .- (n + 1) / 2) ./ n
    amplitude = name == "cal2" ? Float32.(hypot.(axis, transpose(axis)) .< 0.5) :
        copy(Array(graph_input(graph, :pupil_amplitude)))
    function image!(tilt)
        opd = Float32[tilt * (u - 0.4v) for u in axis, v in axis]
        AG.copyto_graph_input!(graph, :pupil_amplitude, amplitude)
        AG.copyto_graph_input!(graph, :pupil_opd, opd)
        step_graph!(graph)
        return copy(Array(graph_output(graph, :intensity)))
    end
    flat = image!(0.0)
    check(label, "flat", flat)
    check_field(label, "flat", Array(w.wavefront.field))
    tilted = image!(400e-9)
    @assert tilted != flat
    check(label, "tilt", tilted)
    check_field(label, "tilt", Array(w.wavefront.field))
    alternate = revision == "after" ? full_grid_graph(graph) : nothing
    control = isnothing(alternate) ? nothing : () -> step_graph!(alternate)
    if !isnothing(control)
        control()
        @assert Array(pixels.output) == tilted
    end
    count = name == "cal2" ? (device == "cu" ? 5 : 1) : (device == "cpu" ? 4 : 16)
    measure(io, () -> step_graph!(graph), label, "graph", count, control)
    @assert Array(pixels.output) == tilted
    stage = entrance(graph, owner, phase)
    full_stage = isnothing(alternate) ? nothing :
        entrance(alternate, first(values(alternate.nodes)).owner, phase)
    measure(io, stage, label, "entrance", device == "cpu" ? 4 : 32, full_stage)
    reset_graph!(graph)
    @assert all(iszero, Array(pixels.output))
    @assert all(iszero, Array(w.padded_opd)) && all(iszero, Array(w.padded_amplitude))
    @assert image!(0.0) == flat
    println("Verified ", label)
    flush(stdout)
end

println(pathof(AdaptiveOpticsSim))
open(joinpath(results, "$revision-$device.csv"), "w") do io
    println(io, "revision,device,graph,stage,block,host_bytes,device_calls,refresh,ns")
    for (name, branch) in (("spiders", "llowfs"), ("cal2", "scc"), ("cal2", "llowfs"),
            ("cal2", "scc_unfringed"))
        trial(io, name, branch)
        GC.gc(true)
        device == "amd" && AMDGPU.reclaim()
        device == "cu" && CUDA.reclaim()
    end
end
