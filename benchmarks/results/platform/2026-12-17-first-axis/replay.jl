using AdaptiveOpticsSim, AdaptiveOpticsSim.AlgorithmGraphs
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
    block == 0 && return
    @assert host == 0 || (device == "amd" && refresh && host == 128)
end

function validate(label, sample, field, image)
    @assert all(isfinite, image) && minimum(image) >= 0 && sum(Float64, image) > 0
    path = joinpath(results, "$label-$sample")
    if revision == "before"
        write("$path.field", field)
        write("$path.image", image)
    end
    ref = read!("$path.field", similar(field))
    ref_image = read!("$path.image", similar(image))
    field_error = norm(field - ref) / norm(ref)
    delta = Float64.(image) .- ref_image
    image_error = norm(delta) / norm(Float64.(ref_image))
    flux_error = abs(sum(delta)) / sum(Float64, ref_image)
    println("parity,$label,$sample,$field_error,$image_error,$flux_error")
    flush(stdout)
    @assert max(field_error, image_error, flux_error) < 3e-5
end

function measure(io, run!::F, label, stage, count, control=nothing) where {F}
    times = zeros(Int, count)
    if device == "cu"
        # Warm the timed loop as well as the graph, after the parity readback.
        block!(stdout, run!, times, label, stage, 0)
        block!(stdout, control, times, label, "control_" * stage, 0)
    end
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

# Rebuild the control with the same pinned field and original dense FFT.
# The two cameras run serially. No readback occurs inside the timings.
function first_plan(w)
    propagation = if device == "cpu"
        only(filter(x -> x isa P.PupilDrift, w.execution.optics)).propagation
    else
        first(filter(P._has_transforms, w.execution.segments)).propagation
    end
    return first(propagation).forward
end

function fft_run(f::F, context) where {F}
    device == "cpu" && return f
    f()
    B._synchronize_context_blocking!(context)
    graph = B._capture_prepared_device_graph(f, context)
    return function ()
        GC.@preserve f begin
            B._launch_prepared_device_graph!(graph, context)
            B._synchronize_context_blocking!(context)
        end
    end
end

# Repeat the common entrance and first forward transform. Omit all masks
# and additional propagation. The entrance restores the zero border each time.
function entrance_fft(owner, plan, context)
    field = P._scalar_train(owner).workspace.wavefront.field
    return fft_run(context) do
        P._begin_optical_train!(owner)
        plan * field
        return nothing
    end
end

function measure_fft(io, label, graph, owner)
    w = P._scalar_train(owner).workspace
    side = size(w.wavefront.field, 1)
    workspace = Proper.fft_workspace(w.context)
    forward, backward = Proper.ensure_fft_plans!(workspace, side, side,
        Proper.fft_planning_style(w.context))
    padded = Proper._padded_propagation_ffts!(workspace, forward, backward)
    dense = Proper._propagation_plan(forward, padded)
    B._with_prepared_device_execution_context(graph.context) do
        run! = entrance_fft(owner, first_plan(w), graph.context)
        control = entrance_fft(owner, dense, graph.context)
        control()
        ref = copy(Array(w.wavefront.field))
        run!()
        @assert isapprox(Array(w.wavefront.field), ref; rtol=3e-5)
        measure(io, run!, label, "fft", device == "cpu" ? 2 : 24, control)
    end
end

function full_execution(w)
    if device == "cpu"
        @assert w.execution isa P.PupilExecution
        drift = only(filter(x -> x isa P.PupilDrift, w.execution.optics))
        @assert first(drift.propagation).forward isa P.PupilFFT
        return nothing
    end
    e = w.execution
    index = findfirst(P._has_transforms, e.segments)
    segment = e.segments[index]
    initial = first(segment.propagation)
    @assert initial.forward isa P.PupilFFT
    n = size(e.field, 1)
    dense, _ = Proper.ensure_fft_plans!(Proper.fft_workspace(w.context), n, n,
        Proper.fft_planning_style(w.context))
    transforms = Base.setindex(segment.propagation,
        P._with_forward_plan(initial, dense, typeof(dense)), 1)
    replacement = P.TrainPropagationSegment(transforms, segment.multipliers,
        segment.tail, segment.screen)
    return P.PreparedTrainExecution(Base.setindex(e.segments, replacement, index),
        e.geometry, e.field, e.empty, e.phase)
end

function full_grid(train::P.OpticalTrainOwner)
    w = train.workspace
    @assert w.pupil_only
    workspace = P.OpticalTrainWorkspace(w.wavefront, w.context, w.padded_opd,
        w.padded_amplitude, w.pupil_only, w.masks, full_execution(w))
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
    return AG.GraphCore.PreparedAlgorithmGraph(graph.name, graph.target, graph.context, nodes, execution,
        (), graph.inputs, graph.outputs, deepcopy(graph.state), graph.connections, nothing)
end

# Exercise more spatial structure than the small calibration bases.
# Thirty-two frequency pairs, with separate sine and cosine coefficients.
function mixed_opd(axis)
    opd = zeros(length(axis), length(axis))
    for k in 1:8, l in -1:2
        for (j, v) in pairs(axis), (i, u) in pairs(axis)
            sine, cosine = sincospi(2 * (k * u + l * v))
            opd[i, j] += sin(k + 4l) * sine + cos(2k - l) * cosine
        end
    end
    return Float32.(opd .* (80e-9 * sqrt(length(opd)) / norm(opd)))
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
    validate(label, "flat", Array(w.wavefront.field), flat)
    tilted = image!(400e-9)
    @assert tilted != flat
    validate(label, "tilt", Array(w.wavefront.field), tilted)
    count = name == "cal2" ? (device == "cu" ? 5 : 1) : (device == "cpu" ? 4 : 16)
    timed = if revision == "after"
        AG.copyto_graph_input!(graph, :pupil_opd, mixed_opd(axis))
        alternate = full_grid_graph(graph)
        control = () -> step_graph!(alternate)
        control()
        dense_image = copy(Array(pixels.output))
        dense_field = copy(Array(w.wavefront.field))
        step_graph!(graph)
        mixed = copy(Array(pixels.output))
        @assert mixed != tilted
        local_field = norm(Array(w.wavefront.field) - dense_field) / norm(dense_field)
        local_image = norm(mixed - dense_image) / norm(dense_image)
        local_flux = abs(sum(Float64, mixed) / sum(Float64, dense_image) - 1)
        println("local,$label,$local_field,$local_image,$local_flux")
        flush(stdout)
        @assert max(local_field, local_image, local_flux) < 3e-5
        measure(io, () -> step_graph!(graph), label, "graph", count, control)
        mixed
    else
        measure(io, () -> step_graph!(graph), label, "graph", count)
        tilted
    end
    @assert Array(pixels.output) == timed
    revision == "after" && measure_fft(io, label, graph, owner)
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
