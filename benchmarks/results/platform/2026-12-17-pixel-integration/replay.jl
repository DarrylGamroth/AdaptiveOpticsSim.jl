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

function measure(io, run!::F, label, stage, count) where {F}
    times = zeros(Int, count)
    run!()
    for block in 1:4
        s = stamp()
        n = calls()
        host = @allocated for i in eachindex(times)
            start = time_ns()
            run!()
            times[i] = time_ns() - start
        end
        events = calls() - n
        refresh = stamp() != s
        println(io, join((revision,device,label,stage,block,host,events,refresh,join(times,' ')),','))
        flush(io)
        @assert events == 0 && (host == 0 || refresh)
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

# Isolate the optical intensity write through the integrated output, with
# the actual bindings and FFT-ordered field left by the last tilted frame.
function finish!(train, pixels)
    op = hasproperty(train, :finish) ? train.finish : train.plan.output_quantity
    P._finish_optical_train!(train.workspace.wavefront, train.output, op)
    if device == "cpu"
        AG.step_graph_node!(pixels)
    else
        AG.enqueue_captured_graph_node!(pixels)
    end
    return nothing
end

function terminal(graph, train, pixels)
    if device == "cpu"
        return () -> finish!(train, pixels)
    end
    context = graph.context
    native = B._with_prepared_device_execution_context(context) do
        finish!(train, pixels)
        B._synchronize_context_blocking!(context)
        B._capture_prepared_device_graph(context) do
            finish!(train, pixels)
        end
    end
    count = Ref{Csize_t}(0)
    if device == "cu"
        CUDA.CUDACore.cuGraphGetNodes(native.graph, C_NULL, count)
    else
        AMDGPU.HIP.hipGraphGetNodes(native.graph, C_NULL, count)
    end
    println("Terminal native nodes ", count[])
    flush(stdout)
    return function ()
        GC.@preserve graph B._with_prepared_device_execution_context(context) do
            B._launch_prepared_device_graph!(native, context)
            B._synchronize_context_blocking!(context)
        end
    end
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
    train = P._scalar_train(first(values(graph.nodes)).owner)
    pixels = last(values(graph.nodes)).owner
    @assert train.output === pixels.input
    @assert device == "cpu" || captured_graph_node_count(graph) == length(graph.nodes) == 2
    println(label, " ", size(train.output), " → ", size(pixels.output),
        " captured=", captured_graph_node_count(graph), " finish=",
        hasproperty(train, :finish) ? nameof(typeof(train.finish)) : :standard)
    flush(stdout)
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
    tilted = image!(400e-9)
    @assert tilted != flat
    check(label, "tilt", tilted)
    measure(io, () -> step_graph!(graph), label, "graph", name == "cal2" ? 1 : 4)
    @assert Array(pixels.output) == tilted
    stage = terminal(graph, train, pixels)
    fill!(pixels.output, NaN32)
    B.synchronize_backend!(B.execution_style(pixels.output))
    measure(io, stage, label, "terminal", device == "cpu" ? 5 : 24)
    @assert Array(pixels.output) == tilted
    reset_graph!(graph)
    @assert all(iszero, Array(pixels.output)) && image!(0.0) == flat
    if revision == "after"
        if device == "cpu"
            # The rectangular stencil is the Cartesian product of both axes.
            rows, columns = pixels.plan.rows.indices, pixels.plan.columns.indices
            used = length(unique(rows)) * length(unique(columns))
            visits = length(rows) * length(columns)
            println(label, " used=", used, " cropped=", length(pixels.input) - used,
                " visits=", visits)
        else
            @assert pixels.validation.checked_on_write
        end
    end
    println("Verified ", label)
    flush(stdout)
end

println(pathof(AdaptiveOpticsSim))
open(joinpath(results, "$revision-$device.csv"), "w") do io
    println(io, "revision,device,graph,stage,block,host_bytes,device_calls,refresh,ns")
    for (name, branch) in (("spiders","llowfs"), ("cal2","scc"), ("cal2","llowfs"),
            ("cal2","scc_unfringed"))
        trial(io, name, branch)
        GC.gc(true)
        device == "amd" && AMDGPU.reclaim()
        device == "cu" && CUDA.reclaim()
    end
end
