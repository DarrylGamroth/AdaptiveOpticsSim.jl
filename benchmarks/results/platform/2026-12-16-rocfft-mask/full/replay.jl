include("capture.jl")
import FITSIO, PipeWireAORTC, Proper, YAML
using SHA

function configured_graph(root, target)
    plant = YAML.load_file(joinpath(root, "simulation", "configuration.yaml"))["plant"]
    path = joinpath(root, plant["definition"])
    system = PipeWireAORTC.InstrumentConfiguration.prepare_system(path;
        settings=plant["settings"], simulation_graph=get(plant, "graph", "production"),
        target, execution=CapturedGraphExecution())
    return system.graph
end

# Independent 2-D FFTW propagation using the graph's current physical pupil.
# Check the field before binning, with CPU-side phase conversion from OPD.
function reference(graph, label)
    plan = pyramid_owner(graph).prepared
    ws, source, input = plan.workspace, plan.front_end.source, plan.input
    batch = ws.modulation_batch
    @assert length(batch.operating_weights) == batch.batch_size
    dx, dy = input.metadata.sampling
    amplitude = sqrt(Float64(W.photon_irradiance(source)) * dx * dy)
    phase = (2 / Float64(W.wavelength(source))) .* Array(input.opd)
    pupil = amplitude .* Array(input.amplitude) .* cispi.(phase)
    phases = map(Array, Optics._modulation_phase_storage(plan.front_end.modulation))
    x = (; pupil, phases, weights=Array(batch.operating_weights),
        phasor=Optics._CenteringPhasor(Array(ws.phasor)), mask=Array(ws.pyramid_mask))
    relative = errors(x, Array(batch.field_stack), Array(ws.intensity))
    println(label, " CPU relative errors ", relative)
    flush(stdout)
    @assert maximum(relative) < 5e-6
end

function products(graph)
    ws = pyramid_owner(graph).prepared.workspace
    return merge(graph.outputs, (; native_intensity=ws.intensity,
        batch_field=ws.modulation_batch.field_stack))
end

function parity(io, label, graphs, store; fields=false)
    a, b = map(products, graphs)
    @assert keys(a) == keys(b)
    step = graph_step_sequence(graphs.control)
    @assert step == graph_step_sequence(graphs.combined)
    for name in keys(a)
        name === :batch_field && !fields && continue
        u, v = a[name], b[name]
        @assert pointer(u) != pointer(v)
        x = Array(u)
        @assert all(isfinite, x)
        bytes = reinterpret(UInt8, vec(x))
        if name === :batch_field && !isnothing(store)
            # Keep the control field digest for comparison with previous runs.
            check_planes(store, x)
        else
            y = Array(v)
            @assert size(x) == size(y) && eltype(x) === eltype(y)
            @assert bytes == reinterpret(UInt8, vec(y)) (label, step, name)
        end
        if name === :native_intensity
            @assert minimum(x) >= 0 && sum(Float64, x) > 0
        end
        println(io, join((label, step, name, eltype(x), join(size(x), 'x'),
            sum(z -> Float64(abs(z)), x), bytes2hex(sha256(bytes))), ','))
    end
    flush(io)
end

function first_pair!(io, label, graphs, store)
    foreach(reset_graph!, graphs)
    return ntuple(2) do i
        foreach(step_graph!, graphs)
        parity(io, label, graphs, store; fields=i == 1)
        map(Array, graphs.control.outputs)
    end
end

function frames!(times, graph)
    for i in eachindex(times)
        t = time_ns()
        step_graph!(graph)
        times[i] = time_ns() - t
    end
end

function measure!(io, label, method, graph, block, times)
    stats = AMDGPU.memory_stats()
    stamp = stats.last_updated
    calls, bytes = AMDGPU.alloc_stats.alloc_count, AMDGPU.alloc_stats.alloc_bytes
    start = time_ns()
    host = @allocated frames!(times, graph)
    stop = time_ns()
    device = AMDGPU.alloc_stats.alloc_bytes - bytes
    events = AMDGPU.alloc_stats.alloc_count - calls
    refresh = stats.last_updated != stamp
    @assert iszero(device) && iszero(events) && (iszero(host) || refresh)
    println(io, join((label, method, block, start, stop, host, events, device,
        refresh, times...), ','))
    flush(io)
    println(label, " ", method, " ", block, " ", median(times) / 1e6,
        " ms, ", host, " host bytes")
    flush(stdout)
end

function compare!(timing, checks, label, graphs, store=nothing)
    a, b = map(inventory, graphs)
    batch = pyramid_owner(graphs.combined).prepared.workspace.modulation_batch
    @assert !isnothing(batch.fft_workspace.callbacks)
    batches = cld(length(batch.operating_weights), batch.batch_size)
    @show label size(batch.fft_workspace.tiled.forward_input) batches a b
    @assert a.logical == b.logical && a.other == b.other
    @assert a.kernels == b.kernels + (isnothing(store) ? 2 * batches : 0)
    GC.gc(true)
    initial = first_pair!(checks, label, graphs, store)
    @assert initial[1].pupil_opd != initial[2].pupil_opd
    times = zeros(Int, 8)
    for graph in graphs
        for _ in 1:4
            @allocated frames!(times, graph)
        end
    end
    parity(checks, label, graphs, store)
    GC.gc(true)
    for block in 1:16
        order = isodd(block) ? (:control, :combined) : (:combined, :control)
        for method in order
            measure!(timing, label, method, graphs[method], block, times)
        end
        parity(checks, label, graphs, store; fields=block == 16)
    end
    reference(isnothing(store) ? graphs.combined : graphs.control, label)
    @assert first_pair!(devnull, label, graphs, store) == initial
    println("Verified ", label)
    flush(stdout)
end

function trial(timing, checks, root, target)
    println("Preparing ", root)
    flush(stdout)
    control = recapture(configured_graph(root, target))
    combined = recapture(configured_graph(root, target), ComplexRate)
    compare!(timing, checks, basename(root), (; control, combined))
end

function run_graphs(out, roots, compare_graphs=trial)
    @assert Threads.nthreads() == 1 && AMDGPU.EAGER_GC[]
    AMDGPU.allowscalar(false)
    FFTW.set_num_threads(1)
    BLAS.set_num_threads(1)
    Backends.set_fft_provider_threads!(1)
    target = Backends.compute_device(AMDGPU.zeros(Float32, 1))
    @show VERSION pkgversion(AMDGPU) AMDGPU.device()
    open(joinpath(out, "timing.csv"), "w") do timing
        open(joinpath(out, "checks.csv"), "w") do checks
            for root in roots
                compare_graphs(timing, checks, root, target)
                GC.gc(true)
                AMDGPU.reclaim()
            end
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_graphs(first(ARGS), ARGS[2:end])
end
