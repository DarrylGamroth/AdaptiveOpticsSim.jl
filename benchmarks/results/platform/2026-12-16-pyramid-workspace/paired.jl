# Benchmark process only. Change preparation for one owner at a time, leaving
# both captured graphs on the exact same production replay methods.
include("../2026-12-16-rocfft-mask/full/replay.jl")

const variant = Ref(:current)
const preparations = Ref(0)

function W._prepare_pyramid_modulation_batch(style::Backends.AcceleratorStyle{AMDGPU.ROCBackend},
        field::AMDGPU.ROCMatrix{ComplexF32}, mask, modulation, strategy::W.PyramidPupilTiltStrategy, phase_size)
    preparations[] += 1
    if variant[] === :current
        signature = Tuple{Backends.AcceleratorStyle,Any,Any,Any,W.PyramidPupilTiltStrategy,Tuple}
        return invoke(W._prepare_pyramid_modulation_batch, signature,
            style, field, mask, modulation, strategy, phase_size)
    end

    # Reproduce bce21210 for centered AMDGPU fields outside the 512² exception.
    @assert mask.psf_centering && size(field, 1) != 512
    points = W.modulation_point_count(modulation)
    width = W._modulation_resolution(modulation)
    n = size(field, 1)
    count = W._pyramid_modulation_batch_size(points, sizeof(field))
    stack = similar(field, eltype(field), n, n, count)
    phase = similar(field, eltype(field), width, width)
    weights = similar(field, real(eltype(field)), points)
    copyto!(weights, collect(modulation.amplitude_weights))
    forward, backward, workspace = Backends._prefer_transposed_fft(stack) ?
        AMD._prepare_roc_pyramid_fft(stack, width) : W._prepare_pyramid_native_fft(stack)
    return W.PyramidModulationBatchWorkspace(stack, phase, weights,
        forward, backward, count, workspace)
end

function build(root, target, method)
    variant[] = method
    before = preparations[]
    graph = configured_graph(root, target)
    @assert preparations[] > before
    return graph
end

batch_of(graph) = pyramid_owner(graph).prepared.workspace.modulation_batch

function compare_preparations(timing, checks, root, target, first)
    label = basename(root) * "-" * String(first)
    println("Preparing ", label)
    flush(stdout)
    second = first === :current ? :previous : :current
    first_graph = build(root, target, first)
    second_graph = build(root, target, second)
    graphs = first === :current ? (; control=second_graph, combined=first_graph) :
        (; control=first_graph, combined=second_graph)
    mark = preparations[]
    @assert typeof(graphs.control) === typeof(graphs.combined)
    @assert inventory(graphs.control) == inventory(graphs.combined)
    a, b = map(batch_of, graphs)
    @assert W._pyramid_batch_storage(a) == W._pyramid_batch_storage(b)
    @assert W._pyramid_batch_storage(a).callbacks === :intensity
    @show inventory(graphs.control) W._pyramid_batch_storage(a)
    GC.gc(true)
    # The direct store consumes the complex spectrum. Compare output images
    # and the live intensity planes, skipping discarded complex scratch.
    function check!()
        parity(checks, label, graphs, nothing)
        x = Array(a.fft_workspace.callbacks.intensity.planes)
        y = Array(b.fft_workspace.callbacks.intensity.planes)
        @assert all(isfinite, x) && x == y
    end
    foreach(reset_graph!, graphs)
    initial = ntuple(2) do _
        foreach(step_graph!, graphs)
        check!()
        map(Array, graphs.control.outputs)
    end
    @assert initial[1].pupil_opd != initial[2].pupil_opd
    times = zeros(Int, 8)
    for graph in graphs
        for _ in 1:4
            @allocated frames!(times, graph)
        end
    end
    check!()
    GC.gc(true)
    for block in 1:16
        order = isodd(block) ? (:previous, :current) : (:current, :previous)
        for method in order
            graph = method === :previous ? graphs.control : graphs.combined
            measure!(timing, label, method, graph, block, times)
        end
        parity(checks, label, graphs, nothing)
    end
    @assert Array(a.fft_workspace.callbacks.intensity.planes) ==
        Array(b.fft_workspace.callbacks.intensity.planes)
    foreach(reset_graph!, graphs)
    for saved in initial
        foreach(step_graph!, graphs)
        parity(devnull, label, graphs, nothing)
        @assert map(Array, graphs.control.outputs) == saved
    end
    @assert mark == preparations[]
    println("Verified ", label)
    flush(stdout)
    return nothing
end

function trial_pair(timing, checks, root, target)
    for method in (:previous, :current)
        compare_preparations(timing, checks, root, target, method)
        GC.gc(true)
        AMDGPU.reclaim()
    end
end

run_graphs(first(ARGS), ARGS[2:end], trial_pair)
