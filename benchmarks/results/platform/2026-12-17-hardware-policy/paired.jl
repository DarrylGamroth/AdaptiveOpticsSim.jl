# Run each backend in a fresh Julia process. The CPU writes reference images.
using AdaptiveOpticsSim, AdaptiveOpticsSim.AlgorithmGraphs
using AdaptiveOpticsSim.Backends
using LinearAlgebra, Statistics
const W = AdaptiveOpticsSim.WavefrontSensors
const backend, directory = ARGS
const control = Ref(false)
if backend == "cu"
    import CUDA
    const Ext = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimCUDAExt)
    const Storage = CUDA.CuArray
    const stats = CUDA.CUDACore.alloc_stats
    @show CUDA.name(CUDA.device()) pkgversion(CUDA) CUDA.cuFFT.version()
elseif backend == "amd"
    import AMDGPU
    const Ext = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimAMDGPUExt)
    const Storage = AMDGPU.ROCArray
    const stats = AMDGPU.alloc_stats
    @show AMDGPU.device() pkgversion(AMDGPU) AMDGPU.rocFFT.version()
else
    @assert backend == "cpu"
    const Storage = Array
end
if backend != "cpu"
    # Disable only the measured preferences. Keep the real device, HIP
    # compilation target, provider work-area queries and execution methods.
    function Ext._device_facts(field::Storage)
        facts = invoke(Ext._device_facts, Tuple{Any}, field)
        return control[] ? (; facts..., l2_bytes=0) : facts
    end
    @show Ext._device_facts(Storage(zeros(ComplexF32, 1, 1)))
end

function build(opd, points)
    resolution = size(opd, 1)
    node = pyramid_rate_node(:sensor; resolution, telescope_diameter_m=8,
        pupil_samples=resolution ÷ 2, modulation_points=points,
        source_wavelength_m=750e-9, source_photon_irradiance_m2_s=1.0,
        opd_schema="test.opd/1", photon_rate_schema="test.rate/1")
    definition = algorithm_graph((node,); name=:pyramid,
        inputs=(graph_input(:opd, :sensor => :opd, opd),),
        outputs=(graph_output(:rate, :sensor => :photon_rate),))
    execution = backend == "cpu" ? StreamGraphExecution() : CapturedGraphExecution()
    return prepare_algorithm_graph(definition; target=compute_device(opd), execution)
end

function storage(graph, side, points)
    backend == "cpu" && return (:scalar, 0, :scalar, :none, 0, 0)
    @assert captured_graph_node_count(graph) == 1
    batch = AlgorithmGraphs.prepared_graph_node(graph, Val(:sensor)).prepared.workspace.modulation_batch
    @assert size(batch.field_stack, 1) == side
    bytes = W._pyramid_batch_storage(batch)
    field = similar(batch.field_stack, side, side)
    policy = W._pyramid_batch_policy(Backends.execution_style(field), field, points, side ÷ 2)
    reason = policy.reason
    if reason == :default && bytes.layout == :transposed
        reason = :work_area
    end
    return (reason, bytes.batch_size, bytes.layout, bytes.callbacks, bytes.owned_bytes, bytes.work_bytes)
end

function verify(graph, opd, side, points)
    n = size(opd, 1)
    flat = zeros(Float32, n, n)
    changed = Float32[1e-7 * sinpi((i + 3j) / n) for i in 1:n, j in 1:n]
    first = nothing
    image_error = flux_error = 0.0
    for (k, input) in enumerate((flat, changed, flat))
        k == 3 && reset_graph!(graph)
        copyto!(opd, input)
        Backends.synchronize_backend!(Backends.execution_style(opd))
        step_graph!(graph)
        image = Array(graph_output(graph, Val(:rate)))
        @assert all(isfinite, image) && sum(image) > 0
        k == 1 && (first = image)
        k == 2 && @assert image != first
        k == 3 && @assert image == first
        path = joinpath(directory, "$side-$points-$k.bin")
        if backend == "cpu"
            write(path, image)
        else
            ref = read!(path, similar(image))
            image_error = max(image_error, norm(Float64.(image) - ref) / norm(Float64.(ref)))
            flux_error = max(flux_error, abs(sum(Float64, image) / sum(Float64, ref) - 1))
        end
    end
    @assert image_error < 1e-4 && flux_error < 2e-5
    return image_error, flux_error
end

function block!(times, graph)
    for i in eachindex(times)
        start = time_ns()
        step_graph!(graph)
        times[i] = time_ns() - start
    end
end

calls() = backend == "cpu" ? 0 : stats.alloc_count
stamp() = backend == "amd" ? AMDGPU.memory_stats().last_updated : 0
function measure!(times, graph)
    before = stamp()
    count = calls()
    host = @allocated block!(times, graph)
    return host, calls() - count, before != stamp()
end

function run(io, side, points)
    opd = Storage(zeros(Float32, side ÷ 2, side ÷ 2))
    modes = backend == "cpu" ? (:selected,) : (:ordinary, :selected)
    times = zeros(Int, backend == "cpu" ? 2 : 6)
    variants = map(modes) do mode
        control[] = mode == :ordinary
        graph = build(opd, points)
        verify(graph, opd, side, points)
        measure!(times, graph)
        prep = @timed build(opd, points)
        graph = prep.value
        memory = storage(graph, side, points)
        errors = verify(graph, opd, side, points)
        return (; mode, graph, memory, errors, ms=prep.time * 1000)
    end
    GC.gc(true)
    for v in variants
        measure!(times, v.graph)
    end
    for pair in 1:6
        for v in (isodd(pair) ? variants : reverse(variants))
            host, device, refresh = measure!(times, v.graph)
            @assert device == 0 && (host == 0 || refresh)
            println(io, join((backend, side, points, v.mode, v.memory..., v.errors..., v.ms,
                pair, host, device, refresh, join(times, ' ')), ','))
            flush(io)
        end
    end
    for v in variants
        verify(v.graph, opd, side, points)
    end
end

open(joinpath(directory, "$backend.csv"), "w") do io
    println(io, "backend,side,points,mode,reason,batch,layout,callbacks,owned_bytes,work_bytes,image_error,flux_error,prep_ms,pair,host_bytes,device_calls,refresh,ns")
    for (side, points) in ((256, 32), (264, 32), (272, 32), (512, 96))
        @show side points
        run(io, side, points)
    end
end
