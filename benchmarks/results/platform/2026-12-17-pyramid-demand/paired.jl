using AdaptiveOpticsSim, AdaptiveOpticsSim.AlgorithmGraphs, AdaptiveOpticsSim.Backends
using Statistics, LinearAlgebra
const W = AdaptiveOpticsSim.WavefrontSensors
const O = AdaptiveOpticsSim.Optics
const backend, directory = ARGS[1:2]
const experiment = get(ARGS, 3, "--paired")
experiment in ("--paired", "--prepare", "--replay-only") || error("unknown experiment")
const shapes = ((64, 4), (256, 32), (264, 32), (512, 96))
const ordinary = Ref(false)

if backend == "cpu"
    const Storage = Array
elseif backend == "cu"
    import CUDA
    const Storage = CUDA.CuArray
    const stats = CUDA.CUDACore.alloc_stats
elseif backend == "amd"
    import AMDGPU
    const Storage = AMDGPU.ROCArray
    const stats = AMDGPU.alloc_stats
else
    error("expected cpu, cu or amd")
end

if backend == "cpu" && experiment == "--paired"
    # Reproduce the dense phase cube and per-point OPD evaluation from b5c5f232.
    function W._prepare_pyramid_modulation(::Backends.ScalarCPUStyle, policy,
            n, field::Matrix, ::Type{T}) where {T}
        prepare = ordinary[] ? O.prepare_focal_plane_modulation :
            O.prepare_separable_focal_plane_modulation
        return prepare(policy, n, field, T)
    end
    function W._pyramid_pupil_intensity!(out, front, pupil,
            modulation::O.PreparedFocalPlaneModulation, scale, cycles,
            launch::L, execute!::F) where {L,F}
        return W._pyramid_points!(out, front, size(pupil.opd, 1), modulation) do dest, k
            weight = modulation.amplitude_weights[k]
            @views @. dest = scale * weight * pupil.amplitude *
                modulation.phases[:, :, k] * cispi(cycles * pupil.opd)
        end
    end
end

backend != "cpu" && experiment == "--paired" && include("fusion.jl")

function build(opd, points; reuse=nothing)
    resolution = size(opd, 1)
    node = pyramid_rate_node(:sensor; resolution, telescope_diameter_m=8,
        pupil_samples=resolution ÷ 2, modulation_points=points,
        source_wavelength_m=750e-9, source_photon_irradiance_m2_s=1.0,
        opd_schema="test.opd/1", photon_rate_schema="test.rate/1")
    definition = algorithm_graph((node,); name=:pyramid,
        inputs=(graph_input(:opd, :sensor => :opd, opd),),
        outputs=(graph_output(:rate, :sensor => :photon_rate),))
    execution = backend == "cpu" ? StreamGraphExecution() : CapturedGraphExecution()
    graph = prepare_algorithm_graph(definition; target=compute_device(opd), execution, reuse)
    @assert backend == "cpu" || captured_graph_node_count(graph) == 1
    return graph
end

function verify!(graph, opd, side, points, reference)
    n = size(opd, 1)
    flat = zeros(Float32, n, n)
    changed = Float32[1e-7 * sinpi((i + 3j) / n) for i in 1:n, j in 1:n]
    first = nothing
    image_error = flux_error = 0.0
    for (k, input) in enumerate((flat, changed, flat))
        k == 3 && reset_graph!(graph)
        copyto!(opd, input)
        fill!(graph_output(graph, Val(:rate)), NaN32)
        Backends.synchronize_backend!(Backends.execution_style(opd))
        step_graph!(graph)
        image = Array(graph_output(graph, Val(:rate)))
        @assert all(isfinite, image) && sum(image) > 0
        k == 1 && (first = image)
        k == 2 && @assert image != first
        k == 3 && @assert image == first
        path = joinpath(directory, "$side-$points-$k.bin")
        if reference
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

function check_preparation(io, side, points, pairs)
    opd = Storage(zeros(Float32, side ÷ 2, side ÷ 2))
    donor = build(opd, points)
    verify!(donor, opd, side, points, false)
    workspace(g) = AlgorithmGraphs.prepared_graph_node(g, Val(:sensor)).prepared.workspace
    build(opd, points; reuse=donor)
    GC.gc(true)
    for pair in 1:pairs
        for reuse in (isodd(pair) ? (nothing, donor) : (donor, nothing))
            count = calls()
            prep = @timed build(opd, points; reuse)
            device = calls() - count
            fresh = isnothing(reuse)
            ws = workspace(prep.value)
            @assert (parent(ws.pyramid_mask) === parent(workspace(donor).pyramid_mask)) == !fresh
            @assert ws.intensity !== workspace(donor).intensity
            println(io, join((backend, side, points, pair, fresh ? "fresh" : "reuse",
                prep.time * 1000, prep.bytes, device), ','))
            flush(io)
            verify!(prep.value, opd, side, points, false)
        end
    end
end

function run(io, side, points)
    opd = Storage(zeros(Float32, side ÷ 2, side ÷ 2))
    times = zeros(Int, backend == "cpu" ? 2 : 6)
    variants = map((:ordinary, :selected)) do mode
        ordinary[] = mode == :ordinary
        graph = build(opd, points)
        reference = backend == "cpu" && ordinary[]
        verify!(graph, opd, side, points, reference)
        measure!(times, graph)
        prep = @timed build(opd, points)
        graph = prep.value
        errors = verify!(graph, opd, side, points, reference)
        return (; mode, graph, errors, ms=prep.time * 1000, prep.bytes)
    end
    if backend != "cpu"
        copyto!(opd, Float32[1e-7 * sinpi((i + 3j) / size(opd, 1))
            for i in axes(opd, 1), j in axes(opd, 2)])
        Backends.synchronize_backend!(Backends.execution_style(opd))
        for v in variants
            step_graph!(v.graph)
        end
        @assert Array(graph_output(variants[1].graph, Val(:rate))) ==
            Array(graph_output(variants[2].graph, Val(:rate)))
    end
    GC.gc(true)
    for v in variants
        measure!(times, v.graph)
    end
    for pair in 1:6
        for v in (isodd(pair) ? variants : reverse(variants))
            host, device, refresh = measure!(times, v.graph)
            @assert device == 0 && (host == 0 || refresh) (backend, side, pair, v.mode, host, device, refresh)
            println(io, join((backend, side, points, v.mode, v.errors..., v.ms, v.bytes,
                pair, host, device, refresh, join(times, ' ')), ','))
            flush(io)
        end
    end
    for v in variants
        verify!(v.graph, opd, side, points, false)
    end
end

if experiment == "--replay-only"
    @assert backend == "cu"
    include("replay.jl")
elseif experiment == "--prepare"
    pairs = parse(Int, get(ARGS, 4, "4"))
    @assert pairs > 0 && iseven(pairs)
    # Use a fresh process with no experimental dispatch for either arm.
    open(joinpath(directory, "$backend-reuse.csv"), "w") do io
        println(io, "backend,side,points,pair,mode,prep_ms,prep_bytes,device_calls")
        for (side, points) in shapes
            check_preparation(io, side, points, pairs)
        end
    end
else
    open(joinpath(directory, "$backend.csv"), "w") do io
        println(io, "backend,side,points,mode,image_error,flux_error,prep_ms,prep_bytes,pair,host_bytes,device_calls,refresh,ns")
        for (side, points) in shapes
            run(io, side, points)
        end
    end
end
