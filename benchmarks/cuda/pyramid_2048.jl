# Run in a separate process. The benchmark specializes batch preparation on
# this device array type to compare layouts without changing the prescription.
include("sensor_replay.jl")

if "--mathdx" in ARGS
    import MathDx
    @test pkgversion(MathDx) >= v"0.1.2"
    @test !isnothing(Provider._mathdx())
end

const W = WavefrontSensors
const geometry = (side=2048, width=512, points=24)
struct TrialLayout
    choice::Provider._FFTLayout
end
const selection = Ref{Union{Nothing,Tuple{Int,TrialLayout}}}(nothing)

function W._pyramid_batch_policy(style::Backends.AcceleratorStyle{CUDA.CUDABackend},
        field::CUDA.CuMatrix{ComplexF32,CUDA.DeviceMemory}, points, width)
    option = selection[]
    policy = invoke(W._pyramid_batch_policy, Tuple{typeof(style),AbstractMatrix{ComplexF32},Int,Int},
        style, field, points, width)
    isnothing(option) && return policy
    count, fft = option
    return (; policy..., limit=count, fft)
end
W._prepare_pyramid_modulation_fft(layout::TrialLayout, stack, points, width) =
    Provider._pyramid_pair(stack, width, layout.choice)

function optical_graph(option)
    (; width, points) = geometry
    selection[] = option
    source, _, _, telescope, pupil = rate_inputs(Float32, width)
    sensor = PyramidWFS(telescope; pupil_samples=128, n_pix_separation=128, n_pix_edge=64,
        modulation=3f0, modulation_points=points, T=Float32)
    graph = prepare_rate_graph(sensor, source, pupil, PyramidOpticalFrontEnd)
    batch = graph.prepared.workspace.modulation_batch
    @assert size(batch.field_stack, 1) == geometry.side
    return graph
end

function replay_checked!(graph, opd)
    copyto!(graph.prepared.input.opd, opd)
    fill!(graph.values, NaN32)
    CUDA.synchronize()
    replay!(graph.captured, graph.context)
    return Array(graph.values)
end

function compare(reference, candidate, disturbances)
    worst = maximum(disturbances) do opd
        expected = replay_checked!(reference, opd)
        actual = replay_checked!(candidate, opd)
        norm(expected - actual) / norm(expected)
    end
    @test worst < 3e-5
    times = replay_medians((reference, candidate))
    storage = W._pyramid_batch_storage(candidate.prepared.workspace.modulation_batch)
    return (storage.layout, storage.callbacks, storage.batch_size, storage.owned_bytes,
        times[1], times[2], worst)
end

function run_comparison()
    n = geometry.width
    disturbances = [Float32[amplitude * sinpi((i + 3j) / n) for i in 1:n, j in 1:n]
        for amplitude in (0.0, 7e-8, -2e-7)]
    reference = optical_graph((8, TrialLayout(false)))
    println("layout,callbacks,batch,owned_bytes,native_us,candidate_us,max_error")
    groups = isnothing(Provider._mathdx()) ? () : (8, 6, 4, 3, 2, 1)
    cases = (nothing, (4, TrialLayout(Provider.FusedMaskEndpoints)),
        (8, TrialLayout(Provider.FusedMaskEndpoints)),
        ((k, TrialLayout(Provider.DxSingle)) for k in groups)...)
    for option in cases
        GC.gc(true)
        CUDA.reclaim()
        candidate = optical_graph(option)
        println(join(compare(reference, candidate, disturbances), ','))
        flush(stdout)
    end
end
run_comparison()
