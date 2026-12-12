# Export AOS samples with their original flux for independent propagation checks.
const target, directory = ARGS
if target == "cuda"
    import CUDA
    CUDA.allowscalar(false)
    storage(x) = CUDA.CuArray(x)
    device_stats() = (CUDA.CUDACore.alloc_stats.alloc_count, CUDA.CUDACore.alloc_stats.alloc_bytes)
elseif target == "cpu"
    storage(x) = x
    device_stats() = (0, 0)
else
    error("expected cpu or cuda")
end

using AdaptiveOpticsSim, AdaptiveOpticsSim.Optics, AdaptiveOpticsSim.AlgorithmGraphs
using LinearAlgebra, Random, Test
include(joinpath(@__DIR__, "../../../../test/optical_train_graph.jl"))
BLAS.set_num_threads(1)
Backends.set_fft_provider_threads!(1)
mkpath(directory)

function input_samples(n, T)
    n == 480 && return randn(Xoshiro(21), Complex{T}, n, n)
    x = (0:n-1) .- (n - 1) / 2
    return Complex{T}[exp(-((u - 2)^2 + (v + 1)^2) / 36) *
        cispi(2 * (1.3u - 0.7v) / n) for u in x, v in x]
end

function check_replay(graph, products)
    @assert captured_graph_node_count(graph) == (target == "cuda" ? 3 : 0)
    samples = zeros(Int, 256)
    GC.gc()
    for _ in 1:8
        step_graph!(graph)
    end
    before = device_stats()
    for i in eachindex(samples)
        samples[i] = @allocated step_graph!(graph)
    end
    device = device_stats() .- before
    @assert device == (0, 0)
    saved = map(Array, products)
    reset_graph!(graph)
    GC.gc()
    step_graph!(graph)
    @assert map(Array, products) == saved
    return saved, samples
end

function export_train(n, T)
    field = train_graph_field(storage(input_samples(n, T)); pitch=0.003, wavelength=800e-9)
    # Scale each distance with N to keep the same fraction of N Δx² / λ.
    drift(z) = m -> Optics.FresnelPropagationPlan(m; distance_m=z * (n / 480))
    relay = Optics.OpticalTrainPlan(field, drift(745), drift(5001.0002))
    plane = Optics.propagation_output_metadata(relay)
    focus = Optics.FraunhoferPropagationPlan(plane)
    @assert focus.params.output_sampling_rad == 800e-9 / (n * 0.003)
    sensor = Optics.OpticalTrainPlan(plane, drift(-320), Optics.FraunhoferPropagationPlan)
    graph = prepare_algorithm_graph(train_graph_definition(field, relay, focus, sensor);
        target=Backends.compute_device(field.values))
    products = (AlgorithmGraphs.prepared_graph_node(graph, Val(:relay)).output.values,
        graph_output(graph, Val(:science)), graph_output(graph, Val(:sensor)))
    outputs, samples = check_replay(graph, products)
    @assert Array(field.values) == input_samples(n, T)
    for (name, data) in zip(("input", "relay", "focal", "image"), (Array(field.values), outputs...))
        write(joinpath(directory, "$target-$T-$n-$name.bin"), data)
    end
    println("$target $T $n 256 steps, host bytes=$(sum(samples)), ",
        "nonzero steps=$(count(!iszero, samples)), device bytes=0, reset passed")
end

for T in (Float32, Float64), n in (63, 64, 480)
    export_train(n, T)
end

# Hold the pitch and beam fixed as the grid crosses the sampling threshold.
for n in (64, 128)
    x = ((0:n-1) .- (n - 1) / 2) ./ 6
    beam = train_graph_field(storage(ComplexF64[exp(-u^2 - v^2) for u in x, v in x]);
        pitch=0.003, wavelength=800e-9)
    drift = FresnelPropagation(beam; distance_m=900)
    out = propagation_output(beam, drift)
    Optics.propagate!(out, beam, drift)
    write(joinpath(directory, "$target-$n-beam.bin"), Array(out.values))
end
