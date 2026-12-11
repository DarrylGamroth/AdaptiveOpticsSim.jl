# Run in an environment with the checkout and, for GPU runs, the named backend.
const target_name = ARGS[1]
if target_name == "cuda"
    import CUDA
    CUDA.allowscalar(false)
    const stats = CUDA.CUDACore.alloc_stats
    sync_device() = CUDA.synchronize()
    storage(x) = CUDA.CuArray(x)
elseif target_name == "amd"
    import AMDGPU
    AMDGPU.allowscalar(false)
    const stats = AMDGPU.alloc_stats
    sync_device() = AMDGPU.synchronize()
    storage(x) = AMDGPU.ROCArray(x)
elseif target_name == "cpu"
    const stats = (alloc_count=0, alloc_bytes=0)
    sync_device() = nothing
    storage(x) = x
else
    error("expected cpu, amd or cuda")
end

using AdaptiveOpticsSim, AdaptiveOpticsSim.Optics, AdaptiveOpticsSim.AlgorithmGraphs
using LinearAlgebra, Random, Statistics, Test
include(joinpath(@__DIR__, "../../../../test/optical_train_graph.jl"))
BLAS.set_num_threads(1)
Backends.set_fft_provider_threads!(1)

function eager(input)
    relay = prepare_optical_train(input, f -> FresnelPropagation(f; distance_m=745),
        f -> FresnelPropagation(f; distance_m=5001))
    junction = propagation_output(input, relay)
    science = FraunhoferPropagation(junction)
    sensor = prepare_optical_train(junction,
        f -> FresnelPropagation(f; distance_m=-320), FraunhoferPropagation)
    return train_graph_definition(input, relay, science, sensor)
end

function planned(input)
    relay = Optics.OpticalTrainPlan(input, m -> Optics.FresnelPropagationPlan(m; distance_m=745),
        m -> Optics.FresnelPropagationPlan(m; distance_m=5001))
    junction = Optics.propagation_output_metadata(relay)
    science = Optics.FraunhoferPropagationPlan(junction)
    sensor = Optics.OpticalTrainPlan(junction,
        m -> Optics.FresnelPropagationPlan(m; distance_m=-320), Optics.FraunhoferPropagationPlan)
    return train_graph_definition(input, relay, science, sensor)
end

construct(f::F, input, ::Val{:declare}) where {F} = f(input)
construct(f::F, input, ::Val{:prepare}) where {F} =
    prepare_algorithm_graph(f(input); target=Backends.compute_device(input.values))

@noinline function sample(f::F, input, mode) where {F}
    GC.gc()
    sync_device()
    count, bytes = stats.alloc_count, stats.alloc_bytes
    t = @timed begin
        result = construct(f, input, mode)
        sync_device()
        result
    end
    GC.@preserve t return (t.time * 1e3, t.bytes, Base.gc_alloc_count(t.gcstats),
        stats.alloc_count - count, stats.alloc_bytes - bytes, t.gctime * 1e3)
end

function compare(input, mode::Val{M}, repetitions) where {M}
    builders = (eager, planned)
    results = Dict(f => NTuple{6,Float64}[] for f in builders)
    for f in builders
        sample(f, input, mode)
        sample(f, input, mode)
    end
    for j in 1:repetitions
        for f in (isodd(j) ? builders : reverse(builders))
            push!(results[f], sample(f, input, mode))
        end
    end
    for f in builders
        r = results[f]
        medians = map(i -> median(x[i] for x in r), 1:6)
        println(join(("sample", target_name, real(eltype(input.values)), M, f,
            medians..., quantile(first.(r), 0.25), quantile(first.(r), 0.75)), ','))
    end
    flush(stdout)
end

function replay(graph, reference, ::Type{T}) where {T}
    captured = captured_graph_node_count(graph)
    @assert captured == (target_name == "cpu" ? 0 : 3)
    for _ in 1:8
        step_graph!(graph)
    end
    samples = zeros(Int, 256)
    start = graph_step_sequence(graph)
    before = (stats.alloc_count, stats.alloc_bytes)
    for i in eachindex(samples)
        samples[i] = @allocated step_graph!(graph)
    end
    device = (stats.alloc_count, stats.alloc_bytes) .- before
    @assert graph_step_sequence(graph) == start + length(samples)
    println("replay,$target_name,$T,captured=$captured,host_bytes=$(sum(samples)),",
        "nonzero=$(count(!iszero, samples)),device=$device")
    @assert device == (0, 0)
    relay = AlgorithmGraphs.prepared_graph_node(graph, Val(:relay))
    products = (relay.output.values, graph_output(graph, Val(:science)), graph_output(graph, Val(:sensor)))
    actual = map(Array, products)
    input = Array(reference.field.values)
    expected = explicit_train_graph!(reference)
    cpu = explicit_train_graph!(train_graph_optics(train_graph_field(input)))
    flux = sum(abs2, ComplexF64.(input))
    for (name, data, local_ref, cpu_ref) in zip((:relay, :focal, :image), actual, expected, cpu)
        error = norm(data .- cpu_ref) / norm(cpu_ref)
        energy = eltype(data) <: Complex ? sum(abs2, ComplexF64.(data)) : sum(Float64, data)
        flux_error = abs(energy / flux - 1)
        println("agreement,$target_name,$T,$name,exact=$(data == local_ref),$error,$flux_error")
        @assert isapprox(data, local_ref; rtol=64eps(T))
        @assert max(error, flux_error) < (T === Float32 ? 3e-5 : 1e-12)
    end
    reset_graph!(graph)
    GC.gc()
    @assert all(a -> all(iszero, Array(a)), products)
    @assert Array(reference.field.values) == input
    step_graph!(graph)
    @assert map(Array, products) == actual
    println("reset,$target_name,$T,passed")
end

println("environment ", pathof(AdaptiveOpticsSim), " ", VERSION, " ", target_name)
for T in (Float32, Float64)
    input = train_graph_field(storage(randn(Xoshiro(21), Complex{T}, 480, 480)))
    repetitions = parse(Int, get(ARGS, 2, "15"))
    compare(input, Val(:declare), repetitions)
    compare(input, Val(:prepare), repetitions)
    replay(construct(planned, input, Val(:prepare)), train_graph_optics(input), T)
end
