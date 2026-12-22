using AdaptiveOpticsSim, AdaptiveOpticsSim.Optics, AdaptiveOpticsSim.AlgorithmGraphs
using CUDA, LinearAlgebra, Random, Statistics, Test, TOML
include(joinpath(@__DIR__, "../../test/optical_train_graph.jl"))
CUDA.allowscalar(false)
BLAS.set_num_threads(1)
Backends.set_fft_provider_threads!(1)

function graph_case(field)
    plan = Optics.FresnelPropagationPlan(field; distance_m=45)
    node = optical_train_node(:drift, plan; input_schema="incident/1", output_schema="relay/1")
    definition = algorithm_graph((node,);
        inputs=(graph_input(:light, :drift => :input, field.values),),
        outputs=(graph_output(:field, :drift => :output),))
    return prepare_algorithm_graph(definition; target=Backends.compute_device(field.values))
end

work_bytes(fft) = isnothing(fft.workarea) ? 0 : sizeof(fft.workarea)
fft_bytes(fft::Optics._NativeFresnelFFT) = work_bytes(fft.forward) + work_bytes(fft.inverse)
fft_bytes(fft::Backends._TransposedFFT) = sizeof(fft.spectrum) +
    sum(work_bytes, fft.forward) + sum(work_bytes, fft.backward)

function trial(prepare, field, reference, label)
    CUDA.synchronize()
    setup = @timed begin
        graph = prepare(() -> graph_case(field))
        CUDA.synchronize()
        graph
    end
    node = AlgorithmGraphs.prepared_graph_node(graph, Val(:drift))
    fft = only(node.model.stages).workspace
    layout = fft isa Backends._TransposedFFT ? "axes" : "native"
    @test captured_graph_node_count(graph) == 1
    step_graph!(graph)
    result = graph_output(graph, Val(:field))
    err = norm(Array(result) - reference) / norm(reference)
    @test err < (eltype(reference) === ComplexF32 ? 3e-5 : 2e-12)
    reset_graph!(graph)
    @test iszero(Array(result))
    step_graph!(graph)
    CUDA.synchronize()
    @test Array(result) ≈ reference rtol=(eltype(reference) === ComplexF32 ? 3e-5 : 2e-12)
    host = @allocated step_graph!(graph)
    device = CUDA.@allocated step_graph!(graph)
    CUDA.synchronize()
    @test host == device == 0
    times = map(1:31) do _
        1e6 * @elapsed begin
            step_graph!(graph)
            CUDA.synchronize()
        end
    end
    println(join((label, eltype(reference), size(reference, 1), layout, 1000setup.time,
        setup.bytes, fft_bytes(fft), host, device, minimum(times), median(times), maximum(times), err), ','))
end

function compare(T, n)
    input = randn(Xoshiro(399), T, n, n)
    field = train_graph_field(CuArray(input))
    cpu = train_graph_field(input)
    plan = FresnelPropagation(cpu; distance_m=45)
    out = ElectricField(cpu, plan)
    Optics.propagate!(out, cpu, plan)
    if isempty(ARGS)
        trial(f -> f(), field, out.values, "default")
        trial(f -> Backends.with_fft_tuning(f, Backends.CUDABackend()), field, out.values, "tune")
    else
        label, path = ARGS
        function cached(f)
            return Backends.with_fft_tuning(Backends.CUDABackend(); cache_path=path) do
                graph = f()
                ext = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimCUDAExt)
                @test ext._tune_ffts[].changed[] == (label == "save")
                return graph
            end
        end
        trial(cached, field, out.values, label)
    end
    @test Array(field.values) == input
end

for T in (ComplexF32, ComplexF64), n in (64, 480, 512, 640, 1024)
    compare(T, n)
end
