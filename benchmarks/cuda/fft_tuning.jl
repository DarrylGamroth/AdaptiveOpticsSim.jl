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

# Specialize the measurement on the actual graph selected at run time.
function measure_replay(graph)
    step_graph!(graph)
    CUDA.synchronize()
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
    return host, device, times
end

function trial(prepare, field, reference, label, previous=nothing)
    CUDA.synchronize()
    if !isnothing(previous)
        # Drop the last reference only after staging the next input. Collect
        # outside the timer, leaving CUDA.jl to drain its queue normally.
        ARGS[3] == "release" && (previous[] = nothing)
        GC.gc(true)
    end
    setup = @timed begin
        graph = prepare(() -> graph_case(field))
        CUDA.synchronize()
        graph
    end
    if length(ARGS) == 3
        println(stderr, "side=", size(reference, 1), " setup_ms=", 1000setup.time,
            " compile_ms=", 1000setup.compile_time, " gc_ms=", 1000setup.gctime)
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
    host, device, times = measure_replay(graph)
    println(join((label, eltype(reference), size(reference, 1), layout, 1000setup.time,
        setup.bytes, fft_bytes(fft), host, device, minimum(times), median(times), maximum(times), err), ','))
    return graph
end

function compare(T, n, previous=nothing)
    input = randn(Xoshiro(399), T, n, n)
    field = train_graph_field(CuArray(input))
    cpu = train_graph_field(input)
    plan = FresnelPropagation(cpu; distance_m=45)
    out = ElectricField(cpu, plan)
    Optics.propagate!(out, cpu, plan)
    result_graph = if isempty(ARGS)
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
        trial(cached, field, out.values, label, previous)
    end
    @test Array(field.values) == input
    return result_graph
end

# Avoid retaining the graph in the caller's stack during the release control.
@noinline function previous_graph()
    graph = compare(ComplexF64, 64)
    return Ref{Union{Nothing,typeof(graph)}}(graph)
end

# Diagnostic control only. Charge the first native calls separately on
# unrelated storage, outside the layout cache and graph preparation.
function measure_first_call(f, args...)
    CUDA.synchronize()
    sample = @timed begin
        result = Base.invokelatest(f, args...)
        CUDA.synchronize()
        result
    end
    println(stderr, f, " elapsed_ms=", 1000sample.time, " compile_ms=", 1000sample.compile_time)
    return sample.value
end

# Keep orientation fixed while changing the grid, then switch just the
# orientation. Measure each dispatch separately from the graph timer.
function transfer_control(n)
    rng = Xoshiro(409)
    input = randn(rng, ComplexF64, n, n)
    transfer = randn(rng, ComplexF64, n, n)
    values = CuArray(input)
    weights = CuArray(transfer)
    style = Backends.execution_style(values)
    for flipped in (true, false), sample in 1:2
        copyto!(values, input)
        println(stderr, "side=", n, " transposed=", flipped, " sample=", sample)
        measure_first_call(Optics._complex_hadamard_async!, style, values,
            flipped ? transpose(weights) : weights)
        @test Array(values) ≈ input .* (flipped ? transpose(transfer) : transfer)
    end
    @test Array(weights) == transfer
end

if length(ARGS) == 3 && ARGS[3] == "transfer"
    ARGS[1] == "hit" || error("transfer control requires saved choices")
    compare(ComplexF64, 64)
    transfer_control(480)
    transfer_control(64)
    compare(ComplexF64, 480)
elseif length(ARGS) == 3 && ARGS[3] in ("retain", "release")
    ARGS[1] == "hit" || error("lifetime controls require saved choices")
    let previous = previous_graph()
        GC.@preserve previous compare(ComplexF64, 480, previous)
    end
    compare(ComplexF64, 512)
elseif length(ARGS) == 3
    ARGS[1] == "hit" && ARGS[3] in ("order", "prime", "split") ||
        error("expected hit <existing choices> order|prime|split|retain|release|transfer")
    compare(ComplexF64, 64)
    if ARGS[3] in ("prime", "split")
        values64 = CUDA.ones(ComplexF64, 64, 64)
        transfer = copy(values64)
        fft = measure_first_call(Optics._native_fresnel_fft, values64)
        for _ in 1:2
            if ARGS[3] == "split"
                style = Backends.execution_style(values64)
                measure_first_call(Backends.enqueue_fft_plan!, values64, fft.forward)
                measure_first_call(Optics._complex_hadamard_async!, style, values64, transfer)
                measure_first_call(Backends.enqueue_fft_plan!, values64, fft.inverse)
            else
                measure_first_call(Optics._enqueue_fresnel!, values64, transfer, fft)
            end
        end
    else
        compare(ComplexF64, 512)
    end
    compare(ComplexF64, 480)
    compare(ComplexF64, 512)
else
    for T in (ComplexF32, ComplexF64), n in (64, 480, 512, 640, 1024)
        compare(T, n)
    end
end
