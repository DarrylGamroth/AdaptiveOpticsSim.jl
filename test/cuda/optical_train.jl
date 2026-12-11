# This grid requires nonzero cuFFT work areas on the RTX 3080 with cuFFT 12.5.
# Other devices may select a transform that needs no temporary storage.
function check_cuda_optical_workspace(field, model, out, graph)
    stats = CUDA.CUDACore.alloc_stats
    Optics.propagate!(out, field, model)
    step_graph!(graph)
    before = stats.alloc_count
    host = @allocated Optics.propagate!(out, field, model)
    replay = @allocated step_graph!(graph)
    @test stats.alloc_count == before
    @test host == replay == 0
end

@testset "CUDA optical FFT storage survives capture and reset" begin
    input = randn(Xoshiro(82), ComplexF64, 640, 640)
    field = train_graph_field(CUDA.CuArray(input))
    cpu = train_graph_field(input)
    reference = FresnelPropagation(cpu; distance_m=745)
    expected = propagation_output(cpu, reference)
    Optics.propagate!(expected, cpu, reference)

    plan = Optics.FresnelPropagationPlan(field; distance_m=745)
    model = prepare_optical_train(field, plan)
    out = propagation_output(field, model)
    relay = optical_train_node(:relay, plan; input_schema="incident/1", output_schema="relay/1")
    definition = algorithm_graph((relay,);
        inputs=(graph_input(:light, :relay => :input, field.values),),
        outputs=(graph_output(:field, :relay => :output),))
    graph = prepare_algorithm_graph(definition; target=Backends.compute_device(field.values))
    @test captured_graph_node_count(graph) == 1
    check_cuda_optical_workspace(field, model, out, graph)
    result = graph_output(graph, Val(:field))
    @test Array(result) ≈ expected.values rtol=1e-12
    @test Array(result) == Array(out.values)
    reset_graph!(graph)
    GC.gc()
    @test all(iszero, Array(result))
    step_graph!(graph)
    @test Array(result) == Array(out.values)
end
