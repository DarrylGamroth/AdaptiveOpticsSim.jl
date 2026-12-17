# A new graph can borrow the geometry of an idle graph. Every live input,
# modulation table, intermediate field and output must still be independent.
function check_pyramid_reuse(Storage)
    function build(opd; reuse=nothing, shift=0, modulation=2, input_quantity=:opd)
        node = pyramid_rate_node(:sensor; resolution=size(opd, 1),
            telescope_diameter_m=8, pupil_samples=8, modulation, modulation_points=4, input_quantity, field_schema="test.field/1",
            pupil_shift_x_pixels=shift, source_wavelength_m=750e-9,
            source_photon_irradiance_m2_s=1.0, opd_schema="test.opd/1",
            photon_rate_schema="test.rate/1")
        definition = algorithm_graph((node,);
            inputs=(graph_input(:opd, :sensor => input_quantity, opd),),
            outputs=(graph_output(:rate, :sensor => :photon_rate),))
        execution = opd isa Array ? StreamGraphExecution() : CapturedGraphExecution()
        graph = prepare_algorithm_graph(definition; target=compute_device(opd), execution, reuse)
        if execution isa CapturedGraphExecution
            @test captured_graph_node_count(graph) == 1
        end
        return graph
    end
    prepared(g) = AlgorithmGraphs.prepared_graph_node(g, Val(:sensor)).prepared
    function image(g)
        out = graph_output(g, Val(:rate))
        fill!(out, NaN32)
        Backends.synchronize_backend!(Backends.execution_style(out))
        step_graph!(g)
        return copy(Array(out))
    end

    @testset "Pyramid graph geometry on $Storage" begin
        opd = Float32[1e-7 * sinpi((i + 3j) / 16) for i in 1:16, j in 1:16]
        donor = build(Storage(zeros(Float32, 16, 16)))
        flat = image(donor)
        graph = build(Storage(opd); reuse=donor, modulation=1)
        a, b = prepared(donor), prepared(graph)
        @test a.workspace.pyramid_mask === b.workspace.pyramid_mask
        @test a.workspace.phasor === b.workspace.phasor
        @test a.workspace.intensity !== b.workspace.intensity
        @test a.front_end.modulation.axis_1_factors !== b.front_end.modulation.axis_1_factors
        @test graph_output(graph, Val(:rate)) !== graph_output(donor, Val(:rate))
        if Storage === Array
            @test size(a.workspace.points.field) == size(opd)
            @test a.workspace.points.field !== b.workspace.points.field
        else
            @test isnothing(b.workspace.points)
            @test a.workspace.modulation_batch.field_stack !== b.workspace.modulation_batch.field_stack
        end
        field = Storage(ComplexF32.(cispi.(2f0 .* opd ./ 750f-9)))
        electric = build(field; reuse=donor, input_quantity=:electric_field)
        ws = prepared(electric).workspace
        @test ws.pyramid_mask === a.workspace.pyramid_mask
        phase = isnothing(ws.points) ? ws.modulation_batch.pupil_phase : ws.points.field
        @test isempty(phase)
        @test image(electric) ≈ image(build(Array(field); input_quantity=:electric_field)) rtol=3f-5
        changed = image(graph)
        @test changed ≈ image(build(opd; modulation=1)) rtol=3f-5
        shifted = build(Storage(opd); reuse=donor, shift=0.75)
        @test prepared(shifted).workspace.pyramid_mask !== a.workspace.pyramid_mask
        @test image(shifted) ≈ image(build(opd; shift=0.75)) rtol=3f-5
        reset_graph!(graph)
        @test image(graph) == changed
        @test image(donor) == flat
    end
end
