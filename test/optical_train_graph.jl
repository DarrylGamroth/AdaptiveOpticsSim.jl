# Count actual propagation through the first drift, independently of the graph
# step sequence. Each prepared graph receives its own counter and FFT scratch.
struct CountedDriftPlan{P} <: Optics.AbstractPropagationPlan
    drift::P
end
Optics.propagation_input_metadata(p::CountedDriftPlan) = Optics.propagation_input_metadata(p.drift)
Optics.propagation_output_metadata(p::CountedDriftPlan) = Optics.propagation_output_metadata(p.drift)

struct CountedDrift{P,M} <: Optics.AbstractPropagationModel
    plan::P
    drift::M
    calls::Base.RefValue{Int}
end
CountedDrift(drift) = CountedDrift(CountedDriftPlan(Optics.propagation_plan(drift)), drift, Ref(0))
Optics._prepare_optical_stage(field, plan::CountedDriftPlan) =
    CountedDrift(Optics._prepare_optical_stage(field, plan.drift))
function Optics.propagate!(out::ElectricField, field::ElectricField, stage::CountedDrift)
    stage.calls[] += 1
    return Optics.propagate!(out, field, stage.drift)
end

function train_graph_field(values::AbstractMatrix{Complex{T}}; kind=PupilPlane(),
        wavelength=T(800e-9), pitch=T(0.003), normalization=DimensionlessNormalization()) where {T}
    metadata = OpticalPlaneMetadata(kind, values; coordinate_domain=MetricCoordinates(),
        sampling=(pitch, pitch), spectral=MonochromaticChannel(wavelength), normalization,
        spatial_measure=CellIntegratedMeasure(), coherence=CoherentFieldCombination())
    return ElectricField(metadata, values)
end

function train_graph_optics(field)
    first_drift = FresnelPropagation(field; distance_m=745)
    mid = propagation_output(field, first_drift)
    second_drift = FresnelPropagation(mid; distance_m=5001)
    relay = propagation_output(mid, second_drift)
    science = FraunhoferPropagation(relay)
    extra_drift = FresnelPropagation(relay; distance_m=-320)
    sensor_plane = propagation_output(relay, extra_drift)
    sensor = FraunhoferPropagation(sensor_plane)
    return (; field, first_drift, mid, second_drift, relay, science, extra_drift, sensor_plane, sensor,
        focal=propagation_output(relay, science), image=IntensityMap(sensor_plane, sensor))
end

function explicit_train_graph!(p)
    Optics.propagate!(p.mid, p.field, p.first_drift)
    Optics.propagate!(p.relay, p.mid, p.second_drift)
    Optics.propagate!(p.focal, p.relay, p.science)
    Optics.propagate!(p.sensor_plane, p.relay, p.extra_drift)
    Optics.propagate!(p.image, p.sensor_plane, p.sensor)
    return (Array(p.relay.values), Array(p.focal.values), Array(p.image.values))
end

function train_graph_definition(p, first_stage=p.first_drift)
    prefix = prepare_optical_train(p.field, first_stage)
    relay = prepare_optical_train(p.field, prefix, p.second_drift)
    sensor = prepare_optical_train(p.relay, p.extra_drift, p.sensor)
    nodes = (
        optical_train_node(:relay, relay; input_schema="incident/1", output_schema="relay/1"),
        optical_train_node(:science, p.science; input_schema="relay/1", output_schema="focal/1"),
        optical_train_node(:sensor, sensor; input_schema="relay/1", output_schema="intensity/1",
            output=IntensityMap))
    return algorithm_graph(nodes;
        inputs=(graph_input(:light, :relay => :input, p.field.values),),
        links=(link(:relay => :output, :science => :input), link(:relay => :output, :sensor => :input)),
        outputs=(graph_output(:science, :science => :output), graph_output(:sensor, :sensor => :output)))
end

function test_train_graph_contracts(p, target)
    schemas = (; input_schema="incident/1", output_schema="relay/1")
    @test_throws AlgorithmGraphError optical_train_node(:bad, p.first_drift;
        schemas..., output=IntensityMap)
    unspecified = train_graph_field(p.field.values; normalization=UnspecifiedNormalization())
    @test_throws AlgorithmGraphError optical_train_node(:bad, FraunhoferPropagation(unspecified);
        schemas...)
    relay = optical_train_node(:relay, p.first_drift; schemas...)
    inputs = (graph_input(:light, :relay => :input, p.field.values),)
    outputs = (graph_output(:science, :science => :output),)
    endpoints = (:relay => :output, :science => :input)
    for mismatch in ((; wavelength=700f-9), (; pitch=0.01f0), (; normalization=PhotonRateNormalization()))
        # Array formats and schema strings match. The physical planes do not.
        field = train_graph_field(p.mid.values; kind=IntermediatePlane(), mismatch...)
        branch = optical_train_node(:science, FraunhoferPropagation(field);
            input_schema="relay/1", output_schema="focal/1")
        nodes = (relay, branch)
        direct = algorithm_graph(nodes; inputs, outputs, links=(link(endpoints...),))
        delayed = algorithm_graph(nodes; inputs, outputs,
            delayed_links=(delayed_link(endpoints..., p.mid.values),))
        @test_throws AlgorithmGraphError prepare_algorithm_graph(direct; target)
        @test_throws AlgorithmGraphError prepare_algorithm_graph(delayed; target)
    end

    # A compatible delay supplies the initial field, then the last completed relay.
    branch = optical_train_node(:science, p.second_drift;
        input_schema="relay/1", output_schema="intermediate/1")
    initial = fill!(similar(p.mid.values), 0)
    delayed = algorithm_graph((relay, branch); inputs, outputs,
        delayed_links=(delayed_link(endpoints..., initial),))
    graph = prepare_algorithm_graph(delayed; target)
    output = graph_output(graph, Val(:science))
    Optics.propagate!(p.mid, p.field, p.first_drift)
    Optics.propagate!(p.relay, p.mid, p.second_drift)
    step_graph!(graph)
    @test all(iszero, Array(output))
    step_graph!(graph)
    @test Array(output) ≈ Array(p.relay.values) rtol=64eps(Float32)
    reset_graph!(graph)
    step_graph!(graph)
    @test all(iszero, Array(output))
end

function test_optical_train_graph(selector)
    storage = Backends.array_backend_type(selector)
    @testset "Shared optical train graph ($T)" for T in (Float32, Float64)
        rng = Xoshiro(21)
        frames = ntuple(_ -> randn(rng, Complex{T}, 16, 16), 2)
        p = train_graph_optics(train_graph_field(storage(copy(first(frames)))))
        cpu = train_graph_optics(train_graph_field(copy(first(frames))))
        target = Backends.compute_device(p.field.values)
        T === Float32 && test_train_graph_contracts(p, target)
        probe = CountedDrift(p.first_drift)
        definition = train_graph_definition(p, probe)
        graph = prepare_algorithm_graph(definition; target, execution=StreamGraphExecution())
        relay = AlgorithmGraphs.prepared_graph_node(graph, Val(:relay))
        science = AlgorithmGraphs.prepared_graph_node(graph, Val(:science))
        sensor = AlgorithmGraphs.prepared_graph_node(graph, Val(:sensor))
        @test relay.input.values === p.field.values
        @test relay.output.values === science.input.values === sensor.input.values
        @test AlgorithmGraphs.graph_node_capture_capability(relay) isa AlgorithmGraphs.GraphNodeCaptureUnsupported
        @test science.output.metadata == p.focal.metadata
        @test sensor.output.metadata == p.image.metadata
        @test first(relay.model.stages).drift.workspace.scratch !== p.first_drift.workspace.scratch
        @test first(relay.model.stages).drift.plan.transfer === p.first_drift.plan.transfer
        other = prepare_algorithm_graph(definition; target)
        other_relay = AlgorithmGraphs.prepared_graph_node(other, Val(:relay))
        @test first(other_relay.model.workspace).values !== first(relay.model.workspace).values
        @test first(other_relay.model.stages).drift.workspace.scratch !==
            first(relay.model.stages).drift.workspace.scratch
        calls = first(relay.model.stages).calls
        products = (relay.output.values, graph_output(graph, Val(:science)), graph_output(graph, Val(:sensor)))
        @test products === (relay.output.values, science.output.values, sensor.output.values)
        @test calls[] == 0
        tol = T === Float32 ? 3e-5 : 1e-12
        for (step, values) in enumerate(frames)
            copyto!(p.field.values, values)
            copyto!(cpu.field.values, values)
            step_graph!(graph)
            @test calls[] == graph_step_sequence(graph) == step
            @test Array(p.field.values) == values
            expected = explicit_train_graph!(p)
            cpu_expected = explicit_train_graph!(cpu)
            for (actual, reference, cpu_reference) in zip(products, expected, cpu_expected)
                result = Array(actual)
                @test result ≈ reference rtol=64eps(T)
                @test result ≈ cpu_reference rtol=tol
                flux = eltype(result) <: Complex ? sum(abs2, result) : sum(result)
                @test flux ≈ sum(abs2, values) rtol=tol
            end
        end
        @test iszero(probe.calls[])
        @test iszero(first(other_relay.model.stages).calls[])
        before = map(Array, products)
        reset_graph!(graph)
        @test iszero(graph_step_sequence(graph)) && !graph_failed(graph) && !graph_step_pending(graph)
        @test Array(p.field.values) == last(frames)
        @test all(product -> all(iszero, Array(product)), products)
        @test graph_output(graph, Val(:science)) === products[2]
        @test graph_output(graph, Val(:sensor)) === products[3]
        step_graph!(graph)
        @test calls[] == 3 && graph_step_sequence(graph) == 1
        @test map(Array, products) == before
        if selector isa Union{Backends.CPUBackend,Backends.AMDGPUBackend} &&
                !(isdefined(@__MODULE__, :coverage_instrumented) && coverage_instrumented())
            @test optical_train_host_allocations(() -> step_graph!(graph), selector) == 0
            @test calls[] == 2 + graph_step_sequence(graph)
        end
    end
end
