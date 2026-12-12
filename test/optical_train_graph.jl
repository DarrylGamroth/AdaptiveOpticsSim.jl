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

function train_graph_optics(field; second_distance_m=5001)
    first_drift = FresnelPropagation(field; distance_m=745)
    mid = ElectricField(field, first_drift)
    second_drift = FresnelPropagation(mid; distance_m=second_distance_m)
    relay = ElectricField(mid, second_drift)
    science = FraunhoferPropagation(relay)
    extra_drift = FresnelPropagation(relay; distance_m=-320)
    sensor_plane = ElectricField(relay, extra_drift)
    sensor = FraunhoferPropagation(sensor_plane)
    return (; field, first_drift, mid, second_drift, second_distance_m, relay, science,
        extra_drift, sensor_plane, sensor,
        focal=ElectricField(relay, science), image=IntensityMap(sensor_plane, sensor))
end

function explicit_train_graph!(p)
    Optics.propagate!(p.mid, p.field, p.first_drift)
    Optics.propagate!(p.relay, p.mid, p.second_drift)
    Optics.propagate!(p.focal, p.relay, p.science)
    Optics.propagate!(p.sensor_plane, p.relay, p.extra_drift)
    Optics.propagate!(p.image, p.sensor_plane, p.sensor)
    return (Array(p.relay.values), Array(p.focal.values), Array(p.image.values))
end

# Read the supplied grid, wavelength and distance independently of the plan
# so the reference also catches any loss of precision during construction.
function train_graph_errors(p, products)
    input = Array(p.field.values)
    transfer = Array(p.second_drift.plan.transfer)
    relay, focal, image = map(Array, products)
    return setprecision(BigFloat, 256) do
        n = size(input, 1)
        dx = BigFloat(p.field.metadata.sampling[1])
        λ = BigFloat(p.field.metadata.spectral.wavelength_m)
        incident = Complex{BigFloat}.(input)
        mid = drift_reference(incident, dx, λ, 745)
        expected = drift_reference(mid, dx, λ, p.second_distance_m)
        sensor = drift_reference(expected, dx, λ, -320)
        # Unitary focal-plane sum about the physical center of the grid.
        positions = (0:n-1) .- BigFloat(n - 1) / 2
        dft = [cispi(-2u * x / n) for u in positions, x in positions]
        focus(field) = dft * field * transpose(dft) / n
        relative(a, b) = Float64(norm(a - b) / norm(b))
        flux = sum(abs2, incident)
        energies = (sum(abs2, Complex{BigFloat}.(relay)), sum(abs2, Complex{BigFloat}.(focal)),
            sum(BigFloat, image))
        return (; transfer=relative(transfer, drift_transfer_reference(n, dx, λ, p.second_distance_m)),
            relay=relative(relay, expected), focal=relative(focal, focus(expected)),
            image=relative(image, abs2.(focus(sensor))),
            flux=Float64(maximum(e -> abs(e / flux - 1), energies)))
    end
end

function test_fresnel_precision(p, products)
    T = real(eltype(p.field.values))
    errors = train_graph_errors(p, products)
    @test errors.transfer < (T === Float32 ? 5e-8 : 1e-13)
    tolerance = T === Float32 ? 2e-6 : 2e-13
    @test errors.relay < tolerance
    @test errors.focal < tolerance
    @test errors.image < tolerance
    @test errors.flux < 16eps(T)
end

function test_fresnel_sampling(selector)
    storage = Backends.array_backend_type(selector)
    pitch, wavelength = 0.003, 800e-9
    @testset "Fresnel sampling at the full-band limit" begin
        field = train_graph_field(storage(zeros(ComplexF32, 64, 64)); pitch, wavelength)
        # 64 Δx² / λ = 720 m. Both distances just beyond it round to ±720 in Float32.
        for distance_m in (0.0, 720.0, -720.0)
            @test_logs Optics.FresnelPropagationPlan(field.metadata; distance_m)
        end
        for distance_m in (nextfloat(720.0), prevfloat(-720.0))
            logs, _ = Test.collect_test_logs() do
                Optics.FresnelPropagationPlan(field.metadata; distance_m)
            end
            @test length(logs) == 1
            for log in logs
                @test log.kwargs[:distance_m] == distance_m
                @test log.kwargs[:sampling_limit_m] == 720.0
            end
        end
    end

    @testset "Gaussian beam on a $n × $n grid" for n in (64, 128)
        distance_m = 900.0
        waist = 6pitch
        x = ((0:n-1) .- (n - 1) / 2) .* (pitch / waist)
        r² = [u^2 + v^2 for u in x, v in x]
        incident = exp.(-r²)
        field = train_graph_field(storage(ComplexF64.(incident)); pitch, wavelength)
        # Widening the window at fixed pitch raises the limit from 720 to 1440 m.
        model = if n == 64
            @test_logs (:warn, r"Fresnel transfer phase") FresnelPropagation(field; distance_m)
        else
            @test_logs FresnelPropagation(field; distance_m)
        end
        out = ElectricField(field, model)
        @test_logs for _ in 1:2
            Optics.propagate!(out, field, model)
        end
        # Analytic free-space Gaussian envelope without the axial carrier.
        q = 1 + im * wavelength * distance_m / (π * waist^2)
        expected = exp.(-r² ./ q) ./ q
        actual = Array(out.values)
        @test actual ≈ expected rtol=(n == 64 ? 5e-9 : 1e-13)
        @test abs2.(actual) ≈ abs2.(expected) rtol=1e-13
        @test sum(abs2, actual) ≈ sum(abs2, incident) rtol=1e-14
    end
end

function test_mixed_fresnel_parameters(selector)
    storage = Backends.array_backend_type(selector)
    values = storage(randn(Xoshiro(21), ComplexF32, 16, 16))
    @testset "Float64 $parameter with Float32 samples" for (parameter, pitch, wavelength, distance_m) in (
            (:pitch, 0.003, 800f-9, 5001f0),
            (:wavelength, 0.003f0, 800e-9, 5001f0),
            (:distance, 0.003f0, 800f-9, 5001.0002))
        field = train_graph_field(values; pitch, wavelength)
        plan = @test_logs (:warn, r"Fresnel transfer phase") Optics.FresnelPropagationPlan(
            field.metadata; distance_m)
        @test plan.params.wavelength == wavelength
        @test plan.params.input_sampling_m == plan.params.output_sampling_m == pitch
        @test plan.params.distance_m == distance_m
        @test eltype(plan.transfer) === ComplexF32
        transfer = Array(plan.transfer)
        setprecision(BigFloat, 256) do
            reference = drift_transfer_reference(size(values, 1), BigFloat(pitch),
                BigFloat(wavelength), BigFloat(distance_m))
            @test norm(transfer - reference) / norm(reference) < 5e-8
        end
    end
end

function train_graph_definition(p, first_stage=p.first_drift)
    prefix = prepare_optical_train(p.field, first_stage)
    relay = prepare_optical_train(p.field, prefix, p.second_drift)
    sensor = prepare_optical_train(p.relay, p.extra_drift, p.sensor)
    return train_graph_definition(p.field, relay, p.science, sensor)
end

function train_graph_definition(input, relay, science, sensor)
    nodes = (
        optical_train_node(:relay, relay; input_schema="incident/1", output_schema="relay/1"),
        optical_train_node(:science, science; input_schema="relay/1", output_schema="focal/1"),
        optical_train_node(:sensor, sensor; input_schema="relay/1", output_schema="intensity/1",
            output=IntensityMap))
    return algorithm_graph(nodes;
        inputs=(graph_input(:light, :relay => :input, input.values),),
        links=(link(:relay => :output, :science => :input), link(:relay => :output, :sensor => :input)),
        outputs=(graph_output(:science, :science => :output), graph_output(:sensor, :sensor => :output)))
end

function test_train_plans(p)
    first = Optics.FresnelPropagationPlan(p.field; distance_m=745)
    prefix = Optics.OpticalTrainPlan(p.field, first)
    relay = Optics.OpticalTrainPlan(p.field.metadata, prefix,
        m -> Optics.FresnelPropagationPlan(m; distance_m=p.second_distance_m))
    junction = Optics.propagation_output_metadata(relay)
    science = Optics.FraunhoferPropagationPlan(junction)
    sensor = Optics.OpticalTrainPlan(junction,
        m -> Optics.FresnelPropagationPlan(m; distance_m=-320), Optics.FraunhoferPropagationPlan)
    @test length(relay.stages) == 2
    @test relay.stages[1] === first
    @test Optics.propagation_input_metadata(relay) == p.field.metadata
    @test junction == p.relay.metadata
    @test Optics.propagation_output_metadata(science) == p.focal.metadata
    @test Optics.propagation_output_metadata(sensor) == Optics.propagation_output_metadata(p.sensor)

    @test_throws InvalidConfiguration Optics.OpticalTrainPlan(p.field)
    @test_throws InvalidConfiguration Optics.OpticalTrainPlan(p.field, sensor)
    @test_throws InvalidConfiguration Optics.OpticalTrainPlan(p.field, relay, first)
    @test_throws InvalidConfiguration Optics.FresnelPropagationPlan(p.focal.metadata; distance_m=1)
    @test_throws InvalidConfiguration Optics.FraunhoferPropagationPlan(p.image.metadata)
    @test_throws InvalidConfiguration prepare_optical_train(p.field, sensor)

    # Nested plans can be prepared directly, with no dependency on a graph.
    combined = Optics.OpticalTrainPlan(p.field, relay, sensor)
    train = prepare_optical_train(p.field, combined)
    @test Optics.propagation_plan(train) === combined
    @test length(train.workspace) == 3
    @test train.stages[1].plan.transfer === first.transfer
    image = IntensityMap(p.field, train)
    Optics.propagate!(image, p.field, train)
    expected = explicit_train_graph!(p)
    @test Array(image.values) ≈ expected[3] rtol=64eps(eltype(image.values))
    return relay, science, sensor
end

function test_train_graph_contracts(p, target, selector)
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
    Optics.propagate!(p.mid, p.field, p.first_drift)
    Optics.propagate!(p.relay, p.mid, p.second_drift)
    execution = selector isa Backends.CPUBackend ? StreamGraphExecution() : CapturedGraphExecution()
    graph = prepare_algorithm_graph(delayed; target, execution)
    output = graph_output(graph, Val(:science))
    step_graph!(graph)
    @test all(iszero, Array(output))
    step_graph!(graph)
    @test Array(output) ≈ Array(p.relay.values) rtol=64eps(Float32)
    reset_graph!(graph)
    step_graph!(graph)
    @test all(iszero, Array(output))
end

function test_counted_relay(p, target)
    T = real(eltype(p.field.values))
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
    for step in 1:2
        step_graph!(graph)
        @test calls[] == graph_step_sequence(graph) == step
    end
    reset_graph!(graph)
    step_graph!(graph)
    @test calls[] == 3 && graph_step_sequence(graph) == 1
    expected = explicit_train_graph!(p)
    @test Array(graph_output(graph, Val(:science))) ≈ expected[2] rtol=64eps(T)
    @test Array(graph_output(graph, Val(:sensor))) ≈ expected[3] rtol=64eps(T)
    @test iszero(probe.calls[])
    @test iszero(first(other_relay.model.stages).calls[])
end

function test_external_propagation(selector)
    refs = TOML.parsefile(joinpath(@__DIR__, "reference_propagation", "fields.toml"))
    storage = Backends.array_backend_type(selector)
    @testset "HCIPy and SPECULA ($n × $n, $T)" for
            n in (7, 8), T in (Float32, Float64)
        case = only(c for c in refs["cases"] if c["n"] == n)
        # The fixture stores one vector per column, with no phase or flux fitting.
        plane(name) = hcat(case[name]...)
        wave(name) = complex.(plane(name * "_real"), plane(name * "_imag"))
        input = wave("input")
        field = train_graph_field(storage(Complex{T}.(input));
            pitch=refs["pitch_m"], wavelength=refs["wavelength_m"])
        drift = FresnelPropagation(field; distance_m=refs["distance_m"])
        lens = FraunhoferPropagation(field)
        relay = ElectricField(field, drift)
        focal = ElectricField(field, lens)
        image = IntensityMap(field, lens)
        Optics.propagate!(relay, field, drift)
        Optics.propagate!(focal, field, lens)
        Optics.propagate!(image, field, lens)

        tol = T === Float32 ? 2e-6 : 2e-12
        propagated = Array(field_values(relay))
        @test propagated ≈ wave("hcipy_fresnel") rtol=tol
        @test propagated ≈ wave("specula_fresnel") rtol=tol
        @test Array(field_values(focal)) ≈ wave("hcipy_fraunhofer") rtol=tol
        psf = Array(intensity_values(image))
        @test psf ≈ plane("specula_psf") rtol=tol
        @test sum(psf) ≈ sum(abs2, input) rtol=tol
    end
end

function test_optical_train_graph(selector)
    storage = Backends.array_backend_type(selector)
    on_cpu = selector isa Backends.CPUBackend
    test_external_propagation(selector)
    test_fresnel_sampling(selector)
    test_mixed_fresnel_parameters(selector)
    @testset "Shared optical train graph ($T samples, $P parameters)" for (T, P) in
            ((Float32, Float32), (Float64, Float64), (Float32, Float64))
        # The mixed-precision distance rounds to exactly 5001 m in Float32.
        second_distance_m = T === P ? 5001 : 5001.0002
        # Each of the three long drifts deliberately stresses phase precision on a tiny grid.
        warnings = ntuple(_ -> (:warn, r"Fresnel transfer phase"), 3)
        optics(values) = @test_logs warnings... train_graph_optics(
            train_graph_field(values; pitch=P(0.003), wavelength=P(800e-9)); second_distance_m)
        @testset "Odd-grid Fresnel precision" begin
            odd = optics(storage(randn(Xoshiro(21), Complex{T}, 15, 15)))
            test_fresnel_precision(odd, explicit_train_graph!(odd))
        end
        rng = Xoshiro(21)
        frames = ntuple(_ -> randn(rng, Complex{T}, 16, 16), 2)
        p = optics(storage(copy(first(frames))))
        # The explicit chain is already the CPU reference on the host.
        cpu = on_cpu ? p : optics(copy(first(frames)))
        target = Backends.compute_device(p.field.values)
        P === Float32 && test_train_graph_contracts(p, target, selector)
        plans = @test_logs warnings... test_train_plans(p)
        native = train_graph_definition(p.field, plans...)
        if on_cpu
            test_counted_relay(p, target)
        else
            # Neither explicit streams nor a host-only stage may bypass capture.
            grouped = GroupedStreamGraphExecution((:relay,), (:science, :sensor))
            for execution in (StreamGraphExecution(), grouped)
                @test_throws AlgorithmGraphError prepare_algorithm_graph(native; target, execution)
            end
            counted = train_graph_definition(p, CountedDrift(p.first_drift))
            @test_throws AlgorithmGraphError prepare_algorithm_graph(counted; target)
        end
        prepared = prepare_algorithm_graph(native; target)
        captured = !on_cpu
        @test graph_execution_policy(prepared) == (captured ? CapturedGraphExecution() : StreamGraphExecution())
        @test captured_graph_node_count(prepared) == (captured ? 3 : 0)
        bound = AlgorithmGraphs.prepared_graph_node(prepared, Val(:relay))
        @test Optics.propagation_plan(bound.model) === first(plans)
        test_graph_drift_destinations(prepared, p)
        test_train_graph_frames(prepared, p, cpu, frames, selector)
    end
end

function test_graph_drift_destinations(graph, p)
    relay = AlgorithmGraphs.prepared_graph_node(graph, Val(:relay))
    sensor = AlgorithmGraphs.prepared_graph_node(graph, Val(:sensor))
    mid = only(relay.model.workspace)
    sensor_plane = only(sensor.model.workspace)
    for (stage, input, output, standalone) in (
            (first(relay.model.stages), relay.input, mid, p.first_drift),
            (last(relay.model.stages), mid, relay.output, p.second_drift),
            (first(sensor.model.stages), sensor.input, sensor_plane, p.extra_drift))
        @test stage.destination === output.values
        @test !Base.mightalias(stage.destination, input.values)
        @test !Base.mightalias(stage.destination, stage.plan.transfer)
        @test stage.workspace !== standalone.workspace.fft
    end

    # Neither a shared input nor a coefficient plane is a writable destination.
    drift = first(relay.model.stages)
    for values in (relay.input.values, drift.plan.transfer)
        invalid = ElectricField(mid.metadata, values)
        @test_throws InvalidConfiguration Optics._bind_fresnel(relay.input, drift.plan, invalid)
    end
    @test_throws InvalidConfiguration Optics.propagate!(p.mid, relay.input, drift)
end

function test_train_graph_frames(graph, p, cpu, frames, selector)
    T = real(eltype(p.field.values))
    on_cpu = selector isa Backends.CPUBackend
    tol = T === Float32 ? 3e-5 : 1e-12
    relay = AlgorithmGraphs.prepared_graph_node(graph, Val(:relay))
    science = AlgorithmGraphs.prepared_graph_node(graph, Val(:science))
    sensor = AlgorithmGraphs.prepared_graph_node(graph, Val(:sensor))
    products = (relay.output.values, graph_output(graph, Val(:science)), graph_output(graph, Val(:sensor)))
    @test products === (relay.output.values, science.output.values, sensor.output.values)
    @test relay.output.values === science.input.values === sensor.input.values
    @test all(product -> all(iszero, Array(product)), products)
    for (step, values) in enumerate(frames)
        AlgorithmGraphs.copyto_graph_input!(graph, :light, values)
        ticket = step_graph_async!(graph)
        @test graph_step_pending(graph) && graph_step_sequence(graph) == step - 1
        @test_throws AlgorithmGraphError reset_graph!(graph)
        wait_graph_step!(ticket)
        @test !graph_step_pending(graph) && graph_step_sequence(graph) == step
        @test Array(p.field.values) == values
        step == 1 && test_fresnel_precision(p, products)
        expected = explicit_train_graph!(p)
        cpu_expected = if on_cpu
            expected
        else
            copyto!(cpu.field.values, values)
            explicit_train_graph!(cpu)
        end
        @test Array(only(relay.model.workspace).values) ≈ Array(cpu.mid.values) rtol=tol
        @test Array(only(sensor.model.workspace).values) ≈ Array(cpu.sensor_plane.values) rtol=tol
        for (actual, reference, cpu_reference) in zip(products, expected, cpu_expected)
            result = Array(actual)
            @test result ≈ reference rtol=64eps(T)
            if !on_cpu
                @test result ≈ cpu_reference rtol=tol
            end
            flux = eltype(result) <: Complex ? sum(abs2, result) : sum(result)
            @test flux ≈ sum(abs2, values) rtol=tol
        end
    end
    before = map(Array, products)
    reset_graph!(graph)
    @test iszero(graph_step_sequence(graph)) && !graph_failed(graph) && !graph_step_pending(graph)
    @test Array(p.field.values) == last(frames)
    @test all(product -> all(iszero, Array(product)), products)
    @test graph_output(graph, Val(:science)) === products[2]
    @test graph_output(graph, Val(:sensor)) === products[3]
    step_graph!(graph)
    @test graph_step_sequence(graph) == 1
    @test map(Array, products) == before
    if !(isdefined(@__MODULE__, :coverage_instrumented) && coverage_instrumented())
        @test optical_train_host_allocations(() -> step_graph!(graph), selector) == 0
    end
end
