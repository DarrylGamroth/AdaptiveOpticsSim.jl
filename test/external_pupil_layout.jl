# No diffraction. Each observation must report |gain × pupil amplitude|²,
# independent of its position, boundary names and the other exposure clocks.
function test_external_pupil_layout(target, execution)
    n = 10
    function branch(gain)
        config = (; resolution=n, pupil_resolution=n, diameter_m=0.005,
            wavelength_um=1.4, steps=((op="multiply", amplitude=gain),))
        train = proper_optical_train_node_factory(T=Float32)(:relay, config, (;))
        buffer() = fill!(AdaptiveOpticsSim.Backends.allocate_device_array(
            target, Float32, n, n), 0)
        definition = algorithm_graph((train,);
            inputs=(graph_input(:illumination, :relay => :pupil_amplitude, buffer()),
                graph_input(:delay, :relay => :pupil_opd, buffer())),
            outputs=(graph_output(:power, :relay => :output),))
        return prepare_algorithm_graph(definition; target, execution)
    end
    @testset "External pupil routes named observations and independent chopping" begin
        graphs = (monitor=branch(0.5), science=branch(1.0), auxiliary=branch(0.25))
        unfringed = branch(0.125)
        plain = (output=:power, sampling_node=:relay)
        chopped = merge(plain, (; chopping=(; unfringed, initial_phase=:unfringed)))
        observations = (monitor=plain, science=chopped, auxiliary=plain)
        durations = (monitor=ModelDuration(2), science=ModelDuration(4), auxiliary=ModelDuration(8))
        input_names = (opd=:delay, amplitude=:illumination)
        domain = ntuple(_ -> UInt8(1), 16)
        opd = zeros(Float32, n, n)
        amplitude = Float32[(i + 2j) / 32 for i in 1:n, j in 1:n]
        for names in (keys(graphs), (:science, :auxiliary, :monitor))
            owner = prepare_external_pupil(NamedTuple{names}(graphs);
                exposure_durations=NamedTuple{names}(durations),
                observations=NamedTuple{names}(observations), input_names)
            if execution isa CapturedGraphExecution
                for name in names
                    graph = AlgorithmGraphs.optical_execution_graph(owner, name)
                    @test AlgorithmGraphs.captured_graph_node_count(graph) > 0
                end
                alternate = AlgorithmGraphs.optical_execution_graph(owner, :science; unfringed=true)
                @test AlgorithmGraphs.captured_graph_node_count(alternate) > 0
            end
            events = NamedTuple[]
            emit(name, image, meta) = push!(events, (; name, image=Array(image), meta))
            for (sequence, (time, span)) in enumerate(((0, 1), (1, 2), (3, 2), (5, 2), (7, 1)))
                @test step_external_pupil!(emit, owner, opd, amplitude,
                    ModelTimestamp(time), ModelDuration(span);
                    domain, generation=UInt64(1), sequence=UInt64(sequence))
            end
            for (name, gains) in ((:monitor, (0.5, 0.5, 0.5, 0.5)),
                    (:science, (0.125, 1.0)), (:auxiliary, (0.25,)))
                products = filter(e -> e.name == name, events)
                @test length(products) == length(gains)
                for (product, gain) in zip(products, gains)
                    @test product.image ≈ abs2.(gain .* amplitude) rtol=2e-6
                end
            end
            @test [e.meta.chopped_image_kind for e in events if e.name == :science] ==
                [:unfringed, :fringed]
            @test all(e -> e.name == :science || !haskey(e.meta, :chopped_image_kind), events)
            reset_external_pupil!(owner)
        end
    end
end
