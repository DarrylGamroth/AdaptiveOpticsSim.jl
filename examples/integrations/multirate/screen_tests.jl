# A one-ulp difference in a coarse sampling origin can change an entire
# feedback trajectory. Compare the two policies before a detector rounds it.
function screen_fixture(resolution, dt, speed, separation, sample_at)
    node = multilayer_atmosphere_opd_node(:air; resolution,
        telescope_diameter_m=1.22, r0=0.15, reference_wavelength_m=500e-9, L0=30.0,
        fractional_cn2=(1.0,), wind_speed=(speed,), wind_direction_deg=(144.0,),
        altitude=(5000.0,), layer_ids=(:high,), atmosphere_step=dt, sample_at,
        source_separation_arcsec=separation, source_position_angle_deg=35.0,
        low_frequency_completion=true, rng_seed=1, atmosphere_opd_schema="test.wind.m")
    return algorithm_graph((node,); outputs=(graph_output(:opd, :air => :atmosphere_opd),))
end

@testset "Stream and capture use identical moving screens" begin
    for (definition, last_step) in (
            (screen_fixture(240, 0.002, 7.0, 0.0, :endpoint), 53),
            (screen_fixture(32, 0.02, 90.0, 8.0, :midpoint), 17))
        stream = prepare_algorithm_graph(definition; target=TARGET,
            execution=StreamGraphExecution())
        capture = prepare_algorithm_graph(definition; target=TARGET,
            execution=CapturedGraphExecution())
        host = prepare_algorithm_graph(definition)
        owner = AlgorithmGraphs.prepared_graph_node(stream, Val(:air))
        layer = only(owner.atmosphere.layers)
        first_frame = Matrix{Float32}(undef, size(graph_output(stream, Val(:opd))))
        for step in 1:last_step
            step_graph!(stream)
            step_graph!(capture)
            step_graph!(host)
            observed = Array(graph_output(stream, Val(:opd)))
            step == 1 && copyto!(first_frame, observed)
            @test isequal(observed, Array(graph_output(capture, Val(:opd))))
            # Check physical drift against the independent host renderer and
            # integrated native-pixel velocity, including a negative x wind.
            @test observed ≈ graph_output(host, Val(:opd)) rtol=3e-4
            for (offset, speed) in ((owner.replay.state.offset_x, layer.params.wind_velocity_x),
                    (owner.replay.state.offset_y, layer.params.wind_velocity_y))
                expected = step * Float64(owner.atmosphere_step) * speed / layer.params.sampling_m
                @test all(x -> isapprox(x, expected; rtol=4e-6), Array(offset))
            end
        end
        for graph in (stream, capture)
            reset_graph!(graph)
            step_graph!(graph)
            @test isequal(Array(graph_output(graph, Val(:opd))), first_frame)
        end
    end
end

@testset "Padded layered propagation uses the same device offsets" begin
    node = multilayer_atmosphere_opd_node(:air; resolution=16,
        telescope_diameter_m=1.22, r0=0.15, reference_wavelength_m=500e-9, L0=30.0,
        fractional_cn2=(0.4, 0.6), wind_speed=(7.0, 11.0), wind_direction_deg=(144, 230),
        altitude=(0, 5000), layer_ids=(:ground, :high), atmosphere_step=0.002,
        source_separation_arcsec=8, source_position_angle_deg=35, sample_at=:midpoint,
        low_frequency_completion=true, rng_seed=18, atmosphere_opd_schema="test.wind.m",
        propagation=:fresnel, source_wavelength_m=800e-9, padding=5,
        amplitude_schema="test.amplitude")
    definition = algorithm_graph((node,); outputs=(
        graph_output(:opd, :air => :atmosphere_opd),
        graph_output(:amplitude, :air => :atmosphere_amplitude)))
    streamed = prepare_algorithm_graph(definition; target=TARGET,
        execution=StreamGraphExecution())
    captured = prepare_algorithm_graph(definition; target=TARGET,
        execution=CapturedGraphExecution())
    function products!(graph)
        step_graph!(graph)
        return (Array(graph_output(graph, Val(:opd))), Array(graph_output(graph, Val(:amplitude))))
    end
    saved = products!(streamed)
    @test all(a -> all(isfinite, a), saved)
    @test sum(last(saved)) > 0
    @test isequal(products!(captured), saved)
    moved = products!(streamed)
    @test moved != saved
    @test isequal(products!(captured), moved)
    for graph in (streamed, captured)
        reset_graph!(graph)
        @test isequal(products!(graph), saved)
    end
end
