# Included from cuda_compiled_paths.jl with the synthetic optical model.
function sample_plant(model; alias_input=false)
    function branch(dm)
        return compiled_paths_test_graph(model; mode="reference_ratio",
            reference=ones(Float32, 8, 8), dm,
            opd=CUDA.zeros(Float32, 8, 8), amplitude=CUDA.ones(Float32, 8, 8),
            target=COMPILED_TARGET, execution=CapturedGraphExecution())
    end
    observation = (output=:fringed, sampling_node=:optics)
    period = ModelDuration(10)
    b = branch(CUDA.zeros(Float32, 8, 8))
    a = branch(alias_input ? graph_input(b, :opd) : CUDA.zeros(Float32, 8, 8))
    return prepare_external_pupil((; a, b);
        input_names=(opd=:opd, amplitude=:amplitude),
        observations=(a=observation, b=observation), exposure_durations=(a=period, b=period))
end

function test_sample_replay(plant)
    domain = ntuple(_ -> UInt8(1), 16)
    opd = zeros(Float32, 8, 8)
    amplitude = ones(Float32, 8, 8)
    function feed(emit::F, sequence, start, span; interleave=false) where {F}
        step_external_pupil!(emit, plant, opd, amplitude, ModelTimestamp(start),
            ModelDuration(span); domain, generation=UInt64(1), sequence=UInt64(sequence),
            interleave_callbacks=interleave)
    end
    quiet = Returns(nothing)
    a, b = plant.exposures
    @test plant.propagation === nothing
    @test plant.frames !== nothing
    function run(interleave)
        reset_external_pupil!(plant)
        fill!(opd, 0)
        products = Matrix{Float64}[]
        function emit(name, image, metadata)
            @test metadata.pts == 0 && metadata.duration == 10 && metadata.sequence == 1
            if name == :a
                @test b.covered_ns == 7 && b.sequence == 0
                # A callback may replace the next camera's last contribution.
                fill!(graph_output(plant.graphs.b, :fringed), 2f0)
            end
            push!(products, Array(image))
        end
        @test feed(emit, 1, 0, 2; interleave)
        opd[4, 4] = 1f-7
        @test feed(emit, 2, 2, 5; interleave)
        @test isempty(products)
        previous = Array(b.integrated)
        @test feed(emit, 3, 7, 3; interleave)
        @test length(products) == 2
        @test products[2] ≈ (previous .+ 6) ./ 10
        @test all(iszero, Array(a.integrated)) && all(iszero, Array(b.integrated))
        return products
    end
    expected = run(true)
    @test run(false) == expected
    @test run(false) == expected

    # Input validation is independent of output validity. The invalid second
    # branch must prevent the first branch from adding even a partial sample.
    reset_external_pupil!(plant)
    @test feed(quiet, 1, 0, 2)
    before = map(e -> Array(e.integrated), plant.exposures)
    dm = graph_input(plant.graphs.b, :dm)
    fill!(dm, NaN32)
    @test_throws "DM OPD" feed(quiet, 2, 2, 2)
    @test graph_failed(plant.graphs.b)
    @test map(e -> Array(e.integrated), plant.exposures) == before
    @test a.covered_ns == b.covered_ns == 2
    @test plant.state.sequence == 1
    fill!(dm, 0)
    @test run(false) == expected

    reset_external_pupil!(plant)
    @test feed(quiet, 1, 0, 7)
    previous = Array(b.integrated)
    function invalidate(name, image, metadata)
        @test name == :a
        fill!(graph_output(plant.graphs.b, :fringed), -1f0)
    end
    @test_throws "intensity must be" feed(invalidate, 2, 7, 3)
    @test a.sequence == 1 && b.sequence == 0 && b.covered_ns == 7
    @test Array(b.integrated) == previous
    @test run(false) == expected

    # A throwing first callback must still see the completed accumulator.
    # Neither its clear nor the second readout can have happened yet.
    reset_external_pupil!(plant)
    @test feed(quiet, 1, 0, 7)
    previous = Array(b.integrated)
    @test_throws "delivery stopped" feed((args...) -> error("delivery stopped"), 2, 7, 3)
    @test a.covered_ns == 10 && a.sequence == 1
    @test Array(a.integrated) ≈ 10 .* Array(a.image)
    @test b.covered_ns == 7 && b.sequence == 0 && Array(b.integrated) == previous

    # A gap discards the first exposure. Resume replay at the next boundary.
    reset_external_pupil!(plant)
    @test feed(quiet, 1, 0, 2)
    @test feed(quiet, 3, 6, 4)
    @test a.sequence == b.sequence == 0 && a.covered_ns == b.covered_ns == 0
    @test feed(quiet, 4, 10, 7)
    @test feed(quiet, 5, 17, 3)
    @test a.sequence == b.sequence == 1
end

@testset "Independent CUDA sample replay" begin
    if CUDA.driver_version() >= v"12.8" && CUDA.compiler_version() >= v"12.3"
        mktempdir() do directory
            model = compiled_paths_yaml_fixture(directory)
            @test sample_plant(model; alias_input=true).frames === nothing
            plant = sample_plant(model)
            # A graph can expose two distinct images. Its submission state
            # still has only one slot and cannot be reserved twice together.
            graph = plant.graphs.a
            repeated = prepare_external_pupil((a=graph, b=graph);
                input_names=plant.input_names,
                exposure_durations=(a=ModelDuration(10), b=ModelDuration(10)),
                observations=(a=plant.observations.a,
                    b=(output=:unfringed, sampling_node=:optics)))
            @test isnothing(repeated.frames)
            test_sample_replay(plant)
        end
    end
end
