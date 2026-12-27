using Test
include("src/loop.jl")

@testset "REVOLT detector conversion" begin
    # Rectangular shape, an incomplete SIMD block, signed zero and even ties.
    pixels = Float32[-0.5 -0.0 0.5 1.5 2.5; 3.5 4.51 65534.5 65535 prevfloat(65535.5f0)]
    expected = UInt16[0 0 0 2 2; 4 5 65534 65535 65535]
    raw = fill(UInt16(42), size(pixels))
    @test write_raw_pixels!(raw, pixels) === raw
    @test raw == expected
    @test_throws DimensionMismatch write_raw_pixels!(raw, permutedims(pixels))

    # Exercise every detector code, with a non-integer sample in each lane.
    levels = reshape(Float32.(0:65535), 128, 512) .+ 0.25f0
    codes = reshape(UInt16.(0:65535), size(levels))
    dest = .~codes
    @test write_raw_pixels!(dest, levels) == codes
    @test iszero(@allocated write_raw_pixels!(dest, levels))
    for invalid in (prevfloat(-0.5f0), 65535.5f0, NaN32, Inf32, -Inf32)
        bad = copy(levels)
        bad[end - 1] = invalid
        @test_throws InexactError write_raw_pixels!(dest, bad)
    end
    fill!(raw, UInt16(42))
    @test write_raw_pixels!(raw, Float64.(pixels)) == expected
end

function exercise(spec)
    system = IC.prepare_system(spec.declaration)
    @assert system.frame_period_s == 0.002f0
    port = Symbol(system.declaration.document["hil"]["frame_output"])
    # Bind independent arrays for the same immutable CPU prescription.
    template = deepcopy(system.definition)
    factory() = deepcopy(template)
    truth = trajectory!(system.graph, spec, port, false)
    @test first(truth).raw != last(truth).raw
    @test first(truth).command != last(truth).command
    @test any(x -> any(!iszero, x.command), truth)
    profile = AlgorithmGraphs.profile_graph_costs(factory, factory(); workers=2)
    execution = ThreadedGraphExecution(2; scheduling=:ranked, profile)
    ranked = prepare_algorithm_graph(factory(); execution)
    @test trajectory!(ranked, spec, port, true) == truth

    # Hold numerical libraries at one to require bitwise detector parity.
    # Compare moving, seeded open-loop frames on disposable graphs only.
    reference = prepare_algorithm_graph(factory())
    expected = map(1:26) do _
        step_graph!(reference)
        copy(graph_output(reference, port))
    end
    @test first(truth).raw == round.(UInt16, first(expected))
    @test any(i -> truth[i].raw != round.(UInt16, expected[i]), 2:length(truth))
    verify(g, b) = graph_output(g, port) == expected[graph_step_sequence(g)]
    choice = tune_graph_cpu(factory, factory(), (GraphCPUBudget(), GraphCPUBudget(workers=2));
        max_cores=2, max_graph_bytes=2^30, verify, warmup=5, samples=21)
    with_graph_budget(choice) do
        selected = prepare_algorithm_graph(factory(); execution=choice)
        @test trajectory!(selected, spec, port, true) == truth
    end
    println("Detector ", spec.detector, ", selected workers ", choice.budget.workers,
        ", peak command in metres ", maximum(x -> maximum(abs, x.command), truth))
end

function check_instruments(root, names)
    fft, blas = FFTW.get_num_threads(), BLAS.get_num_threads()
    try
        FFTW.set_num_threads(1)
        BLAS.set_num_threads(1)
        all(name -> any(c -> first(c) == name, CASES), names) || error("unknown instrument")
        for (name, digest) in CASES
            isempty(names) || name in names || continue
            @testset "$name closed loop" begin
                exercise(inputs_for(joinpath(root, name), digest))
            end
        end
    finally
        FFTW.set_num_threads(fft)
        BLAS.set_num_threads(blas)
    end
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    isempty(ARGS) && error("supply the adaptive-optics-simulations checkout")
    check_instruments(abspath(first(ARGS)), ARGS[2:end])
end
