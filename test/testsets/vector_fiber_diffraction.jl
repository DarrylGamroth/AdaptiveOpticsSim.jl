include(joinpath(@__DIR__, "..", "..", "examples", "integrations", "vector_vortex_and_fiber.jl"))

@testset "Vector vortex chromatic leakage and sampled HCIPy fields" begin
    floors = Float64[]
    for n in (40, 80), λ_nm in (600, 700, 830)
        result = VectorVortexAndFiber.vector_vortex_lyot(n, λ_nm * 1e-9)
        ref = VECTOR_FIBER_REFERENCE["vortex_$(n)_$(λ_nm)"]
        @test result.leak ≈ ref["same"] atol=3e-13
        @test result.converted ≈ ref["converted"] atol=3e-13
        @test result.leak ≈ cospi(700 / (2λ_nm))^2 atol=3e-13
        indices = [div(n, 4) * (n + 2) + 1, n * div(n, 2) + div(n, 2) + 1,
            n * div(n, 2) + div(n, 3) + 1]
        for (axis, values) in zip(("x", "y"), field_values(result.lyot))
            expected = complex.(ref[axis * "_real"], ref[axis * "_imag"])
            @test maximum(abs, values[indices] - expected) <= 3e-13
        end
        λ_nm == 700 && push!(floors, result.converted)
    end
    @test floors[2] < floors[1]
end

@testset "Vortex fiber nulling and residual replay" begin
    check_vortex_centers(Array)
    λ = 700e-9
    instrument = VectorVortexAndFiber.fiber_characterization(λ)
    quiet = copy(field_values(instrument.pupil))
    opd = zeros(size(quiet))
    results = map(enumerate((0, 0.6, 1, 1.4))) do (i, offset)
        observed = VectorVortexAndFiber.fiber_step!(instrument, quiet, λ * offset, opd)
        expected = VECTOR_FIBER_REFERENCE["vfn"]["power_$(i - 1)"]
        @test collect(observed) ≈ expected atol=1e-11
        return observed
    end
    @test results[1][2] < 1e-28
    @test results[1][3] < 1e-28
    @test results[3][2] > 0.17
    @test results[4][3] > 0.09

    replay = VectorVortexAndFiber.atmospheric_fiber_replay()
    @test replay.residual == replay.replay
    @test replay.contrast == replay.replay_contrast
    @test all(isfinite, replay.contrast)
    @test 0 < sum(replay.contrast) < sum(replay.raw_contrast)
    @test sum(first, replay.residual) > sum(first, replay.raw)
    @test all(value -> 0 <= value <= 1,
        (coupling for result in (replay.raw, replay.residual) for frame in result for coupling in frame))
end
