@testset "Jones field and incoherent polarization" begin
    e = JonesVector(0.6, 0.8im)
    stokes = StokesVector(e)
    @test stokes.i ≈ 1
    @test stokes.q ≈ -0.28
    @test stokes.u ≈ 0
    @test stokes.v ≈ 0.96
    roundtrip = StokesVector(CoherencyMatrix(stokes))
    @test [roundtrip.i, roundtrip.q, roundtrip.u, roundtrip.v] ≈ [stokes.i, stokes.q, stokes.u, stokes.v]
    @test_throws InvalidConfiguration StokesVector(1, 0, 0, 1.01)
    @test_throws InvalidConfiguration CoherencyMatrix(0, 0, 0.01)
    largest = floatmax(Float64)
    @test_throws InvalidConfiguration CoherencyMatrix(1, 1, complex(largest, largest))
    @test_throws InvalidConfiguration StokesVector(1, floatmax(Float64), floatmax(Float64), 0)

    angle = 0.29
    c, s = cos(angle), sin(angle)
    switched = StokesVector(JonesMatrix(c, s, -s, c) * e)
    @test switched.i ≈ stokes.i
    @test switched.v ≈ stokes.v
    @test complex(switched.q, switched.u) ≈ cis(-2angle) * complex(stokes.q, stokes.u)

    angle = 0.23
    lin = JonesVector(cos(angle), sin(angle))
    for analyzer in (-0.2, 0.9, 1.5)
        after = polarizer(analyzer) * lin
        @test StokesVector(after).i ≈ cos(analyzer - angle)^2
    end
    quarter = quarter_wave_plate(0.0)
    after = quarter * JonesVector(inv(sqrt(2)), inv(sqrt(2)))
    @test StokesVector(after).v ≈ 1
    @test abs(after.y - im * after.x) < 2e-16
    matrix = retarder(0.19, 2.3)
    @test StokesVector(matrix' * matrix * e).i ≈ 1
    half = half_wave_plate(0.35)
    rotated = half * lin
    @test abs(rotated.x + im * cos(0.70 - angle)) < 3e-16
    @test abs(rotated.y + im * sin(0.70 - angle)) < 3e-16

    for T in (Float32, Float64)
        check_vector_reference(T)
    end

    fixture = VECTOR_FIBER_REFERENCE["vector"]
    origin = Tuple(fixture["origin"])
    pupil = vector_fixture_field(Float64, PupilPlane(), origin, vector_fixture_complex(fixture, "input"))
    @test_throws InvalidConfiguration JonesField(pupil, pupil)
    ensemble = polarize!(JonesEnsemble(pupil), pupil, StokesVector(1, 0, 0, 0))
    model = prepare_vector_propagation(ensemble, polarizer(0.3))
    out = propagate!(model)
    measured = Optics.intensity!(IntensityMap(out), out)
    @test intensity_values(measured) ≈ 0.5 .* abs2.(field_values(pupil))
    for mode in jones_modes(out), component in field_values(mode)
        fill!(component, complex(NaN))
    end
    @test propagate!(model) === out
    @test intensity_values(Optics.intensity!(measured, out)) ≈ 0.5 .* abs2.(field_values(pupil))
end
