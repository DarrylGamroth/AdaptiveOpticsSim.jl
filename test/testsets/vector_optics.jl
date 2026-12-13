const VECTOR_FIBER_REFERENCE = TOML.parsefile(
    joinpath(@__DIR__, "..", "reference_propagation", "vector_fiber_hcipy.toml"))

function vector_fixture_field(::Type{T}, kind, origin, values, prototype=values) where {T}
    storage = copyto!(similar(prototype, Complex{T}, (6, 5)), Complex{T}.(values))
    metadata = OpticalPlaneMetadata(kind, storage;
        coordinate_domain=MetricCoordinates(), sampling=(0.17, 0.23), origin,
        spectral=MonochromaticChannel(700e-9), normalization=DimensionlessNormalization(),
        spatial_measure=CellIntegratedMeasure(), coherence=CoherentFieldCombination())
    return ElectricField(metadata, storage)
end

function vector_fixture_complex(case, key)
    return reshape(complex.(case[key * "_real"], case[key * "_imag"]), 6, 5)
end

function check_vector_reference(::Type{T}, to_device=identity) where {T}
    fixture = VECTOR_FIBER_REFERENCE["vector"]
    input = vector_fixture_complex(fixture, "input")
    origin = Tuple(fixture["origin"])
    pupil = vector_fixture_field(T, PupilPlane(), origin, input, to_device(input))
    phase = T[0.7 * (origin[1] + (i - 1) * 0.17) - 0.5 * (origin[2] + (j - 1) * 0.23) +
        0.03 for i in 1:6, j in 1:5]
    state = JonesVector(Complex{T}(0.4 + 0.1im), Complex{T}(-0.2 + 0.6im))
    initial = polarize!(JonesField(pupil), pupil, state)
    app = vector_apodizing_phase_plate(initial, to_device(phase); retardance_rad=T(2.96))
    out = prepare_vector_propagation(initial, app)
    result = propagate!(out)
    @test result === vector_propagation_output(out)
    atol = T === Float64 ? 3e-13 : 8e-6
    for (value, name) in zip(field_values(result), ("app_x", "app_y"))
        @test maximum(abs, Array(value) - vector_fixture_complex(fixture, name)) <= atol
    end

    focal = vector_fixture_field(T, FocalPlane(), origin, input, to_device(input))
    focal_input = polarize!(JonesField(focal), focal, state)
    vortex = vector_vortex(focal, 2; retardance_rad=T(2.96), center_xy=(0.12, 0.07))
    apply_jones!(focal_input, focal_input, vortex)
    for (value, name) in zip(field_values(focal_input), ("vortex_x", "vortex_y"))
        @test maximum(abs, Array(value) - vector_fixture_complex(fixture, name)) <= atol
    end

    ensemble = JonesEnsemble(pupil)
    stokes_input = StokesVector(T(1), T(0.24), T(-0.32), T(0.18))
    polarize!(ensemble, pupil, stokes_input)
    model = prepare_vector_propagation(ensemble, app, polarizer(T(0.43)))
    filtered = propagate!(model)
    products = stokes!(StokesMap(filtered), filtered)
    intensity = Optics.intensity!(IntensityMap(filtered), filtered)
    for (i, result) in enumerate(stokes_values(products))
        expected = reshape(fixture["stokes_$(i - 1)"], 6, 5)
        @test maximum(abs, Array(result) - expected) <= atol
    end
    @test Array(intensity_values(intensity)) ≈ Array(first(stokes_values(products)))
end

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
    @test_throws InvalidConfiguration StokesVector(1, floatmax(Float64), floatmax(Float64), 0)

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
