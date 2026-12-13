const VECTOR_FIBER_REFERENCE = TOML.parsefile(
    joinpath(@__DIR__, "reference_propagation", "vector_fiber_hcipy.toml"))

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

function fiber_test_field(values, sampling; origin=nothing, λ=700e-9,
    spatial_measure=SpatialDensityMeasure(), coordinate_domain=MetricCoordinates())
    centering = map(Optics.axis_centering, size(values))
    origin = isnothing(origin) ? Optics.centered_grid_origin(size(values), sampling, centering) : origin
    metadata = OpticalPlaneMetadata(FocalPlane(), values; coordinate_domain,
        sampling, origin, spectral=MonochromaticChannel(λ),
        normalization=DimensionlessNormalization(),
        spatial_measure, coherence=CoherentFieldCombination())
    return ElectricField(metadata, values)
end

function check_fiber_reference(::Type{T}, to_device=identity) where {T}
    fixture = VECTOR_FIBER_REFERENCE["fiber"]
    vector = VECTOR_FIBER_REFERENCE["vector"]
    origin = Tuple(vector["origin"])
    input = Complex{T}.(vector_fixture_complex(vector, "input"))
    weights = reshape(fixture["weights"], 6, 5)
    state = JonesVector(Complex{T}(0.4 + 0.1im), Complex{T}(-0.2 + 0.6im))
    source = fiber_test_field(to_device(input), (0.17, 0.23); origin, spatial_measure=PointSampledMeasure())
    field = polarize!(JonesField(source), source, state)
    gaussian = GaussianFiberMode(0.315; center_m=(0.14, -0.11))
    coupler = prepare_fiber_coupling(field, gaussian; quadrature_weights=weights)
    injected = couple!(coupler)
    @test injected === fiber_output(coupler)
    @test wavelength(injected) == 700e-9
    tol = T === Float64 ? 3e-13 : 8e-6
    @test maximum(abs, vec(Array(modal_amplitudes(injected))) -
        complex.(fixture["gaussian_real"], fixture["gaussian_imag"])) <= tol

    modes = Array{ComplexF64}(undef, 6, 5, 2)
    for j in 1:5, i in 1:6
        x = origin[1] + (i - 1) * 0.17
        y = origin[2] + (j - 1) * 0.23
        modes[i, j, 1] = (x < 0) * cis(0.9y)
        modes[i, j, 2] = (x > 0) * cis(-1.1x)
    end
    sampled = SampledFiberModes(plane_metadata(source), modes)
    @test_throws InvalidConfiguration prepare_fiber_coupling(field, sampled)
    mixer = ComplexF64[1 im; im 1] / sqrt(2)
    lantern = PhotonicLantern(sampled, mixer)
    @test_throws InvalidConfiguration PhotonicLantern(sampled, 1.01mixer)
    prepared = prepare_fiber_coupling(field, sampled; quadrature_weights=weights)
    prepared_lantern = prepare_fiber_coupling(field, lantern; quadrature_weights=weights)
    direct = couple!(prepared)
    ports = couple!(prepared_lantern)
    for (amplitudes, key) in ((direct, "modal"), (ports, "lantern"))
        expected = complex.(fixture[key * "_real"], fixture[key * "_imag"])
        @test maximum(abs, vec(Array(modal_amplitudes(amplitudes))) - expected) <= tol
    end
    output = to_device(fill(T(NaN), 2))
    in_power = sum(Array(modal_power!(output, direct)))
    @test sum(Array(modal_power!(output, ports))) ≈ in_power
    @test in_power <= sum(abs2.(input) .* weights) * (abs2(state.x) + abs2(state.y))
    fill!(modal_amplitudes(ports), Complex{T}(NaN))
    @test couple!(prepared_lantern) === ports
    @test all(isfinite, Array(modal_amplitudes(ports)))
end
