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

@testset "Weighted fiber overlaps and passive ports" begin
    for T in (Float32, Float64)
        check_fiber_reference(T)
        n, pitch = 96, 0.125
        x = ((1:n) .- (n + 1) / 2) .* pitch
        w, beam, dx, dy = 0.8, 1.15, 0.52, -0.29
        qx, qy, phase = 0.34, -0.29, 0.81
        samples = Complex{T}[sqrt(2 / pi) / beam *
            exp(-((a - dx)^2 + (b - dy)^2) / beam^2) *
            cis(qx * a + qy * b + phase) for a in x, b in x]
        field = fiber_test_field(samples, (pitch, pitch))
        model = GaussianFiberMode(w)
        amplitude = only(modal_amplitudes(couple!(prepare_fiber_coupling(field, model))))
        s = w^2 + beam^2
        expected = 2w * beam / s * exp(-(dx^2 + dy^2) / s - w^2 * beam^2 *
            (qx^2 + qy^2) / (4s)) * cis(phase + (qx * dx + qy * dy) * w^2 / s)
        @test amplitude ≈ expected rtol=(T === Float64 ? 1e-8 : 2e-5)

        cells = fiber_test_field(samples .* T(pitch), (pitch, pitch);
            spatial_measure=CellIntegratedMeasure())
        from_cells = only(modal_amplitudes(couple!(prepare_fiber_coupling(cells, model))))
        @test from_cells ≈ amplitude

        angular = fiber_test_field(samples .* T(pitch), (pitch / 2, pitch / 2);
            spatial_measure=CellIntegratedMeasure(), coordinate_domain=AngularCoordinates())
        @test_throws InvalidConfiguration prepare_fiber_coupling(angular, model)
        focused = only(modal_amplitudes(couple!(prepare_fiber_coupling(angular, model; focal_length_m=2))))
        @test focused ≈ amplitude

        array = FiberArray((model, model))
        # Both faces see the same incident field independently.
        duplicates = modal_amplitudes(couple!(prepare_fiber_coupling(field, array)))
        @test vec(duplicates) ≈ [amplitude, amplitude]
        rank_deficient = SampledFiberModes(plane_metadata(field), cat(samples, samples; dims=3))
        @test_throws InvalidConfiguration prepare_fiber_coupling(field, rank_deficient)

        ensemble = polarize!(JonesEnsemble(field), field, StokesVector(T(1), T(0), T(0), T(0)))
        results = couple!(prepare_fiber_coupling(ensemble, model))
        @test length(results) == 2
        @test vec(modal_amplitudes(results[1])) ≈ [amplitude / sqrt(T(2)), zero(amplitude)]
        @test vec(modal_amplitudes(results[2])) ≈ [zero(amplitude), amplitude / sqrt(T(2))]
        @test only(modal_power!(zeros(T, 1), results)) ≈ abs2(amplitude)
    end
end

@testset "Weak-guidance step-index eigenmodes" begin
    λ, a, nclad = 1.55e-6, 12e-6, 1.45
    k = 2pi / λ
    n = 192
    x = ((1:n) .- (n + 1) / 2) .* 8 ./ n
    samples = ComplexF64[exp(-0.4 * ((ξ - 0.4)^2 + (η + 0.7)^2)) *
        cis(0.32ξ + 0.17η) for ξ in x, η in x]
    pitch = a * 8 / n
    field = fiber_test_field(samples, (pitch, pitch); λ)
    @test_throws InvalidConfiguration StepIndexFiber(a, nclad, nclad)
    for (v, ref) in ((1.5, "lp_15"), (2.6, "lp_26"), (4.3, "lp_43"), (6.0, "lp_60"))
        fiber = StepIndexFiber(a, hypot(nclad, v / (k * a)), nclad)
        modes = Optics.lp_modes(fiber, λ)
        expected = VECTOR_FIBER_REFERENCE[ref]
        ws = sort([mode.w for mode in modes for _ in 1:(mode.azimuthal_order == 0 ? 1 : 2)])
        @test ws ≈ sort(expected["w"]) rtol=2e-9
        for mode in modes
            l, u, w = mode.azimuthal_order, mode.u, mode.w
            @test hypot(u, w) ≈ v rtol=2e-13
            # Match the logarithmic radial derivatives directly at the core boundary.
            core = u * (besselj(l - 1, u) - besselj(l + 1, u)) / (2besselj(l, u))
            cladding = -w * (besselk(l - 1, w) + besselk(l + 1, w)) / (2besselk(l, w))
            @test core ≈ cladding rtol=2e-13
            @test k * nclad < mode.beta_per_m < k * fiber.core_index
        end
        amplitudes = couple!(prepare_fiber_coupling(field, fiber))
        throughput = sum(modal_power!(zeros(length(ws)), amplitudes)) / (sum(abs2, samples) * pitch^2)
        @test 0 < throughput < 1
        @test throughput ≈ expected["relative_power"] rtol=3e-9
    end
end
