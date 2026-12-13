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
