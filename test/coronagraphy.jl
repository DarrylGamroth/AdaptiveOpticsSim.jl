function coronagraph_test_field(device, values;
    sampling=(0.02, 0.02), wavelength_m=700e-9, kind=PupilPlane(),
    coordinate_domain=MetricCoordinates(), kwargs...)
    storage = Backends.allocate_device_array(device, eltype(values), size(values)...)
    copyto!(storage, values)
    metadata = OpticalPlaneMetadata(kind, storage; coordinate_domain, sampling,
        spectral=MonochromaticChannel(wavelength_m),
        normalization=DimensionlessNormalization(), spatial_measure=CellIntegratedMeasure(),
        coherence=CoherentFieldCombination(), kwargs...)
    return ElectricField(metadata, storage)
end

function test_coronagraphy_core(device)
    @testset "Local coronagraph propagation ($T)" for T in (Float32, Float64)
        λ = 700e-9
        input = Complex{T}[1+i/8+im*j/4 for i in 1:3, j in 1:4]
        field = coronagraph_test_field(device, input; wavelength_m=λ)
        transmission = Complex{T}[cispi((i-j)/4) * (i+j)/8 for i in 1:3, j in 1:4]
        expected = transmission .* input
        plan = Optics.SampledTransmissionPlan(field, transmission)
        train = prepare_optical_train(field, plan)
        output = ElectricField(field, train)
        @test plane_metadata(output) == plane_metadata(field)
        field_values(output) .= T(NaN)
        fill!(transmission, 0)
        @test propagate!(output, field, train) === output
        @test Array(field_values(output)) ≈ expected rtol=8eps(T)
        @test propagate!(field, field, train) === field
        @test Array(field_values(field)) ≈ expected rtol=8eps(T)

        amplitudes = ones(T, 3, 4)
        opd = [λ * (i-j)/8 for i in 1:3, j in 1:4]
        for wavelength in (λ, 2λ)
            field = coronagraph_test_field(device, input; wavelength_m=wavelength)
            plan = Optics.SampledTransmissionPlan(field, amplitudes; opd_m=opd)
            train = prepare_optical_train(field, plan)
            output = ElectricField(field, train)
            propagate!(output, field, train)
            expected = input .* exp.(2π * im .* opd ./ wavelength)
            @test Array(field_values(output)) ≈ expected rtol=8eps(T)
        end

        # The second field has a known non-rejected component orthogonal to b.
        b = zeros(Complex{T}, 3, 4)
        b[1, 1] = 1
        b[3, 2] = im
        orthogonal = copy(b)
        orthogonal[3, 2] = -im
        input = (2 - im) .* b .+ (1 + im) .* orthogonal
        field = coronagraph_test_field(device, input)
        plan = Optics.PerfectCoronagraphPlan(field, b)
        train = prepare_optical_train(field, plan)
        output = ElectricField(field, train)
        propagate!(output, field, train)
        expected = (1 + im) .* orthogonal
        @test Array(field_values(output)) ≈ expected rtol=16eps(T)
        @test abs(dot(b, Array(field_values(output)))) <= 16eps(T)
        copyto!(field_values(field), (im - 1) .* b)
        propagate!(output, field, train)
        @test maximum(abs, Array(field_values(output))) <= 16eps(T)
        copyto!(field_values(field), expected)
        propagate!(field, field, train)
        @test Array(field_values(field)) ≈ expected rtol=16eps(T)

        @test_throws DimensionMismatchError Optics.SampledTransmissionPlan(field, ones(4, 3))
        @test_throws InvalidConfiguration Optics.SampledTransmissionPlan(field, fill(1.1, 3, 4))
        @test_throws InvalidConfiguration Optics.SampledTransmissionPlan(field, fill(1+im, 3, 4))
        @test_throws InvalidConfiguration Optics.SampledTransmissionPlan(field, amplitudes; opd_m=fill(Inf, 3, 4))
        @test_throws InvalidConfiguration Optics.PerfectCoronagraphPlan(field, zeros(3, 4))
    end
    @testset "Analytical focal mask boundaries" begin
        pitch = 3.8e-7
        field = coronagraph_test_field(device, ComplexF64[1 + i/8 + im*j/4
            for i in 1:5, j in 1:5])
        relay(center=(0, 0)) = Optics.MatrixFourierPlan(field; dimensions=(5, 5),
            sampling=(pitch, pitch), center)
        centered = relay()
        @test Optics.LyotCoronagraphPlan(centered, CircularOcculter(2.5pitch)) isa
            Optics.LyotCoronagraphPlan
        @test_throws InvalidConfiguration Optics.LyotCoronagraphPlan(
            centered, CircularOcculter(2.51pitch))
        truncated = CircularOcculter(2pitch; center_xy_rad=(0.75pitch, 0))
        @test_throws InvalidConfiguration Optics.LyotCoronagraphPlan(centered, truncated)
        @test Optics.LyotCoronagraphPlan(centered, truncated; exterior=0) isa
            Optics.LyotCoronagraphPlan

        function result(propagation, mask)
            plan = Optics.LyotCoronagraphPlan(propagation, mask; exterior=0)
            train = prepare_optical_train(field, plan)
            output = ElectricField(field, train)
            propagate!(output, field, train)
            return Array(field_values(output))
        end

        # This on-sample displacement winds up nonzero if one first builds the
        # absolute origin and then subtracts the mask center in floating point.
        center = (-2.89pitch, 0.0)
        displaced = relay(center)
        offsets = (-2:2) .* pitch
        for shift in (0.0, 1e-9pitch)
            expected = [x == shift && iszero(y) ? 0im : cis(2atan(y, x - shift))
                        for x in offsets, y in offsets]
            positioned = ScalarVortexMask(2; center_xy_rad=(center[1] + shift, 0.0))
            @test result(displaced, positioned) ≈ result(displaced, expected) rtol=2e-12
        end

        rotated = FourQuadrantPhaseMask(; rotation_rad=π/2)
        quadrant = ComplexF64[-sign(y) * sign(x) for x in offsets, y in offsets]
        @test result(centered, rotated) ≈ result(centered, quadrant) rtol=2e-12
        # A true rotation off the axes moves the noncentral axis samples into
        # a quadrant. Only the center still averages the two transmissions.
        near_rotation = π/2 - 1e-9
        c, s = cos(near_rotation), sin(near_rotation)
        near_quadrant = ComplexF64[sign(c*x + s*y) * sign(-s*x + c*y)
                         for x in offsets, y in offsets]
        @test result(centered, FourQuadrantPhaseMask(; rotation_rad=near_rotation)) ≈
            result(centered, near_quadrant) rtol=2e-12
    end
    return nothing
end

function test_coronagraph_hcipy(device)
    fixture = TOML.parsefile(joinpath(@__DIR__, "reference_propagation", "coronagraphy.toml"))
    λ = fixture["wavelength_m"]
    diameter = fixture["diameter_m"]
    unit_angle = λ / diameter
    pdims = Tuple(fixture["pupil_dimensions"])
    fdims = Tuple(fixture["focal_dimensions"])
    complex_values(name, dims) = reshape(complex.(fixture[name * "_real"],
        fixture[name * "_imag"]), dims)
    pupil_values(name) = reshape(fixture[name], pdims)
    focal_pitch = Tuple(fixture["focal_sampling_lambda_d"]) .* unit_angle
    focal_center = Tuple(fixture["focal_center_lambda_d"]) .* unit_angle
    mask_center = Tuple(fixture["mask_center_lambda_d"]) .* unit_angle
    rotation = fixture["rotation_rad"]

    @testset "HCIPy coronagraph references ($T)" for T in (Float32, Float64)
        rtol = T === Float32 ? 2e-5 : 2e-12
        input = Complex{T}.(complex_values("incident", pdims))
        dx = Tuple(fixture["pupil_sampling"])
        field = coronagraph_test_field(device, input; sampling=dx, wavelength_m=λ)
        relay = Optics.MatrixFourierPlan(field; dimensions=fdims,
            sampling=focal_pitch, center=focal_center)
        stop = T.(pupil_values("stop"))
        apo = T.(pupil_values("apodizer"))
        occulter = CircularOcculter(1.10unit_angle; center_xy_rad=mask_center)
        fqpm = FourQuadrantPhaseMask(; center_xy_rad=mask_center, rotation_rad=rotation,
            step_opd_m=0.81λ/2)
        vortex = ScalarVortexMask(-4; center_xy_rad=mask_center, rotation_rad=rotation)
        relief_vortex = ScalarVortexMask(-4; center_xy_rad=mask_center, rotation_rad=rotation,
            design_wavelength_m=0.87λ)
        sampled = complex_values("sampled_mask", fdims)
        function check_plan(plan, expected)
            train = prepare_optical_train(field, plan)
            output = ElectricField(field, train)
            field_values(output) .= T(NaN)
            @test propagate!(output, field, train) === output
            @test all(isfinite, Array(field_values(output)))
            @test Array(field_values(output)) ≈ expected rtol=rtol
            return nothing
        end

        for (mask, name, exterior) in
            ((occulter, "lyot", 1), (fqpm, "fqpm", 0), (vortex, "vortex", 0),
             (relief_vortex, "relief_vortex", 0), (sampled, "sampled", 0))
            plan = Optics.LyotCoronagraphPlan(relay, mask; exterior, apodizer=apo,
                lyot_stop=stop)
            check_plan(plan, complex_values(name, pdims))
        end
        # Unity outside a cropped relay must bypass the crop's non-identity adjoint product.
        check_plan(Optics.LyotCoronagraphPlan(relay, ones(fdims);
            apodizer=apo, lyot_stop=stop), apo .* stop .* input)
        check_plan(Optics.LyotCoronagraphPlan(relay, zeros(fdims); exterior=0), zero(input))
        check_plan(Optics.LyotCoronagraphPlan(relay,
            FourQuadrantPhaseMask(; step_opd_m=0); exterior=1), input)
        # Same physical grids after exchanging axes and reversing the x axis.
        orient(values) = reverse(permutedims(values); dims=2)
        oriented = coronagraph_test_field(device, orient(input); sampling=reverse(dx),
            wavelength_m=λ, orientation=PlaneAxisOrientation((:y, :x), (1, -1)))
        oriented_relay = Optics.MatrixFourierPlan(oriented; dimensions=reverse(fdims),
            sampling=reverse(focal_pitch), center=(focal_center[2], -focal_center[1]))
        oriented_plan = Optics.LyotCoronagraphPlan(oriented_relay, fqpm;
            apodizer=orient(apo), lyot_stop=orient(stop))
        oriented_train = prepare_optical_train(oriented, oriented_plan)
        oriented_output = ElectricField(oriented, oriented_train)
        propagate!(oriented_output, oriented, oriented_train)
        @test Array(field_values(oriented_output)) ≈ orient(complex_values("fqpm", pdims)) rtol=rtol

        prime = Optics.SampledTransmissionPlan(field, apo)
        perfect = Optics.PerfectCoronagraphPlan(field, T.(pupil_values("aperture")))
        check_plan(Optics.OpticalTrainPlan(field, prime, perfect),
            complex_values("perfect", pdims))
        check_plan(Optics.SampledTransmissionPlan(field, T.(pupil_values("shaped_pupil"))),
            input .* T.(pupil_values("shaped_pupil")))

        plan = Optics.LyotCoronagraphPlan(relay, occulter; apodizer=apo, lyot_stop=stop)
        train = prepare_optical_train(field, plan)
        @test_throws InvalidConfiguration propagate!(field, field, train)
        science = Optics.MatrixFourierPlan(field; dimensions=Tuple(fixture["science_dimensions"]),
            sampling=Tuple(fixture["science_sampling_lambda_d"]) .* unit_angle)
        camera = prepare_optical_train(field, plan, science)
        focal = ElectricField(field, camera)
        reference = prepare_optical_train(field,
            Optics.SampledTransmissionPlan(field, apo .* stop), science)
        clear_focal = ElectricField(field, reference)
        image = similar(Array(field_values(focal)), T)
        clear_image = similar(image)
        aperture = T(sqrt(prod(dx))) .* T.(pupil_values("aperture"))
        pupil_x = dx[1] .* ((1:pdims[1]) .- (pdims[1] + 1) / 2)
        axis(meta, dimension) = meta.origin[dimension] .+
            ((0:meta.dimensions[dimension]-1) .* meta.sampling[dimension])
        metadata = plane_metadata(focal)
        radius = hypot.(axis(metadata, 1), transpose(axis(metadata, 2))) ./ unit_angle
        for (k, offset) in enumerate(fixture["separations"])
            tilt = Complex{T}.(cispi.(2offset .* pupil_x ./ diameter))
            copyto!(field_values(field), aperture .* tilt)
            propagate!(focal, field, camera)
            propagate!(clear_focal, field, reference)
            image .= abs2.(Array(field_values(focal)))
            clear_image .= abs2.(Array(field_values(clear_focal)))
            @test sum(image) / sum(clear_image) ≈ fixture["throughput"][k] rtol=rtol
            if iszero(offset)
                ids = Int.(fixture["science_field_indices"])
                @test vec(Array(field_values(focal)))[ids] ≈
                    complex_values("science", (length(ids),)) rtol=rtol
                peak = maximum(clear_image)
                @test peak ≈ fixture["clear_peak"] rtol=rtol
                for (r, expected) in zip(fixture["annuli"], fixture["radial_contrast"])
                    selection = (r - 0.5 .<= radius) .& (radius .< r + 0.5)
                    @test mean(image[selection]) / peak ≈ expected rtol=rtol
                end
            end
        end
    end
    return nothing
end

function test_multiscale_coronagraphy(device)
    @testset "Multiscale vortex quadrature" begin
        λ, dx, n = 700e-9, 0.15, 24
        axis = dx .* ((1:n) .- (n + 1) / 2)
        input = ComplexF64[exp(-(x^2 + y^2) / (2 * 0.35^2)) for x in axis, y in axis]
        field = coronagraph_test_field(device, input; sampling=(dx, dx), wavelength_m=λ)
        relay(m, pitch) = Optics.MatrixFourierPlan(field; dimensions=(m, m),
            sampling=(λ * pitch, λ * pitch))
        mask = ScalarVortexMask(8)
        function result(plan)
            train = prepare_optical_train(field, plan)
            output = ElectricField(field, train)
            propagate!(output, field, train)
            return Array(field_values(output))
        end
        reference = result(Optics.LyotCoronagraphPlan(relay(700, 0.01), mask))
        coarse = relay(14, 0.5)
        base = result(Optics.LyotCoronagraphPlan(coarse, mask))
        normalized_error(values) = norm(values - reference) / norm(reference)
        errors = map((24, 48, 96)) do m
            plan = Optics.LyotCoronagraphPlan((coarse, relay(m, 5/m)), mask;
                transitions_rad=((0.8λ, 2.4λ),))
            return normalized_error(result(plan))
        end
        @test normalized_error(base) > 1
        @test errors[1] < normalized_error(base)
        @test errors[2] < errors[1] / 2
        @test errors[3] < errors[2] / 2
        @test errors[3] < 0.05
        @test_throws InvalidConfiguration Optics.LyotCoronagraphPlan(
            (coarse, relay(12, 0.25)), mask; transitions_rad=((0.8λ, 2.4λ),))
    end

    @testset "Vortex leakage of a central obscuration" begin
        λ = 700e-9
        function leakage(n)
            pitch = 4/n
            axis = pitch .* ((1:n) .- (n + 1)/2)
            radius = hypot.(axis, transpose(axis))
            offsets = pitch .* ((1:8) .- 4.5) ./ 8
            function disk(a)
                return [sum(hypot(x + u, y + v) <= a for u in offsets, v in offsets) / 64
                        for x in axis, y in axis]
            end
            clear = disk(0.5)
            inner_radius = 0.15
            obscured = clear - disk(inner_radius)
            field = coronagraph_test_field(device, ComplexF64.(clear); sampling=(pitch, pitch),
                wavelength_m=λ)
            stop = (0.21 .< radius) .& (radius .< 0.42)
            relay(m, step) = Optics.MatrixFourierPlan(field; dimensions=(m, m),
                sampling=(step, step))
            plan = Optics.LyotCoronagraphPlan((relay(n, λ/4), relay(96, λ/20)),
                ScalarVortexMask(2); transitions_rad=((0.75λ, 2.25λ),), lyot_stop=stop)
            train = prepare_optical_train(field, plan)
            output = ElectricField(field, train)
            propagate!(output, field, train)
            null_floor = sqrt(mean(abs2, Array(field_values(output))[stop]))
            copyto!(field_values(field), ComplexF64.(obscured))
            propagate!(output, field, train)
            values = Array(field_values(output))
            @test all(iszero, values[.!stop])
            # For charge 2, an ideal uniform disk of radius a has exterior
            # amplitude magnitude (a/r)^2. Subtracting the inner disk from the
            # clear aperture leaves this physical term inside the outer pupil.
            theory = (inner_radius ./ radius[stop]).^2
            error = sqrt(mean(abs2, abs.(values[stop]) - theory))
            return (; null_floor, error, amplitude=sqrt(mean(abs2, values[stop])))
        end
        coarse, fine = leakage(48), leakage(96)
        @test fine.null_floor < coarse.null_floor / 2
        @test fine.null_floor < 0.025
        @test fine.error < coarse.error / 2
        @test fine.error < 0.024
        @test fine.amplitude > 10fine.null_floor
    end
    return nothing
end

function test_extended_coronagraph_source(device)
    @testset "Incoherent finite stellar disk" begin
        λ, dx = 700e-9, 0.1
        aperture = zeros(ComplexF64, 3, 3)
        aperture[1, 2] = aperture[3, 2] = 1
        field = coronagraph_test_field(device, aperture; sampling=(dx, dx), wavelength_m=λ)
        plan = Optics.PerfectCoronagraphPlan(field, aperture)
        train = prepare_optical_train(field, plan)
        remaining = ElectricField(field, train)
        intensity = zeros(Float64, size(aperture))
        mean_field = zero(aperture)
        # Equal-area samples of a uniform disk. The null leakage on either
        # transmitted sample is sin²(k dx θx), with disk mean θx² = R²/4.
        marginal_phase = 0.01
        R = marginal_phase * λ / (2π * dx)
        stellar_disk = [(R * sqrt((ring - 0.5) / 4) * cospi(spoke / 4))
                        for ring in 1:4, spoke in 0:7]
        for offset in stellar_disk
            tilt = cis(2π * dx * offset / λ)
            pupil = copy(aperture)
            pupil[1, 2] *= conj(tilt)
            pupil[3, 2] *= tilt
            copyto!(field_values(field), pupil)
            propagate!(remaining, field, train)
            values = Array(field_values(remaining))
            intensity .+= abs2.(values) ./ length(stellar_disk)
            mean_field .+= values ./ length(stellar_disk)
        end
        expected = marginal_phase^2 / 4
        @test intensity[1, 2] ≈ expected rtol=4e-5
        @test intensity[3, 2] ≈ expected rtol=4e-5
        @test sum(intensity) ≈ 2expected rtol=4e-5
        @test maximum(abs, mean_field) < 16eps()
    end
    return nothing
end
