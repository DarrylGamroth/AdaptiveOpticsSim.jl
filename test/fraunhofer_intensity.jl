# Evaluate the discrete Fourier sum using the physical coordinates of both planes.
function fraunhofer_coordinate_sum(values, input_metadata, output_metadata, λ)
    coordinates(plane, axis) = Float64(plane.origin[axis]) .+
        Float64(plane.sampling[axis]) .* (0:plane.dimensions[axis]-1)
    x, y = coordinates(input_metadata, 1), coordinates(input_metadata, 2)
    θx, θy = coordinates(output_metadata, 1), coordinates(output_metadata, 2)
    n = output_metadata.dimensions[1]  # Unitary normalization uses the FFT grid.
    return [sum(ComplexF64(values[i, j]) *
        cispi(-2 * (x[i] * u + y[j] * v) / Float64(λ))
        for i in eachindex(x), j in eachindex(y)) / n for u in θx, v in θy]
end

function test_padded_pupil_coordinates(selector)
    @testset "Padded pupil coordinates ($T, $n × $padding)" for
            T in (Float32, Float64), (n, padding) in ((7, 2), (5, 4), (7, 3), (6, 2))
        λ = T(800e-9)
        telescope = Telescope(resolution=n, diameter=T(3.1), T=T, backend=selector)
        pupil = PupilFunction(telescope; T, backend=selector)
        source = Source(band=:custom, wavelength=λ, photon_irradiance=T(2), T=T)
        field = ElectricField(pupil, source; zero_padding=padding)
        formation = prepare_pupil_field(pupil, source, field)
        model = FraunhoferPropagation(field)
        focal = propagation_output(field, model)
        m = n * padding
        offset = (m - n) ÷ 2
        @test field.metadata.centering == pupil.metadata.centering
        focal_centering = isodd(m) ? Optics.SampleCentered : Optics.InterSampleCentered
        @test focal.metadata.centering == (focal_centering, focal_centering)
        for axis in 1:2
            first_sample = field.metadata.origin[axis] + offset * field.metadata.sampling[axis]
            @test first_sample ≈ pupil.metadata.origin[axis] rtol=8eps(T)
            angular_pitch = λ / (m * pupil.metadata.sampling[axis])
            @test focal.metadata.origin[axis] ≈ -(m - 1) * angular_pitch / 2 rtol=8eps(T)
        end
        for pattern in (:point, :tilt)
            amplitude = [pattern === :point ? T(i == j == cld(n, 2)) :
                T(0.3 + (2i + j) / (3n)) for i in 1:n, j in 1:n]
            opd = [pattern === :point ? zero(T) :
                λ * T((0.37i - 0.21j) / n) for i in 1:n, j in 1:n]
            copyto!(pupil.amplitude, amplitude)
            copyto!(pupil.opd, opd)
            fill_electric_field!(field, pupil, formation)
            Optics.propagate!(focal, field, model)
            # Sum only original pupil samples at their original metric coordinates.
            scale = sqrt(Float64(photon_irradiance(source)) * prod(Float64.(pupil.metadata.sampling)))
            physical = scale .* amplitude .* cispi.(2 .* Float64.(opd) ./ Float64(λ))
            expected = fraunhofer_coordinate_sum(physical, pupil.metadata, focal.metadata, λ)
            actual = Array(focal.values)
            @test actual ≈ expected rtol=32eps(T)
            @test sum(abs2, actual) ≈ sum(abs2, physical) rtol=32eps(T)
            if pattern === :point && isodd(n)
                @test all(z -> isapprox(z, scale / m; rtol=8eps(T)), actual)
            elseif pattern === :tilt && isodd(n) && iseven(m)
                # A zero-distance drift is the identity, including its phase reference.
                drift = FresnelPropagation(field; distance_m=zero(T))
                intermediate = propagation_output(field, drift)
                Optics.propagate!(intermediate, field, drift)
                @test intermediate.metadata.origin == field.metadata.origin
                @test intermediate.metadata.centering == field.metadata.centering
                to_focus = FraunhoferPropagation(intermediate)
                Optics.propagate!(focal, intermediate, to_focus)
                @test Array(focal.values) ≈ expected rtol=32eps(T)
            end
        end
    end
end

# An extension model that crops the input field and changes its precision.
struct TestCropPlan{I,O} <: Optics.AbstractPropagationPlan
    input_metadata::I
    output_metadata::O
end
struct TestCropModel{P} <: Optics.AbstractPropagationModel
    plan::P
end
function Optics.propagate!(out::AbstractMatrix{ComplexF32}, field::ElectricField, ::TestCropModel)
    out .= view(field.values, axes(out)...)
    return out
end

function test_propagation_output_grid(backend)
    @testset "Model-declared field storage" begin
        telescope = Telescope(; resolution=8, diameter=2, backend)
        pupil = PupilFunction(telescope)
        src = Source(; band=:custom, wavelength=750e-9, photon_irradiance=1)
        field = ElectricField(pupil, src)
        samples = ComplexF64[complex(i/7, j/11) for i in 1:8, j in 1:8]
        copyto!(field.values, samples)
        grid = similar(field.values, ComplexF32, (3, 5))
        input = field.metadata
        declared = OpticalPlaneMetadata(input.kind, grid; input.coordinate_domain,
            input.sampling, input.origin, input.orientation, input.spectral,
            input.normalization, input.spatial_measure, input.coherence)
        model = TestCropModel(TestCropPlan(input, declared))
        out = propagation_output(field, model)
        @test out.metadata === declared
        @test size(out.values) == (3, 5)
        @test eltype(out.values) === ComplexF32
        @test compute_device(out.values) == compute_device(field.values)
        @test Optics.propagate!(out, field, model) === out
        @test Array(out.values) == ComplexF32.(samples[1:3, 1:5])
    end
end

function test_fraunhofer_normalization(selector)
    test_propagation_output_grid(selector)
    test_padded_pupil_coordinates(selector)
    @testset "Fraunhofer physical coordinates ($T, n=$n)" for T in (Float32, Float64), n in (7, 8)
        λ = T(800e-9)
        telescope = Telescope(resolution=n, diameter=T(6), T=T, backend=selector)
        pupil = PupilFunction(telescope; T, backend=selector)
        source = Source(band=:custom, wavelength=λ, photon_irradiance=T(2), T=T)
        field = ElectricField(pupil, source)
        model = FraunhoferPropagation(field)
        focal = propagation_output(field, model)
        image = IntensityMap(field, model)
        pupil_intensity = similar(image.values)
        tolerance = 128eps(T)
        for pattern in (:flat, :asymmetric_tilt)
            input = [pattern === :flat ? one(Complex{T}) :
                Complex{T}((T(0.4) + T(0.03) * i + T(0.02) * j) *
                    cis(T(2pi) * (T(0.37) * i - T(0.21) * j) / T(n)))
                for i in 1:n, j in 1:n]
            copyto!(field.values, input)
            expected = fraunhofer_coordinate_sum(input, field.metadata, focal.metadata, λ)
            @test Optics.propagate!(focal, field, model) === focal
            actual = Array(focal.values)
            @test actual ≈ expected rtol=tolerance atol=tolerance * n
            @test sum(abs2, actual) ≈ sum(abs2, input) rtol=tolerance
            @test Optics.intensity!(pupil_intensity, field) === pupil_intensity
            @test Array(pupil_intensity) ≈ abs2.(input) rtol=tolerance
            @test Optics.propagate!(image, field, model) === image
            @test Array(image.values) ≈ abs2.(expected) rtol=tolerance atol=tolerance * n^2
            @test sum(Array(image.values)) ≈ sum(abs2, input) rtol=tolerance

            # The preformed field must obey the same contract as propagation.
            prepared = prepare_direct_imaging(source, field, image)
            @test Array(form_direct_image!(prepared).values) ≈ abs2.(expected) rtol=tolerance atol=tolerance * n^2

            if pattern === :flat
                # A stop defined in angular coordinates covers one sample for an
                # odd grid and the four samples surrounding zero for an even grid.
                metadata = focal.metadata
                stop = [abs(metadata.origin[1] + (i - 1) * metadata.sampling[1]) <= T(0.51) * metadata.sampling[1] &&
                    abs(metadata.origin[2] + (j - 1) * metadata.sampling[2]) <= T(0.51) * metadata.sampling[2]
                    for i in 1:n, j in 1:n]
                @test count(stop) == (isodd(n) ? 1 : 4)
                transmission = similar(image.values)
                copyto!(transmission, T.(.!stop))
                Optics.apply_amplitude!(focal, transmission)
                masked = Array(focal.values)
                @test masked ≈ expected .* .!stop rtol=tolerance atol=tolerance * n
                @test all(iszero, masked[stop])
                if isodd(n)
                    @test sum(abs2, masked) <= tolerance^2 * sum(abs2, input)
                else
                    @test maximum(abs2, masked) < maximum(abs2, actual)
                    @test sum(abs2, masked) > T(0.01) * sum(abs2, input)
                end
            end
        end

        # Pupil-backed formation supplies physical amplitudes and OPD phases.
        fill!(pupil.amplitude, one(T))
        fill!(pupil.opd, T(λ / 7))
        prepared = prepare_direct_imaging(pupil, source; zero_padding=1)
        values = Array(form_direct_image!(prepared).values)
        expected = fraunhofer_coordinate_sum(Array(prepared.field.values),
            prepared.field.metadata, prepared.output.metadata, λ)
        @test values ≈ abs2.(expected) rtol=tolerance atol=tolerance * maximum(abs2, expected)
    end
    @testset "Fraunhofer intensity normalization ($T)" for T in (Float32, Float64)
        n = 15
        telescope = Telescope(resolution=n, diameter=T(6), T=T, backend=selector)
        pupil = PupilFunction(telescope; T, backend=selector)
        source = Source(band=:custom, wavelength=T(800e-9), photon_irradiance=T(2), T=T)
        field = ElectricField(pupil, source)
        model = FraunhoferPropagation(field)
        focal = propagation_output(field, model)
        image = IntensityMap(field, model)
        expected = similar(image.values)

        # Squaring the unnormalized DC amplitude would overflow at the larger input.
        for amplitude in (one(T), sqrt(floatmax(T)) / (4n))
            fill!(field.values, complex(amplitude, -amplitude))
            Optics.propagate!(focal, field, model)
            Optics.intensity!(expected, focal)
            @test Optics.propagate!(image, field, model) === image
            values = Array(image.values)
            @test all(isfinite, values)
            @test values ≈ Array(expected) rtol=32eps(T)
            @test values[(n + 1) ÷ 2, (n + 1) ÷ 2] ≈ abs2(complex(amplitude, -amplitude) * n) rtol=32eps(T)
        end
    end

    @testset "Batched and curvature Fraunhofer peaks and flux ($T)" for T in (Float32, Float64)
        n = 15
        width = 10
        λ = T(800e-9)
        telescope = Telescope(resolution=n, diameter=T(n), T=T, backend=selector)
        mask = similar(pupil_mask(telescope))
        copyto!(mask, [i <= width for i in 1:n, j in 1:n])
        set_pupil!(telescope, mask)
        pupil = PupilFunction(telescope; T, backend=selector)
        sensor = CurvatureWFS(telescope; pupil_samples=n, diffraction_padding=1,
            defocus_rms_nm=0, T, backend=selector)

        pixel_arcsec = T(180 * 3600 / pi) * λ / n
        for irradiance in (T(2), abs2(sqrt(floatmax(T)) / (4n)))
            source = Source(band=:custom, wavelength=λ, photon_irradiance=irradiance, T=T)
            shifted = Source(band=:custom, wavelength=λ, photon_irradiance=irradiance,
                separation_arcsec=sqrt(T(8)) * pixel_arcsec, position_angle_deg=T(135), T=T)
            single = prepare_direct_imaging(pupil, source; zero_padding=1)
            reference = Array(form_direct_image!(single).values)
            batch = Optics.prepare_direct_imaging_batch([pupil, pupil], [source, shifted];
                zero_padding=1)
            images = form_direct_image!(batch)

            # Each transmitting cell has unit area. The coherent sum from n × width
            # cells is divided by n before squaring; Parseval gives the total flux.
            peak = irradiance * width^2
            flux = irradiance * (n * width)
            @test maximum(reference) ≈ peak rtol=32eps(T)
            @test diffraction_limited_peak(single) ≈ peak rtol=32eps(T)
            for (image, shift) in zip(images, ((0, 0), (-2, 2)))
                values = Array(image.values)
                @test maximum(values) ≈ peak rtol=32eps(T)
                @test sum(values) ≈ flux rtol=32eps(T)
                @test values ./ peak ≈ circshift(reference ./ peak, shift) rtol=32eps(T)
            end

            front_end = CurvatureOpticalFrontEnd(sensor, source)
            branches = curvature_rate_maps(front_end, pupil)
            plan = prepare_wfs_optics(front_end, pupil, branches)
            form_wfs_optical_products!(branches, pupil, plan)
            for branch in branches
                values = Array(branch.values)
                @test maximum(values) ≈ peak rtol=32eps(T)
                @test sum(values) ≈ flux rtol=32eps(T)
            end
        end

        # A rectangular FFT normalizes by the two spatial axes only.
        stack = similar(pupil.amplitude, Complex{T}, width, n, 2)
        intensities = similar(stack, T)
        fft_plan = Backends.plan_fft_backend!(stack, (1, 2))
        fill!(stack, complex(one(T), -one(T)))
        Optics.fraunhofer_intensity_stack!(intensities, stack, fft_plan)
        for plane in eachslice(Array(intensities); dims=3)
            @test plane[1, 1] ≈ T(2width * n) rtol=32eps(T)
            @test sum(plane) ≈ T(2width * n) rtol=32eps(T)
        end
    end
end
