function test_fraunhofer_normalization(selector)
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
            propagate_field!(focal, field, model)
            Optics.intensity!(expected, focal)
            @test fraunhofer_intensity_from_field!(image, field, model) === image
            values = Array(image.values)
            @test all(isfinite, values)
            @test values == Array(expected)
            @test values[1, 1] ≈ abs2(complex(amplitude, -amplitude) * n) rtol=8eps(T)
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
