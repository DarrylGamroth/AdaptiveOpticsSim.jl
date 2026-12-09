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
end
