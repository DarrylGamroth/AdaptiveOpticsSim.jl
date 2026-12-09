function test_spectral_synthesis_range(storage)
    @testset "Spectral synthesis dynamic range ($T, $summation)" for
            T in (Float32, Float64), summation in (:coherent_modes, :path_pairs)
        wavelengths = T[600e-9, 800e-9]
        basis = T[1 0; 0 1]
        coefficients = ones(Complex{T}, 2, 1)
        visibility = [ones(Complex{T}, 1, 1) for _ in wavelengths]
        high = T(1.25) * sqrt(floatmax(T))
        m = nextfloat(zero(T))
        for (a, first_weight, response) in (
                (high, T(0.5), T(0)),                        # dark channel
                (high, T(0), T(1)),                          # zero photon fraction
                (high, T(0.5), T(0.5)),                      # attenuated power
                (high, T(0.5), T(1)),                        # uniform division
                (T(0.5) * floatmax(T), m, 2m),
                (floatmin(T), T(0.5), floatmax(T)),          # subnormal raw power
                (T(0.5) / floatmin(T), floatmin(T), floatmin(T))) # weight product rounds to zero
            channels = SpectralBundle(wavelengths, T[first_weight, 1-first_weight]; T)
            # The second live channel exposes a NaN contribution from a dark first one.
            other = iszero(response) || iszero(first_weight) ? one(T) : zero(T)
            inputs = [storage(fill(complex(v), 2, 1)) for v in (a, other)]
            owner = Optics.prepare_spectral_synthesis(inputs, basis, coefficients,
                visibility, channels; response=T[response, 1], summation)
            expected = T(BigFloat(a)^2 * channels[1].weight * response +
                BigFloat(other)^2 * channels[2].weight)
            values = Array(Optics.synthesize_spectrum!(owner))
            @test all(v -> isapprox(v, expected; rtol=16eps(T), atol=0), values)
        end

        # Each unweighted diagonal is finite, but the signed interference term
        # overflows. A quarter response leaves both interference outputs finite.
        a = sqrt(floatmax(T)) * T(0.75)
        inputs = [storage(fill(complex(a), 1, 2)),
            storage(reshape(Complex{T}[im*a, -im*a], 1, 2))]
        channels = SpectralBundle(T[700e-9], T[1]; T)
        coherence = [Complex{T}[1 im; -im 1]]
        owner = Optics.prepare_spectral_synthesis(inputs, ones(T, 1, 1),
            ones(Complex{T}, 1, 2), coherence, channels; response=T[0.25], summation)
        bright, dark = Array(Optics.synthesize_spectrum!(owner))
        @test bright ≈ T(BigFloat(a)^2) rtol=16eps(T)
        @test abs(dark) <= 16eps(T) * bright

        # Attenuation can also make a constructive mode representable when
        # the sum of its finite, unattenuated path amplitudes overflows.
        a = T(0.75) * floatmax(T)
        response = T(0.125) / floatmax(T)
        # Scale interpolation without losing a tiny envelope amplified by its path.
        for (envelope, basis_value, coefficient) in ((a, 2, 1), (a, 1, 2),
                (sqrt(floatmin(T)) * eps(T), 1, T(0.5) * floatmax(T)))
            owner = Optics.prepare_spectral_synthesis([storage(fill(complex(envelope), 1, 1))],
                fill(T(basis_value), 1, 1), fill(Complex{T}(coefficient), 1, 1),
                [ones(Complex{T}, 1, 1)], channels; response=T[response], summation)
            expected = T((BigFloat(envelope) * basis_value * coefficient)^2 * response)
            @test only(Array(Optics.synthesize_spectrum!(owner))) ≈ expected rtol=16eps(T)
        end
        # Even a normal throughput can rescue overflowing interpolation when
        # the path coefficient attenuates the field as well.
        for (response_value, coefficient) in ((floatmin(T), T(0.25)),
                (one(T), T(0.25) / sqrt(floatmax(T))), (one(T), zero(T)))
            owner = Optics.prepare_spectral_synthesis([storage(fill(complex(a), 1, 1))],
                fill(T(2), 1, 1), fill(complex(coefficient), 1, 1),
                [ones(Complex{T}, 1, 1)], channels; response=T[response_value], summation)
            expected = T((BigFloat(a) * 2 * coefficient)^2 * response_value)
            @test only(Array(Optics.synthesize_spectrum!(owner))) ≈ expected rtol=16eps(T)
        end
        inputs = [storage(fill(complex(a), 1, 1)) for _ in 1:2]
        owner = Optics.prepare_spectral_synthesis(inputs, ones(T, 1, 1),
            ones(Complex{T}, 1, 2), [ones(Complex{T}, 2, 2)], channels;
            response=T[response], summation)
        expected = T(4 * BigFloat(a)^2 * response)
        @test only(Array(Optics.synthesize_spectrum!(owner))) ≈ expected rtol=16eps(T)
    end
end
