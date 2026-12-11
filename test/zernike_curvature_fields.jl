function zernike_field_checks(backend)
    @testset "Zernike field and detector rate ($n samples, $P pupil, $T FFT)" for
            n in (7, 8), (P, T) in ((Float32, Float32), (Float64, Float64),
                (Float64, Float32), (Float32, Float64))
        λ = T(2.0^-20)
        tel = Telescope(; resolution=n, diameter=P(n / 4), T=P, backend)
        pupil = PupilFunction(tel; T=P)
        src = Source(; band=:custom, wavelength=λ, photon_irradiance=T(7), T)
        binning = iseven(n) ? 2 : 1
        sensor = ZernikeWFS(tel; pupil_samples=n, diffraction_padding=2, binning, T)
        front_end = ZernikeOpticalFrontEnd(sensor, src)
        rate = zernike_rate_map(front_end, pupil)
        prepared = prepare_wfs_optics(front_end, pupil, rate)
        work = sensor.front_end.propagation.workspace
        transmission = Array(pupil.amplitude)
        m = 2n
        active = (m - n) ÷ 2 .+ (1:n)
        # Use a dense DFT and the sensor's own spot and phasor to isolate field
        # formation, cropping and binning from FFT implementation differences.
        dft = [cispi(-2i*j/m) for i in 0:m-1, j in 0:m-1]
        phasor, spot = Array(work.phasor), Array(work.phase_mask)
        tol = T === Float32 ? 3e-6 : 1e-13
        for sign in (1, -1)
            opd = P[sign * λ * (2i - 3j) / 17 for i in 1:n, j in 1:n]
            amplitude = transmission .* P[0.5 + sign*(i - j)/(4n) for i in 1:n, j in 1:n]
            copyto!(pupil.amplitude, amplitude)
            copyto!(pupil.opd, opd)
            fill!(work.field, Complex{T}(NaN, NaN))
            form_wfs_optical_products!(rate, pupil, prepared)
            field = zeros(ComplexF64, m, m)
            field[active, active] .= sqrt(7 / 16) .* amplitude .* cispi.(2 .* Float64.(opd) ./ λ)
            @test Array(work.field) ≈ field rtol=tol
            focal = dft * (phasor .* field) * transpose(dft)
            relayed = adjoint(dft) * (spot .* focal) * conj(dft) / m^2
            cropped = abs2.(relayed[active, active])
            pixels = axes(rate.values, 1)
            block(i) = (i-1)*binning+1:i*binning
            expected = [sum(@view cropped[block(i), block(j)]) for i in pixels, j in pixels]
            frame = Array(rate.values)
            @test frame ≈ expected rtol=tol
            @test sum(frame) ≈ sum(cropped) rtol=tol
        end
    end
end

function curvature_analytic_phase_checks(backend)
    @testset "Analytic Curvature phase and photon rates ($T, $defocus_nm nm)" for
            T in (Float32, Float64), defocus_nm in (0, 130)
        n, padding, samples = 8, 2, 4
        m = n * padding
        active = (m - n) ÷ 2 .+ (1:n)
        tel = Telescope(; resolution=n, diameter=T(2), T, backend)
        pupil = PupilFunction(tel; T)
        amplitude = Array(pupil.amplitude) .*
            T[0.6 + (2i + j) / (8n) for i in 1:n, j in 1:n]
        opd = T[1e-8 * (2i - 3j + i*j/4) for i in 1:n, j in 1:n]
        copyto!(pupil.amplitude, amplitude)
        copyto!(pupil.opd, opd)
        sensor = CurvatureWFS(tel; pupil_samples=samples,
            diffraction_padding=padding, defocus_rms_nm=defocus_nm, T)
        workspace = sensor.front_end.propagation.workspace

        # A dense Fourier sum of the analytic phase predicts both branch images.
        dft = [cispi(-2.0 * i * j / m) for i in 0:m-1, j in 0:m-1]
        centering = [cispi(-(m + 1) * (i + j - 2) / m)
            for i in 1:m, j in 1:m]
        z4 = [begin
            r2 = ((i - (m + 1)/2) / (n/2))^2 +
                ((j - (m + 1)/2) / (n/2))^2
            r2 <= 1 ? sqrt(3.0) * (2r2 - 1) : 0.0
        end for i in 1:m, j in 1:m]
        tol = T === Float32 ? 1e-5 : 3e-13
        sources = map((500e-9, 900e-9)) do wavelength_m
            Source(; band=:custom, wavelength=wavelength_m,
                photon_irradiance=7.0, T=Float64)
        end

        @testset "$input_kind input" for input_kind in (:pupil, :field)
            channels = map(sources) do source
                wavelength_m = wavelength(source)
                reference_input = zeros(ComplexF64, m, m)
                reference_input[active, active] .= sqrt(7 * (2/n)^2) .*
                    Float64.(amplitude) .* cispi.(2 .* Float64.(opd) ./ wavelength_m)
                input, front_end, mask_wavelength = if input_kind === :pupil
                    pupil, CurvatureOpticalFrontEnd(sensor, source), wavelength_m
                else
                    field = ElectricField(pupil, source; zero_padding=padding, T)
                    # Illuminate two points outside the unit disk as well, where
                    # the analytic Z4 extension has zero OPD and unit phasor.
                    reference_input[2, 3] = 0.07 + 0.04im
                    reference_input[m-1, m] = -0.03 + 0.08im
                    copyto!(field.values, Complex{T}.(reference_input))
                    field, CurvatureOpticalFrontEnd(sensor), field.metadata.spectral.wavelength_m
                end
                rates = curvature_rate_maps(front_end, input)
                prepared = prepare_wfs_optics(front_end, input, rates)
                (; source, input, rates, prepared, reference_input, mask_wavelength)
            end

            # Both channels are prepared before execution and share one sensor.
            # Revisiting the first detects wavelength state left by the second.
            for index in (1, 2, 1)
                channel = channels[index]
                form_wfs_optical_products!(channel.rates, channel.input,
                    channel.prepared)
                transformed = Array(workspace.field_stack)
                intensities = Array(workspace.intensity_stack)
                incident_rate = sum(abs2, channel.reference_input)
                for (branch, sign) in enumerate((1, -1))
                    branch_phase = cispi.(sign * 2 * defocus_nm * 1e-9 .*
                        z4 ./ channel.mask_wavelength)
                    reference_branch = channel.reference_input .* branch_phase .* centering
                    # Recover the executed complex branch from its unnormalized
                    # forward FFT, checking the phase as well as the intensity.
                    recovered = adjoint(dft) * transformed[:, :, branch] * conj(dft) / m^2
                    @test recovered ≈ reference_branch rtol=tol atol=tol*maximum(abs, reference_branch)
                    propagated = dft * reference_branch * transpose(dft)
                    reference_intensity = abs2.(propagated) ./ m^2
                    @test intensities[:, :, branch] ≈ reference_intensity rtol=tol atol=tol*maximum(reference_intensity)
                    @test sum(intensities[:, :, branch]) ≈ incident_rate rtol=tol
                    cropped = reference_intensity[active, active]
                    factor = n ÷ samples
                    block(i) = (i-1)*factor+1:i*factor
                    expected = [sum(@view cropped[block(i), block(j)])
                        for i in 1:samples, j in 1:samples]
                    image = Array(channel.rates[branch].values)
                    @test image ≈ expected rtol=tol atol=tol*maximum(expected)
                    @test sum(image) ≈ sum(cropped) rtol=tol
                    @test 0 < sum(image) <= incident_rate * (1 + tol)
                end
                packed = if input_kind === :pupil
                    WavefrontSensors.curvature_intensity!(sensor, pupil, channel.source)
                else
                    WavefrontSensors.curvature_intensity_from_field!(sensor, pupil, channel.input)
                end
                @test Array(packed) ≈ vcat(map(p -> Array(p.values), channel.rates)...) rtol=tol
            end
        end
    end
end

function zernike_curvature_precision_checks(backend)
    λ = 750e-9
    source(wavelength_m, irradiance) = Source(; band=:custom, wavelength=wavelength_m,
        photon_irradiance=irradiance, T=Float64)
    src = source(λ, 8)
    @testset "Physical wavelength on a Float32 detector ($sensor_type)" for
            (sensor_type, front, rate_map) in (
                (ZernikeWFS, ZernikeOpticalFrontEnd, zernike_rate_map),
                (CurvatureWFS, CurvatureOpticalFrontEnd, curvature_rate_maps))
        tel = Telescope(; resolution=8, diameter=2, T=Float32, backend)
        pupil = PupilFunction(tel)
        sensor = sensor_type(tel; pupil_samples=4, T=Float32)
        optics = front(sensor, src)
        rates = rate_map(optics, pupil)
        planes = rates isa Tuple ? rates : (rates,)
        @test all(p -> p.metadata.spectral.wavelength_m === λ, planes)
        @test all(p -> eltype(p.values) === Float32, planes)
        prepared = prepare_wfs_optics(optics, pupil, rates)
        form_wfs_optical_products!(rates, pupil, prepared)
        @test all(p -> all(isfinite, Array(p.values)), planes)
        # Distinct physical channels can round to the same FFT wavelength.
        @test_throws WFSPreparationError prepare_wfs_optics(
            front(sensor, source(nextfloat(λ), 8)), pupil, rates)
    end

    # Both irradiances lie outside Float32's range, but their products with
    # the pupil cell areas and the expected rates in both branches fit.
    @testset "Curvature cell-integrated rate (irradiance $irradiance)" for
            (irradiance, pitch) in ((2.0^132, 2.0^-16), (2.0^-152, 2.0^16))
        function frames(T, target)
            tel = Telescope(; resolution=8, diameter=8pitch, T, backend=target)
            pupil = PupilFunction(tel)
            copyto!(pupil.opd, T[λ * (i + j^2) / 64 for i in 1:8, j in 1:8])
            optics = CurvatureOpticalFrontEnd(CurvatureWFS(tel; pupil_samples=4, T),
                source(2.0^-20, irradiance))
            rates = curvature_rate_maps(optics, pupil)
            form_wfs_optical_products!(rates, pupil, prepare_wfs_optics(optics, pupil, rates))
            return map(p -> Float64.(Array(p.values)), rates)
        end
        expected = frames(Float64, CPUBackend())
        actual = frames(Float32, backend)
        for (image, reference) in zip(actual, expected)
            @test all(isfinite, image)
            @test sum(reference) > 0
            @test image ≈ reference rtol=3e-6
            @test sum(image) ≈ sum(reference) rtol=3e-6
        end
    end
end
