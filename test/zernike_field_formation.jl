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
