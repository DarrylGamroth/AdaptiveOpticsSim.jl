function check_sodium_layer_profile_wfs(backend, ::Type{T}) where {T<:AbstractFloat}
    @testset "Sampled sodium layer profile" begin
        wavelength_m = T(589e-9)
        altitude_m = T(90_000)
        natural = Source(band=:custom, wavelength=wavelength_m,
            photon_irradiance=one(T), T=T)
        sodium = LGSSource(wavelength=wavelength_m, photon_irradiance=one(T),
            fwhm_spot_up=zero(T),
            sodium_layer_profile=SodiumLayerProfile(T[altitude_m], T[1]), T=T)
        telescope = Telescope(resolution=128, diameter=T(8),
            central_obstruction=zero(T), backend=backend, T=T)
        pupil = PupilFunction(telescope; backend=backend, T=T)

        function form_rate(optics, rate)
            prepared = prepare_wfs_optics(optics, pupil, rate)
            form_wfs_optical_products!(rate, pupil, prepared)
            @test compute_device(rate.values) == compute_device(pupil.opd)
            return Array(rate.values)
        end

        altitudes = T[90_000, 95_000, 93_000]
        weights = T[1, 3, 0]
        launch_m = (T(0.4), T(-0.3))
        profiles = (SodiumLayerProfile(altitudes, weights),
            SodiumLayerProfile(altitudes[[3, 1, 2]], weights[[3, 1, 2]]))
        sources = map(profiles) do profile
            LGSSource(wavelength=wavelength_m, photon_irradiance=one(T),
                fwhm_spot_up=T(0.1), laser_launch_xy_m=launch_m,
                sodium_layer_profile=profile, T=T)
        end

        function check_reordered_frames(frames)
            reference, reordered = frames
            @test sum(reference) > 0
            @test norm(reordered - reference) <= T(2e-5) * norm(reference)
        end

        @testset "Shack–Hartmann identity" begin
            sensor = ShackHartmannWFS(telescope; n_lenslets=4, n_pix_subap=16, T=T)
            expected = form_rate(shack_hartmann_optics(sensor, natural),
                shack_hartmann_rate_map(sensor, pupil, natural))
            actual = form_rate(shack_hartmann_optics(sensor, sodium),
                shack_hartmann_rate_map(sensor, pupil, sodium))
            @test sum(expected) > 0
            @test norm(actual - expected) <= T(2e-5) * norm(expected)
        end

        @testset "Shack–Hartmann reordered sodium layers" begin
            sensor = ShackHartmannWFS(telescope; n_lenslets=4, n_pix_subap=16, T=T)
            frames = map(sources) do source
                form_rate(shack_hartmann_optics(sensor, source),
                    shack_hartmann_rate_map(sensor, pupil, source))
            end
            check_reordered_frames(frames)
        end

        for (name, make_sensor, make_front_end, rate_map) in (
            ("Pyramid", PyramidWFS, PyramidOpticalFrontEnd, pyramid_rate_map),
            ("Bi-O-edge", BiOEdgeWFS, BiOEdgeOpticalFrontEnd, bi_o_edge_rate_map),
        )
            @testset "$name identity" begin
                for pupil_samples in (8, 1)
                    sensor = make_sensor(telescope; pupil_samples, modulation=zero(T), T=T)
                    natural_front_end = make_front_end(sensor, natural)
                    sodium_front_end = make_front_end(sensor, sodium)
                    expected = form_rate(natural_front_end, rate_map(natural_front_end, pupil))
                    actual = form_rate(sodium_front_end, rate_map(sodium_front_end, pupil))
                    @test sum(expected) > 0
                    @test norm(actual - expected) <= T(2e-5) * norm(expected)
                end
            end
            @testset "$name reordered sodium layers" begin
                sensor = make_sensor(telescope; pupil_samples=8, modulation=zero(T), T=T)
                frames = map(sources) do source
                    front_end = make_front_end(sensor, source)
                    form_rate(front_end, rate_map(front_end, pupil))
                end
                check_reordered_frames(frames)
            end
        end

        @testset "Shack–Hartmann wide spot and detector crop" begin
            fill!(pupil.amplitude, one(T))
            heights = T[90_000, 100_000]
            returns = T[0.22, 0.78]
            source = LGSSource(wavelength=wavelength_m, photon_irradiance=one(T),
                fwhm_spot_up=T(0.60), laser_launch_xy_m=(T(0.7), T(-2)),
                sodium_layer_profile=SodiumLayerProfile(heights, returns), T=T)
            uncropped = ShackHartmannWFS(telescope; n_lenslets=4, n_pix_subap=64,
                threshold=0, T=T)
            detector = ShackHartmannWFS(telescope; n_lenslets=4, n_pix_subap=32,
                threshold=0, threshold_convolution=0, T=T)
            diffraction = form_rate(shack_hartmann_optics(uncropped, natural),
                shack_hartmann_rate_map(uncropped, pupil, natural))
            actual = form_rate(shack_hartmann_optics(detector, source),
                shack_hartmann_rate_map(detector, pupil, source))

            # Direct separable spatial sum, with no periodic boundary or crop
            # normalization. At this width the discrete Gaussian normalization
            # equals its continuous integral to roundoff.
            scale = (180 * 3600 / π) * Float64(wavelength_m) / 4
            sigma = Float64(source.params.fwhm_spot_up) / sqrt(8 * log(2))
            lags = ((17:48) .- (1:64)') .* scale
            weights = Float64.(returns) ./ sum(Float64.(returns))
            inverse_altitudes = inv.(Float64.(heights))
            inverse_focus = dot(weights, inverse_altitudes)
            gaussian(shift) = exp.(-0.5 .* ((lags .- shift) ./ sigma).^2) .*
                (scale / (sqrt(2π) * sigma))
            expected = zeros(size(actual))
            for j in 1:4, i in 1:4
                pupil_x, pupil_y = (i - 1) * 64 .+ (1:64), (j - 1) * 64 .+ (1:64)
                output_x, output_y = (i - 1) * 32 .+ (1:32), (j - 1) * 32 .+ (1:32)
                lenslet = @view diffraction[pupil_x, pupil_y]
                spot = @view expected[output_x, output_y]
                for k in eachindex(weights)
                    factor = (180 * 3600 / π) * (inverse_altitudes[k] - inverse_focus)
                    dx = factor * (2i - 5 - 2)
                    dy = factor * (2j - 5 - Float64(T(0.7)))
                    spot .+= weights[k] .* (gaussian(dx) * lenslet * gaussian(dy)')
                end
            end
            @test isapprox(actual, expected; rtol=2e-5)
            @test isapprox(sum(actual), sum(expected); rtol=2e-5)
            @test 44 < sum(actual) < 46 < sum(diffraction)
        end

        @testset "Shack–Hartmann lenslet geometry" begin
            source = first(sources)
            for count in (4, 1)
                sensor = ShackHartmannWFS(telescope; n_lenslets=count,
                    n_pix_subap=16, threshold_convolution=zero(T), T=T)
                rate = shack_hartmann_rate_map(sensor, pupil, source)
                plan = prepare_wfs_optics(shack_hartmann_optics(sensor, source), pupil, rate)
                form_wfs_optical_products!(rate, pupil, plan)
                @test sum(Array(rate.values)) > 0

                @test compute_device(plan.workspace.lgs_kernel_fft) == compute_device(pupil.opd)
                spectra = Array(plan.workspace.lgs_kernel_fft)
                pad = size(spectra, 1)
                half = fld(pad, 2)
                lags = [mod(i + half, pad) - half for i in 0:(pad - 1)]
                pitch_m = 8 / count
                arcsec_per_rad = 180 * 3600 / π
                pixel_scale = arcsec_per_rad * Float64(wavelength_m) /
                    (pitch_m * plan.workspace.effective_padding)
                inverse_altitude_change = inv(Float64(altitudes[2])) - inv(Float64(altitudes[1]))
                lenslets = count == 1 ? ((1, 1),) : ((1, count), (count, 1))
                for (i, j) in lenslets
                    index = i + (j - 1) * count
                    kernel = real.(AdaptiveOpticsSim.FFTW.ifft(ComplexF64.(spectra[:, :, index])))
                    centroid_x = sum(lags[x] * kernel[x, y] for x in 1:pad, y in 1:pad)
                    centroid_y = sum(lags[y] * kernel[x, y] for x in 1:pad, y in 1:pad)
                    # At focus, the photon-weighted centroid is zero. For two
                    # lobes with weights 1/4 and 3/4, their separation adds
                    # 3/16 times its outer product to the Gaussian covariance.
                    @test isapprox(pixel_scale * centroid_x, 0; atol=2e-5)
                    @test isapprox(pixel_scale * centroid_y, 0; atol=2e-5)
                    x_m = -4 + (i - 0.5) * pitch_m
                    y_m = -4 + (j - 0.5) * pitch_m
                    factor = arcsec_per_rad * inverse_altitude_change
                    separation_x = factor * (x_m + launch_m[2])
                    separation_y = factor * (y_m - launch_m[1])
                    sigma = 0.1 / (2 * sqrt(2 * log(2)))
                    var_x = sum(lags[x]^2 * kernel[x, y] for x in 1:pad, y in 1:pad)
                    var_y = sum(lags[y]^2 * kernel[x, y] for x in 1:pad, y in 1:pad)
                    cov_xy = sum(lags[x] * lags[y] * kernel[x, y] for x in 1:pad, y in 1:pad)
                    @test isapprox(pixel_scale^2 * var_x, sigma^2 + (3 / 16) * separation_x^2; atol=2e-6)
                    @test isapprox(pixel_scale^2 * var_y, sigma^2 + (3 / 16) * separation_y^2; atol=2e-6)
                    @test isapprox(pixel_scale^2 * cov_xy, (3 / 16) * separation_x * separation_y; atol=2e-6)
                end
            end
        end
    end
end
