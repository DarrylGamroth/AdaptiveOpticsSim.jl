include("../grid_response.jl")
GridResponseTests.exercise(Array)
GridResponseTests.optical()

include(joinpath(@__DIR__, "..", "bi_o_edge_modulation.jl"))
check_edge_modulation(CPUBackend())

test_grouped_sources(CPUBackend())

@testset "Pyramid centering-factor precision" begin
    for T in (Float32, Float64), n in (8, 31, 512, 1024)
        phasor = Matrix{Complex{T}}(undef, n, n)
        @test WavefrontSensors.build_pyramid_phasor!(phasor) === phasor
        # Evaluate the rational phase independently before rounding to storage.
        for i in (1, cld(n, 2), n), j in (1, cld(n, 2), n)
            expected = Complex{T}(cispi(-BigFloat(n + 1) * (i + j - 2) / n))
            tolerance = T === Float32 ? 2eps(T) : 8n * eps(T)
            @test abs(phasor[i, j] - expected) <= tolerance
            @test abs(abs(phasor[i, j]) - 1) <= 2eps(T)
        end
        accelerated = similar(phasor)
        WavefrontSensors._build_pyramid_phasor!(KA_CPU_STYLE, accelerated)
        @test accelerated == phasor
    end
end

@testset "LGS convolution normalization" begin
    n = 8
    expected = reshape(collect(range(0.25, 2.0; length=n * n)), n, n)
    identity_kernel_fft = ones(ComplexF64, n, n)
    fft_buffer = zeros(ComplexF64, n, n)
    fft_plan = AdaptiveOpticsSim.Backends.plan_fft_backend!(fft_buffer)
    ifft_plan = AdaptiveOpticsSim.Backends.plan_ifft_backend!(fft_buffer)
    actual = copy(expected)
    WavefrontSensors.apply_lgs_convolution!(actual, identity_kernel_fft,
        fft_buffer, fft_plan, ifft_plan)
    @test actual ≈ expected rtol=1e-12 atol=1e-12
    @test sum(actual) ≈ sum(expected) rtol=1e-12

    expected_stack = cat(expected, reverse(expected; dims=2); dims=3)
    stack_fft = zeros(ComplexF64, n, n, 2)
    stack_plan = AdaptiveOpticsSim.Backends.plan_fft_backend!(stack_fft, (1, 2))
    stack_ifft = AdaptiveOpticsSim.Backends.plan_ifft_backend!(stack_fft, (1, 2))
    actual_stack = copy(expected_stack)
    WavefrontSensors.apply_lgs_convolution_stack!(actual_stack,
        ones(ComplexF64, n, n, 2), stack_fft, stack_plan, stack_ifft)
    @test actual_stack ≈ expected_stack rtol=1e-12 atol=1e-12
end

@testset "Pyramid physical four-pupil propagation" begin
    T = Float64
    tel = Telescope(resolution=16, diameter=T(8), central_obstruction=zero(T), T=T)
    pupil = PupilFunction(tel; T=T)
    pupil.opd .= reshape(T.(1:256), 16, 16) .* T(1e-10)
    src = Source(band=:custom, wavelength=T(0.75e-6), photon_irradiance=T(10), T=T)

    pyramid = PyramidWFS(tel; pupil_samples=4, modulation=T(1), T=T)
    @test @inferred(pyramid_focal_mask(pyramid)) ===
        pyramid_propagation_workspace(pyramid).pyramid_mask
    @test @allocated(pyramid_focal_mask(pyramid)) == 0
    @test !hasfield(typeof(pyramid), :estimator)
    @test !supports_valid_subaperture_mask(pyramid)
    @test valid_subaperture_mask(pyramid) === nothing
    @test !supports_reference_signal(pyramid)
    @test reference_signal(pyramid) === nothing

    front_end = PyramidOpticalFrontEnd(pyramid, src)
    rate = photon_rate_map(front_end, pupil)
    plan = prepare_wfs_optics(front_end, pupil, rate)
    @test @inferred(form_wfs_optical_products!(rate, pupil, plan)) === rate
    @test all(isfinite, rate.values)
    @test sum(rate.values) > zero(T)
    @test @allocated(form_wfs_optical_products!(rate, pupil, plan)) == 0

    intensity = pyramid_propagation_workspace(pyramid).intensity
    frame = WavefrontSensors.sample_pyramid_intensity!(pyramid, pupil, intensity)
    @test frame === pyramid_acquisition_products(pyramid).frame
    @test size(frame) == (8, 8)
    detector = Detector(noise=NoiseNone(), exposure_duration=T(0.25), qe=T(0.5), T=T)
    captured = capture!(detector, frame, src; rng=MersenneTwister(19))
    @test captured === output_frame(detector)
    @test size(captured) == size(frame)
    @test captured ≈ frame .* T(0.125)

    unit_mask = PyramidWFS(tel; pupil_samples=4, modulation=zero(T), T=T, mask_scale=one(T))
    scaled_mask = PyramidWFS(tel; pupil_samples=4, modulation=zero(T), T=T, mask_scale=T(1.5))
    @test pyramid_propagation_workspace(unit_mask).pyramid_mask !=
          pyramid_propagation_workspace(scaled_mask).pyramid_mask
    face_shifted_mask = PyramidWFS(tel; pupil_samples=4,
        modulation=zero(T), T=T,
        pupil_shift_x_pixels=(1, -1, -1, 1),
        pupil_shift_y_pixels=(1, 1, -1, -1))
    @test pyramid_propagation_workspace(unit_mask).pyramid_mask !=
          pyramid_propagation_workspace(face_shifted_mask).pyramid_mask
    uniformly_shifted_mask = PyramidWFS(tel; pupil_samples=4,
        modulation=zero(T), T=T, pupil_shift_x_pixels=1,
        pupil_shift_y_pixels=-1)
    @test uniformly_shifted_mask.front_end.phase_mask.pupil_shift_x_pixels ==
          (1, 1, 1, 1)
    @test uniformly_shifted_mask.front_end.phase_mask.pupil_shift_y_pixels ==
          (-1, -1, -1, -1)
    for invalid_scale in (0.0, -1.0, NaN, Inf)
        @test_throws InvalidConfiguration PyramidWFS(tel; pupil_samples=4, mask_scale=invalid_scale)
    end
    for invalid_shift in ((1, 2, 3), (1, 2, 3, Inf), NaN, "one")
        @test_throws InvalidConfiguration PyramidWFS(tel; pupil_samples=4,
            pupil_shift_x_pixels=invalid_shift)
    end
    @test_throws InvalidConfiguration PyramidWFS(tel; pupil_samples=4, n_pix_separation=-1)
    @test_throws InvalidConfiguration PyramidWFS(tel; pupil_samples=4, n_pix_separation=2, n_pix_edge=-1)

    lgs = LGSSource(wavelength=T(589e-9), photon_irradiance=T(4),
        sodium_layer_profile=SodiumLayerProfile(T[80_000, 90_000, 100_000], T[0.2, 0.6, 0.2]),
        laser_launch_xy_m=(T(1), T(-0.5)), fwhm_spot_up=T(0.8), T=T)
    edge = BiOEdgeWFS(tel; pupil_samples=4, T)
    edge_ws = WavefrontSensors.bi_o_edge_propagation_workspace(edge)
    n = size(edge_ws.focal_field, 1)
    plain = BiOEdgeOpticalFrontEnd(edge, src)
    plain_rate = photon_rate_map(plain, pupil)
    plain_plan = prepare_wfs_optics(plain, pupil, plain_rate)
    form_wfs_optical_products!(plain_rate, pupil, plain_plan)
    expected_rate = copy(plain_rate.values)
    @test isempty(edge_ws.fft_buffer)
    @test length(edge_ws.phasor) == 2n - 1
    expected_phases = Complex{T}[cispi(-BigFloat(n + 1) * s / n) for s in 0:(2n - 2)]
    @test maximum(abs, edge_ws.phasor .- expected_phases) <= 8eps(T)
    @test WavefrontSensors.ensure_lgs_kernel!(edge, pupil, lgs) === edge
    @test size(edge_ws.fft_buffer) == size(edge_ws.temp) == (n, n)
    @test isempty(edge_ws.scratch)
    # Growing optional sodium storage must leave the original plan valid.
    fill!(plain_rate.values, T(NaN))
    form_wfs_optical_products!(plain_rate, pupil, plain_plan)
    @test plain_rate.values == expected_rate
    cached = edge_ws.lgs_kernel_fft
    edge_tag = edge_ws.lgs_kernel_tag
    WavefrontSensors.ensure_lgs_kernel!(edge, pupil, lgs)
    @test edge_ws.lgs_kernel_fft === cached
    @test WavefrontSensors.ensure_lgs_kernel!(pyramid, pupil, lgs) === pyramid
    lgs_tag = pyramid_propagation_workspace(pyramid).lgs_kernel_tag
    lgs_front_end = PyramidOpticalFrontEnd(pyramid, lgs)
    lgs_rate = photon_rate_map(lgs_front_end, pupil)
    lgs_plan = prepare_wfs_optics(lgs_front_end, pupil, lgs_rate)
    form_wfs_optical_products!(lgs_rate, pupil, lgs_plan)
    @test all(isfinite, lgs_rate.values)
    lgs.params.sodium_layer_profile.relative_weights .= T[0.8, 0.1, 0.1]
    WavefrontSensors.ensure_lgs_kernel!(pyramid, pupil, lgs)
    WavefrontSensors.ensure_lgs_kernel!(edge, pupil, lgs)
    @test edge_ws.lgs_kernel_tag != edge_tag
    @test edge_ws.lgs_kernel_fft != cached
    @test pyramid_propagation_workspace(pyramid).lgs_kernel_tag != lgs_tag

    spectral = with_spectrum(src, SpectralBundle(T[0.70e-6, 0.80e-6], T[0.25, 0.75]; T=T))
    spectral_front_end = PyramidOpticalFrontEnd(pyramid, spectral)
    spectral_rates = photon_rate_map(spectral_front_end, pupil)
    spectral_plan = prepare_wfs_optics(spectral_front_end, pupil, spectral_rates)
    form_wfs_optical_products!(spectral_rates, pupil, spectral_plan)
    @test all(product -> all(isfinite, product.values), spectral_rates)

    path_source = Asterism([src, Source(band=:custom, wavelength=wavelength(src), photon_irradiance=T(3), T=T)])
    second_pupil = PupilFunction(tel; T=T)
    copyto!(second_pupil.opd, pupil.opd)
    path_front_end = PyramidOpticalFrontEnd(pyramid, path_source)
    path_rates = photon_rate_map(path_front_end, (pupil, second_pupil))
    path_plan = prepare_wfs_optics(path_front_end, (pupil, second_pupil), path_rates)
    form_wfs_optical_products!(path_rates, (pupil, second_pupil), path_plan)
    @test sum(path_rates[1].values) / sum(path_rates[2].values) ≈ T(10 / 3)
end

# Independent block integration oracle for the detector's native pixel scale.
function pyramid_shift_reference_sampling(intensity, factor)
    side = div(size(intensity, 1), factor)
    return [sum(@view intensity[(i-1)*factor+1:i*factor,
        (j-1)*factor+1:j*factor]) for i in 1:side, j in 1:side]
end

@testset "Pyramid fractional pupil shifts" begin
    for T in (Float32, Float64)
        @testset "$T" begin
            tol = T === Float32 ? 3e-5 : 2e-12
            tel = Telescope(resolution=16, diameter=T(8),
                central_obstruction=zero(T), T=T)
            pupil = PupilFunction(tel; T=T)
            pupil.opd .= reshape(T.(1:256), 16, 16) .* T(1e-10)
            src = Source(band=:custom, wavelength=T(0.75e-6),
                photon_irradiance=T(10), T=T)
            baseline = PyramidWFS(tel; pupil_samples=4, modulation=0, T=T)
            zero_shift = PyramidWFS(tel; pupil_samples=4, modulation=0, T=T,
                pupil_shift_x_pixels=(0, 0, 0, 0), pupil_shift_y_pixels=0.0)
            @test baseline.front_end.phase_mask.pupil_shift_x_pixels ===
                ntuple(_ -> zero(T), 4)
            @test baseline.front_end.phase_mask.pupil_shift_y_pixels ===
                ntuple(_ -> zero(T), 4)
            @test pyramid_focal_mask(baseline) == pyramid_focal_mask(zero_shift)
            integer = PyramidWFS(tel; pupil_samples=4, modulation=0, T=T,
                pupil_shift_x_pixels=(1, -1, -1, 1),
                pupil_shift_y_pixels=(1, 1, -1, -1))
            real_integer = PyramidWFS(tel; pupil_samples=4, modulation=0, T=T,
                pupil_shift_x_pixels=T.((1, -1, -1, 1)),
                pupil_shift_y_pixels=T.((1, 1, -1, -1)))
            @test pyramid_focal_mask(integer) == pyramid_focal_mask(real_integer)
            for invalid in (NaN, Inf, -Inf, (0, 0, NaN, 0),
                    (0, 0, 0, Inf), "quarter")
                @test_throws InvalidConfiguration PyramidWFS(tel;
                    pupil_samples=4, T=T, pupil_shift_x_pixels=invalid)
                @test_throws InvalidConfiguration PyramidWFS(tel;
                    pupil_samples=4, T=T, pupil_shift_y_pixels=invalid)
            end
            if T === Float32
                @test_throws InvalidConfiguration PyramidWFS(tel;
                    pupil_samples=4, T=T, pupil_shift_x_pixels=floatmax(Float64))
                @test_throws InvalidConfiguration PyramidWFS(tel;
                    pupil_samples=4, T=T,
                    pupil_shift_y_pixels=(0, 0, floatmax(Float64), 0))
            end

            for (dx, dy) in ((T(0.25), T(-0.375)), (T(-0.25), T(0.375)))
                shifted = PyramidWFS(tel; pupil_samples=4, modulation=0, T=T,
                    pupil_shift_x_pixels=dx, pupil_shift_y_pixels=dy)
                @test shifted.front_end.phase_mask.pupil_shift_x_pixels ===
                    ntuple(_ -> dx, 4)
                @test shifted.front_end.phase_mask.pupil_shift_y_pixels ===
                    ntuple(_ -> dy, 4)
                # Uniform face shifts add a common linear phase to every plane.
                # The Fourier shift theorem gives displacement (4dx, -4dy)
                # in propagated array samples, or (dx, -dy) native pixels.
                mask = pyramid_focal_mask(baseline)
                side = size(mask, 1)
                coords = [T(2pi) * (T(i-1) / side - T(0.5) + inv(T(2side)))
                    for i in 1:side]
                ramp = [cis(-T(4) * (x * dx - y * dy))
                    for x in coords, y in coords]
                @test pyramid_focal_mask(shifted) ≈ mask .* ramp rtol=tol atol=tol
                field = zeros(Complex{T}, side, side)
                offset = div(side - 16, 2)
                field[offset+1:offset+16, offset+1:offset+16] .=
                    sqrt(T(10) * T(0.5)^2) .* pupil.amplitude .*
                    cispi.(T(2) .* pupil.opd ./ wavelength(src))
                # Independent FFT propagation of the analytic phase ramp.
                phasor = [cis(-T(pi) * T(side+1) / T(side) * (i+j-2))
                    for i in 1:side, j in 1:side]
                expected = abs2.(AdaptiveOpticsSim.FFTW.ifft(
                    AdaptiveOpticsSim.FFTW.fft(field .* phasor) .* mask .* ramp))
                intensity = pyramid_propagation_workspace(shifted).intensity
                pyramid_intensity!(intensity, shifted, pupil, src)
                @test intensity ≈ expected rtol=tol atol=tol
                frame = WavefrontSensors.sample_pyramid_intensity!(shifted, pupil,
                    intensity)
                @test frame ≈ pyramid_shift_reference_sampling(expected, 4) rtol=tol atol=tol
                base_intensity = pyramid_propagation_workspace(baseline).intensity
                pyramid_intensity!(base_intensity, baseline, pupil, src)
                base_frame = WavefrontSensors.sample_pyramid_intensity!(baseline,
                    pupil, base_intensity)
                @test norm(frame - base_frame) > T(0.01) * norm(base_frame)
                @test sum(intensity) ≈ sum(base_intensity) rtol=tol
                # Final binning integrates the same displaced diffraction field.
                binned = PyramidWFS(tel; pupil_samples=4, modulation=0, T=T,
                    binning=2, pupil_shift_x_pixels=dx, pupil_shift_y_pixels=dy)
                front_end = PyramidOpticalFrontEnd(binned, src)
                rate = photon_rate_map(front_end, pupil)
                plan = prepare_wfs_optics(front_end, pupil, rate)
                form_wfs_optical_products!(rate, pupil, plan)
                @test rate.values ≈ pyramid_shift_reference_sampling(expected, 8) rtol=tol atol=tol
                @test rate.values ≈ pyramid_shift_reference_sampling(frame, 2) rtol=tol atol=tol
                @test WavefrontSensors.sample_pyramid_intensity!(binned, pupil,
                    pyramid_propagation_workspace(binned).intensity) ≈ rate.values
                detector = Detector(noise=NoiseNone(), exposure_duration=T(0.25),
                    qe=T(0.5), T=T)
                @test capture!(detector, rate.values, src) ≈ rate.values .* T(0.125)
                @test @allocated(form_wfs_optical_products!(rate, pupil, plan)) == 0
            end

            # Both paired and independent physical face registration preserve
            # the pupil-tilt propagation model for nonzero modulation.
            for (sx, sy) in (
                    (T.((0.25, -0.375, -0.375, 0.25)),
                        T.((-0.125, -0.125, 0.375, 0.375))),
                    (T.((0.25, -0.375, 0.125, -0.25)),
                        T.((-0.125, 0.25, 0.375, -0.25))))
                shifted = PyramidWFS(tel; pupil_samples=4, modulation=T(1), T=T,
                    pupil_shift_x_pixels=sx, pupil_shift_y_pixels=sy)
                front_end = PyramidOpticalFrontEnd(shifted, src)
                rate = photon_rate_map(front_end, pupil)
                plan = prepare_wfs_optics(front_end, pupil, rate)
                form_wfs_optical_products!(rate, pupil, plan)
                workspace = pyramid_propagation_workspace(shifted)
                side = size(workspace.intensity, 1)
                focal_coordinates = [T(2pi) * (T(i-1) / side - T(0.5) +
                    inv(T(2side))) for i in 1:side]
                mask = [cis(-T(4) * maximum(((2+sx[1])*x + (2-sy[1])*y,
                    (-2+sx[2])*x + (2-sy[2])*y,
                    (-2+sx[3])*x + (-2-sy[3])*y,
                    (2+sx[4])*x + (-2-sy[4])*y)))
                    for x in focal_coordinates, y in focal_coordinates]
                @test workspace.pyramid_mask ≈ mask rtol=tol atol=tol
                phasor = [cis(-T(pi) * T(side+1) / T(side) * (i+j-2))
                    for i in 1:side, j in 1:side]
                pupil_coordinates = T[2π * (i - 8.5) / 16 for i in 1:16]
                field = zeros(Complex{T}, side, side)
                offset = div(side - 16, 2)
                modulation = shifted.front_end.modulation
                expected = zeros(T, side, side)
                for point in eachindex(modulation.amplitude_weights)
                    x, y = modulation_offset(modulation.policy, point, T)
                    tilt = [cis(x * c2 + y * c1) for c1 in pupil_coordinates,
                        c2 in pupil_coordinates]
                    field[offset+1:offset+16, offset+1:offset+16] .=
                        sqrt(T(10) * T(0.5)^2) .* pupil.amplitude .* tilt .*
                        cispi.(T(2) .* pupil.opd ./ wavelength(src))
                    expected .+= abs2.(AdaptiveOpticsSim.FFTW.ifft(
                        AdaptiveOpticsSim.FFTW.fft(field .* phasor) .* mask)) .*
                        abs2(modulation.amplitude_weights[point])
                end
                @test workspace.intensity ≈ expected rtol=tol atol=tol
                @test rate.values ≈ pyramid_shift_reference_sampling(expected, 4) rtol=tol atol=tol
                @test @allocated(form_wfs_optical_products!(rate, pupil, plan)) == 0
            end
        end
    end
end

@testset "Uncentered Pyramid diffraction and modulation camera" begin
    for T in (Float32, Float64)
        tol = T === Float32 ? 3e-5 : 2e-12
        tel = Telescope(resolution=16, diameter=T(8),
            central_obstruction=zero(T), T=T)
        pupil = PupilFunction(tel; T=T)
        pupil.opd .= reshape(T.(1:256), 16, 16) .* T(1e-10)
        src = Source(band=:custom, wavelength=T(0.75e-6),
            photon_irradiance=T(10), T=T)
        baseline = PyramidWFS(tel; pupil_samples=4, modulation=0, T=T,
            psf_centering=false)
        dx, dy = T(0.25), T(-0.375)
        sensor = PyramidWFS(tel; pupil_samples=4, modulation=0, T=T,
            psf_centering=false, pupil_shift_x_pixels=dx, pupil_shift_y_pixels=dy)
        side = size(pyramid_focal_mask(sensor), 1)
        coords = [T(2pi) * (T(i-1) / side - T(0.5)) for i in 1:side]
        ramp = [cis(-T(4) * (x * dx - y * dy)) for x in coords, y in coords]
        mask = pyramid_focal_mask(baseline) .* ramp
        @test pyramid_focal_mask(sensor) ≈ mask rtol=tol atol=tol
        field = zeros(Complex{T}, side, side)
        offset = div(side - 16, 2)
        field[offset+1:offset+16, offset+1:offset+16] .=
            sqrt(T(10) * T(0.5)^2) .* pupil.amplitude .*
            cispi.(T(2) .* pupil.opd ./ wavelength(src))
        focal_field = AdaptiveOpticsSim.FFTW.fftshift(AdaptiveOpticsSim.FFTW.fft(field))
        expected = abs2.(AdaptiveOpticsSim.FFTW.ifft(focal_field .* mask))
        intensity = pyramid_propagation_workspace(sensor).intensity
        @test pyramid_intensity!(intensity, sensor, pupil, src) === intensity
        @test all(isfinite, intensity)
        @test sum(intensity) > zero(T)
        @test intensity ≈ expected rtol=tol atol=tol
        frame = WavefrontSensors.sample_pyramid_intensity!(sensor, pupil, intensity)
        @test frame ≈ pyramid_shift_reference_sampling(expected, 4) rtol=tol atol=tol
        @test pyramid_modulation_frame(sensor, pupil, src) ≈
            abs2.(focal_field) ./ T(side)^2 rtol=tol atol=tol
    end
end

@testset "Pyramid gain-sensing FFT range" for T in (Float32, Float64), centered in (false, true)
    telescope = Telescope(resolution=16, diameter=1, T=T)
    pupil = PupilFunction(telescope)
    sensor = PyramidWFS(telescope; pupil_samples=4, modulation=0, T, psf_centering=centered)
    source(flux) = Source(; band=:custom, wavelength=T(800e-9), photon_irradiance=flux, T)
    flux = floatmax(T) / 32
    expected = pyramid_modulation_frame(sensor, pupil, source(one(T)))
    bright = pyramid_modulation_frame(sensor, pupil, source(flux))
    @test all(isfinite, bright)
    @test bright ./ flux ≈ expected rtol=64eps(T)
end

@testset "Fractional Pyramid mask in AOC gain sensing" begin
    tel = Telescope(resolution=16, diameter=8.0, central_obstruction=0.0)
    pupil = PupilFunction(tel)
    src = Source(band=:custom, wavelength=0.75e-6, photon_irradiance=10.0)
    sensor = PyramidWFS(tel; pupil_samples=4, modulation=1.0,
        pupil_shift_x_pixels=(0.25, -0.375, 0.125, -0.25),
        pupil_shift_y_pixels=(-0.125, 0.25, 0.375, -0.25))
    mask = pyramid_focal_mask(sensor)
    frame = pyramid_modulation_frame(sensor, pupil, src)
    side = size(mask, 1)
    coords = collect(range(-1.0, 1.0; length=side))
    basis = cat([x for x in coords, y in coords],
        [x^2 + y^2 for x in coords, y in coords]; dims=3)
    optical_gains = AdaptiveOpticsCalibration.OpticalGains
    specification = optical_gains.GainSensingSpecification(mask, basis, frame)
    plan = AdaptiveOpticsCalibration.prepare(optical_gains.GainSensing(), specification)
    @test plan.mask == mask
    @test plan.mask !== mask
    product = AdaptiveOpticsCalibration.allocate_result(plan)
    workspace = AdaptiveOpticsCalibration.allocate_workspace(plan)
    AdaptiveOpticsCalibration.process!(product, workspace, plan,
        optical_gains.GainSensingInputs(frame))
    @test !any(optical_gains.weak_mode_mask(product))
    @test all(isfinite, optical_gains.current_sensitivities(product))
    @test optical_gains.optical_gains(product) ≈ ones(2) rtol=1e-12 atol=1e-12
end

@testset "Bi-O-edge physical four-pupil propagation" begin
    T = Float64
    tel = Telescope(resolution=16, diameter=T(8),
        central_obstruction=zero(T), T=T)
    pupil = PupilFunction(tel; T=T)
    pupil.opd .= reshape(T.(1:256), 16, 16) .* T(1e-10)
    src = Source(band=:custom, wavelength=T(0.75e-6),
        photon_irradiance=T(10), T=T)
    bio = BiOEdgeWFS(tel; pupil_samples=2, modulation=zero(T), T=T)

    @test !hasfield(typeof(bio), :estimator)
    @test !supports_valid_subaperture_mask(bio)
    @test valid_subaperture_mask(bio) === nothing
    @test !supports_reference_signal(bio)
    @test reference_signal(bio) === nothing

    front_end = BiOEdgeOpticalFrontEnd(bio, src)
    rate = photon_rate_map(front_end, pupil)
    plan = prepare_wfs_optics(front_end, pupil, rate)
    @test @inferred(form_wfs_optical_products!(rate, pupil, plan)) === rate
    @test all(isfinite, rate.values)
    @test sum(rate.values) > zero(T)
    @test @allocated(form_wfs_optical_products!(rate, pupil, plan)) == 0

    detector = Detector(noise=NoiseNone(), exposure_duration=T(0.25),
        qe=T(0.5), T=T)
    captured = capture!(detector, rate.values, src; rng=MersenneTwister(19))
    @test captured === output_frame(detector)
    @test size(captured) == size(rate.values)
    @test captured ≈ rate.values .* T(0.125)

    spectral = with_spectrum(src,
        SpectralBundle(T[0.70e-6, 0.80e-6], T[0.25, 0.75]; T=T))
    spectral_front_end = BiOEdgeOpticalFrontEnd(bio, spectral)
    spectral_rates = photon_rate_map(spectral_front_end, pupil)
    spectral_plan = prepare_wfs_optics(
        spectral_front_end, pupil, spectral_rates)
    form_wfs_optical_products!(spectral_rates, pupil, spectral_plan)
    @test all(product -> all(isfinite, product.values), spectral_rates)

    path_source = Asterism([src, Source(band=:custom,
        wavelength=wavelength(src), photon_irradiance=T(3), T=T)])
    second_pupil = PupilFunction(tel; T=T)
    copyto!(second_pupil.opd, pupil.opd)
    path_front_end = BiOEdgeOpticalFrontEnd(bio, path_source)
    path_rates = photon_rate_map(
        path_front_end, (pupil, second_pupil))
    path_plan = prepare_wfs_optics(
        path_front_end, (pupil, second_pupil), path_rates)
    form_wfs_optical_products!(
        path_rates, (pupil, second_pupil), path_plan)
    @test sum(path_rates[1].values) / sum(path_rates[2].values) ≈ T(10 / 3)
end

@testset "Four-pupil pupil-reflectivity throughput" begin
    transmission = 0.25
    src = Source(band=:custom, wavelength=0.75e-6, photon_irradiance=1.0)
    full_tel = Telescope(resolution=16, diameter=8.0, central_obstruction=0.0)
    attenuated_tel = Telescope(resolution=16, diameter=8.0, central_obstruction=0.0, pupil_reflectivity=transmission)
    full_pupil = PupilFunction(full_tel)
    attenuated_pupil = PupilFunction(attenuated_tel)

    full_pyramid = PyramidWFS(full_tel; pupil_samples=2, modulation=0.0)
    attenuated_pyramid = PyramidWFS(attenuated_tel; pupil_samples=2, modulation=0.0)
    full_intensity = pyramid_propagation_workspace(full_pyramid).intensity
    attenuated_intensity = pyramid_propagation_workspace(attenuated_pyramid).intensity
    pyramid_intensity!(full_intensity, full_pyramid, full_pupil, src)
    pyramid_intensity!(attenuated_intensity, attenuated_pyramid, attenuated_pupil, src)
    @test sum(full_intensity) > 0
    @test sum(attenuated_intensity) ≈ transmission * sum(full_intensity)

    full_bio = BiOEdgeWFS(full_tel; pupil_samples=2, modulation=0.0)
    attenuated_bio = BiOEdgeWFS(attenuated_tel; pupil_samples=2, modulation=0.0)
    bi_o_edge_intensity!(full_bio.front_end.propagation.workspace.intensity, full_bio, full_pupil, src)
    bi_o_edge_intensity!(attenuated_bio.front_end.propagation.workspace.intensity, attenuated_bio, attenuated_pupil, src)
    @test sum(attenuated_bio.front_end.propagation.workspace.intensity) ≈
          transmission * sum(full_bio.front_end.propagation.workspace.intensity)
end

check_sodium_layer_profile_wfs(CPUBackend(), Float64)

@testset "Pyramid active columns preserve the full sampled spectrum" begin
    W = WavefrontSensors
    for T in (Float32, Float64), (width, padding, centered) in
            ((9, 2, true), (12, 3, true), (9, 1, true), (8, 2, false),
                (128, 4, true), (127, 4, true))
        tel = Telescope(; resolution=width, diameter=T(8), T)
        pupil = PupilFunction(tel; T)
        src = Source(; band=:custom, wavelength=T(750e-9), photon_irradiance=T(10), T)
        field = ElectricField(pupil, src)
        randn!(Xoshiro(537), field.values)
        sensor = PyramidWFS(tel; pupil_samples=width, diffraction_padding=padding,
            psf_centering=centered, modulation=0, phase_mask_rotation_rad=0.23, T)
        ws = pyramid_propagation_workspace(sensor)
        n = width * padding
        active = div(n - width, 2) .+ (1:width)
        @test length(ws.phasor) == 2n - 1
        @test !isnothing(ws.column_fft) == (centered && padding > 1)
        if !isnothing(ws.column_fft)
            tiled = T === Float32 && n == 512 && Backends._native_fftw()
            @test !isnothing(ws.column_fft.tiles) == tiled
        end
        # A full transform detects stale padding, missing edge columns and
        # centering a cropped pupil about the wrong sample.
        padded = zeros(ComplexF64, n, n)
        padded[active, active] .= field.values
        if centered
            for j in 1:n, i in 1:n
                padded[i, j] *= cispi(-(n + 1) * (i + j - 2) / n)
            end
        end
        spectrum = Backends.fft(padded)
        centered || (spectrum = circshift(spectrum, (n ÷ 2, n ÷ 2)))
        expected = Backends.ifft(spectrum .* ws.pyramid_mask)
        for buffer in (ws.field, ws.focal_field, ws.pupil_field, ws.intensity)
            fill!(buffer, T(NaN))
        end
        result = W._pyramid_native_rate!(sensor.front_end, field,
            Backends.launch_kernel!, Backends.execute_fft_plan!)
        tol = T === Float32 ? 3e-6 : 2e-12
        @test ws.pupil_field ≈ expected rtol=tol
        @test result ≈ abs2.(expected) rtol=tol
        @test sum(Float64, result) ≈ sum(abs2, expected) rtol=tol
        # A rate-only front end overwrites the spectrum in place. Poison
        # both the reused plane and the output before each new exposure.
        if n == 512 && T === Float32
            # Each tilt must start with fresh row margins even though the
            # previous unscaled inverse still occupies the shared plane.
            path = ((1.25, -0.75, 2), (-0.5, 1.5, 1), (0.0, 0.0, 0))
            reference = zeros(Float64, n, n)
            for (x, y, weight) in path
                tilted = copy(padded)
                for (j, col) in enumerate(active), (i, row) in enumerate(active)
                    phase = (x * (2j - width - 1) + y * (2i - width - 1)) / width
                    tilted[row, col] *= cispi(phase)
                end
                plane = Backends.ifft(Backends.fft(tilted) .* ws.pyramid_mask)
                reference .+= (weight / 3) .* abs2.(plane)
            end
            front = W._prepare_pyramid(PyramidOpticalFrontEnd, tel, nothing, nothing;
                pupil_samples=width, diffraction_padding=padding, modulation=0,
                user_modulation_path=path, phase_mask_rotation_rad=0.23, T)
            rate = pyramid_propagation_workspace(front)
            @test rate.points.focal_field === rate.points.pupil_field
            for factor in (1, 2)
                fill!(rate.points.focal_field, ComplexF32(NaN))
                fill!(rate.intensity, NaN32)
                field.values .*= factor
                measured = W._pyramid_native_rate!(front, field,
                    Backends.launch_kernel!, Backends.execute_fft_plan!)
                @test measured ≈ factor^2 .* reference rtol=tol
                @test sum(Float64, measured) ≈ sum(abs2, padded) * factor^2 rtol=tol
            end
        end
    end
end

@testset "Tiled Pyramid return transpose preserves every sample bit" begin
    # The phase is complex. A conjugating transpose or an exchange of real
    # and imaginary lanes corrupts these distinct samples. Check untouched
    # neighbours as well as the entire overwritten region.
    rng = Xoshiro(505)
    for (n, width) in ((96, 32), (192, 64))
        words = rand(rng, UInt64, n, width)
        words[1:4] .= (0x0000000080000000, 0x8000000000000000, 0x7fc000ff3f800000,
            0x3f8000007fc00001)
        tile = copy(reinterpret(ComplexF32, words))
        original = copy(tile)
        dest = similar(tile, n, n)
        for offset in 0:width:(n - width)
            fill!(dest, ComplexF32(NaN, -Inf))
            expected = copy(reinterpret(UInt64, dest))
            expected[(offset + 1):(offset + width), :] .= permutedims(words)
            WavefrontSensors._pyramid_scatter!(dest, tile, offset)
            @test reinterpret(UInt64, dest) == expected
            @test reinterpret(UInt64, tile) == reinterpret(UInt64, original)
        end
    end
end

@testset "Masked Pyramid axis consumes only active columns before each overwrite" begin
    if Backends._native_fftw()
        rng = Xoshiro(942)
        # Exercise both widths and the largest tiled grid.
        for n in (512, 544, 2048)
            # Deliberately end in a partial group. NaNs outside the pupil expose
            # a gather that reads past the last active column.
            active = 138:370
            field = zeros(ComplexF32, n, n)
            randn!(rng, view(field, :, active))
            mask = cis.(randn(rng, Float32, n, n))
            spectrum = Backends.fft(ComplexF64.(field), (2,))
            expected = n .* Backends.ifft(spectrum .* mask, (2,))
            storage = permutedims(mask)
            tiles = WavefrontSensors._pyramid_axis_tiles(field, transpose(storage))
            @test size(tiles.tile) == (n, n == 544 ? 32 : 64)
            columns = (; active, tiles)
            for reuse in (false, true)
                src = fill(ComplexF32(NaN), n, n)
                src[:, active] .= view(field, :, active)
                dest = reuse ? src : fill(ComplexF32(NaN), n, n)
                fill!(tiles.tile, ComplexF32(NaN))
                WavefrontSensors._pyramid_masked_axis!(dest, src, storage, columns)
                @test dest ≈ expected rtol=3e-6
            end
        end
    end
end

@testset "Pyramid final inverse reuses the tile without replacing its input" begin
    if Backends._native_fftw()
        field = randn(Xoshiro(941), ComplexF32, 512, 512)
        saved = copy(field)
        tiles = WavefrontSensors._pyramid_axis_tiles(field, transpose(similar(field)))
        # A full 2-D inverse would transform y twice. The y pass is complete.
        expected = Backends.ifft(ComplexF64.(saved), (1,)) ./ size(field, 2)
        out = fill(NaN32, size(field))
        fill!(tiles.tile, ComplexF32(NaN))
        WavefrontSensors._pyramid_detect_tiles!(out, field, tiles, true, true)
        @test out ≈ abs2.(expected) rtol=3e-6
        @test field == saved
        fill!(tiles.tile, ComplexF32(NaN))
        WavefrontSensors._pyramid_detect_tiles!(out, field, tiles, false, false)
        @test field ≈ expected rtol=3e-6
        @test out ≈ 2 .* abs2.(expected) rtol=3e-6
    end
end

@testset "Pyramid inverse preserves phase and accumulates intensity" begin
    for T in (Float32, Float64), n in (17, 48)
        field = zeros(Complex{T}, n, n)
        plan = Backends.plan_repeated_ifft_backend!(field)
        out = fill(T(0.25), n, n)
        expected = Float64.(out)
        for seed in (25, 26)
            randn!(Xoshiro(seed), field)
            inverse = Backends.ifft(ComplexF64.(field))
            expected .+= abs2.(inverse)
            WavefrontSensors._accumulate_pyramid_inverse!(out, field, plan)
            tol = T === Float32 ? 3e-6 : 2e-12
            @test field ≈ inverse rtol=tol
            @test out ≈ expected rtol=tol
        end
    end
end
