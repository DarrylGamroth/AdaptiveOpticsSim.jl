function rolling_test_detector(mode=RollingExposure(); line=0.125, group=2,
    duration=0.25, noise=NoiseNone(), response_model=NullFrameResponse(), kwargs...)
    timing = RollingShutter(line; row_group_size=group, exposure_mode=mode)
    return Detector(; sensor=CMOSSensor(timing_model=timing), exposure_duration=duration,
        noise, response_model, kwargs...)
end

function rolling_test_capture!(acquisition, samples)
    offsets = Float64[]
    exposure = prepare_rolling_exposure(acquisition; samples_per_interval=samples)
    output = capture!(exposure) do dest, t
        push!(offsets, t)
        fill!(dest, 2 + 3t)
    end
    return offsets, copy(output)
end

@testset "Chronological rolling integration" begin
    for (mode, line, duration, expected_times) in (
        (RollingExposure(), 0.125, 0.25, [1, 3, 5, 7] ./ 16),
        (GlobalResetExposure(), 0.125, 0.25, [2, 5, 7] ./ 16),
        (RollingExposure(), 0.25, 0.125, [1, 5, 9] ./ 16),
        (RollingExposure(), 0.125, 0.1875, [2, 5, 7, 9, 12] ./ 32),
        (RollingExposure(), 0.0, 0.25, [0.125]),
        (GlobalResetExposure(), 0.0, 0.25, [0.125]),
    )
        det = rolling_test_detector(mode; line, duration)
        prepared = prepare_detector_acquisition(det, detector_test_intensity_map(zeros(5, 3)))
        # The final band has only one row. An affine photon rate integrates
        # exactly at the midpoint of each individual row's exposure.
        expected = zeros(5, 3)
        for row in 1:5
            lag = ((row - 1) ÷ 2) * line
            start = mode == RollingExposure() ? lag : 0.0
            stop = duration + lag
            expected[row, :] .= (stop - start) * (2 + 1.5 * (start + stop))
        end
        for samples in (1, 3)
            fill!(output_frame(det), NaN)
            times, output = rolling_test_capture!(prepared, samples)
            @test output ≈ expected
            @test length(times) == samples * length(expected_times)
            @test all(>(0), diff(times))
            @test times[cld(samples, 2):samples:end] ≈ expected_times
            @test readout_ready(det)
        end
    end

    # Decimal multiples of a line period must not add sliver intervals.
    for T in (Float32, Float64)
        det = rolling_test_detector(; T, line=0.1, duration=0.3, group=1)
        acq = prepare_detector_acquisition(det, detector_test_intensity_map(zeros(T, 5, 2)))
        times, frame = rolling_test_capture!(acq, 1)
        @test times ≈ collect(0.05:0.1:0.65) rtol=2eps(T)
        @test frame[:, 1] ≈ T[0.3 * (2 + 3 * (0.15 + k * 0.1)) for k in 0:4]
    end

    # There is no later opening with global reset. Preserve the specified
    # first duration even when it is near an integer number of line periods.
    det = rolling_test_detector(GlobalResetExposure(); line=0.1, duration=0.3, group=1)
    acq = prepare_detector_acquisition(det, detector_test_intensity_map(zeros(5, 2)))
    times, _ = rolling_test_capture!(acq, 1)
    @test first(times) == 0.3 / 2
end

@testset "Monochromatic response and global reset" begin
    curve = Detectors.SampledQuantumEfficiency
    @test_throws InvalidConfiguration curve([500e-9, Inf], [0.1, 0.6])
    @test_throws InvalidConfiguration curve([500e-9, 500e-9], [0.1, 0.6])
    for T in (Float32, Float64)
        qe = curve([500e-9, 600e-9], [0.2, 0.8]; out_of_band=0.05, T)
        for (nm, efficiency) in ((490, 0.05), (500, 0.2), (525, 0.35), (600, 0.8), (610, 0.05))
            det = rolling_test_detector(GlobalResetExposure(); qe, T)
            image = detector_test_intensity_map(zeros(T, 3, 1);
                spectral=MonochromaticChannel(nm / 1e9))
            exposure = prepare_rolling_exposure(prepare_detector_acquisition(det, image))
            frame = capture!(exposure) do values, t
                fill!(values, 8)
            end
            # Eight photons/s for 1/4 s in the first pair and 3/8 s in row 3.
            @test vec(frame) ≈ efficiency .* [2, 2, 3] rtol=16eps(T)
        end
    end
end

@testset "Response precedes row selection and output windowing" begin
    det = rolling_test_detector(; qe=0.5, psf_sampling=2, binning=2,
        readout_window=Detectors.FrameWindow(2:5, 1:2))
    input = detector_test_intensity_map(zeros(20, 12);
        normalization=DimensionlessNormalization(), spatial_measure=SpatialDensityMeasure(),
        sampling=(0.25, 0.5))
    acq = prepare_detector_acquisition(det, input; normalized_to_photon_rate=8)
    exposure = prepare_rolling_exposure(acq)
    # Sixteen input cells per detector pixel, each of area 1/8.
    out = capture!(fill!, exposure)
    @test out == repeat([0.25, 0.5, 0.5, 0.75], 1, 2)
    @test_detector_allocation @allocated(capture!(fill!, exposure)) == 0

    # A source in row 2 illuminates row 3 through the pixel response.
    # Blurring a mosaic of rates after row selection would use row 2's clock.
    blur = GaussianPixelResponse(response_width_px=0.8)
    sensor = rolling_test_detector(; response_model=blur)
    acq = prepare_detector_acquisition(sensor, detector_test_intensity_map(zeros(5, 3)))
    render! = function (dest, t)
        fill!(dest, 0)
        dest[2, 2] = 1 + t
    end
    reference = rolling_test_detector(; response_model=blur)
    source = InPlaceExposureFrameSource((dest, t, dt) -> render!(dest, t + dt / 2), (5, 3))
    expected = capture!(reference, source)
    @test expected[3, 2] > 0
    @test capture!(render!, prepare_rolling_exposure(acq)) ≈ expected
end

@testset "One readout, failure isolation and exact binding" begin
    constant! = (rate, _) -> fill!(rate, 80)
    for mode in (RollingExposure(), GlobalResetExposure())
        det = rolling_test_detector(mode; noise=NoisePhotonReadout(1.2),
            background_flux=4, dark_current=2)
        control = deepcopy(det)
        acq = prepare_detector_acquisition(det, detector_test_intensity_map(zeros(5, 3)))
        rolling = prepare_rolling_exposure(acq; samples_per_interval=4)
        rng, reference_rng = Xoshiro(123), Xoshiro(123)
        source = InPlaceFrameSource(constant!, (5, 3))
        output = capture!(constant!, rolling, rng)
        @test output === output_frame(det)
        @test output == capture!(control, source, reference_rng)
        @test rand(copy(rng)) == rand(copy(reference_rng))
        previous = copy(output)
        @test_throws ErrorException capture!(rolling, rng) do dest, t
            @test output_frame(det) == previous
            t > 0.2 && error("interrupted optical propagation")
            fill!(dest, 900)
        end
        @test output == previous
        @test readout_ready(det)
        @test rand(copy(rng)) == rand(copy(reference_rng))
        @test capture!(constant!, rolling, rng) == capture!(control, source, reference_rng)
        @test_detector_allocation @allocated(capture!(constant!, rolling, rng)) == 0
    end
    map = detector_test_intensity_map(zeros(4, 3))
    @test_throws InvalidConfiguration prepare_rolling_exposure(
        prepare_detector_acquisition(Detector(), map))
    det = rolling_test_detector()
    acq = prepare_detector_acquisition(det, map)
    @test_throws InvalidConfiguration prepare_rolling_exposure(acq; samples_per_interval=0)
    @test_throws InvalidConfiguration prepare_rolling_exposure(acq; samples_per_interval=-1)
    @test_throws InvalidConfiguration prepare_rolling_exposure(acq;
        samples_per_interval=typemax(Int64))
    overflow = rolling_test_detector(; line=floatmax(Float64), group=1)
    @test_throws InvalidConfiguration prepare_rolling_exposure(
        prepare_detector_acquisition(overflow, map))
    rolling = prepare_rolling_exposure(acq)
    capture!(acq; integration_duration=0.1)
    reject = (_, _) -> error("called before validation")
    @test_throws InvalidConfiguration capture!(reject, rolling)
    reset_integration!(det)
    prepare_detector_acquisition(det, map)
    @test_throws InvalidConfiguration capture!(reject, rolling)
end

function rolling_interference_errors(T, mode)
    n = 9
    pupil = zeros(Complex{T}, n, n)
    metadata = OpticalPlaneMetadata(PupilPlane(), pupil; coordinate_domain=MetricCoordinates(),
        sampling=(0.01, 0.01), spectral=MonochromaticChannel(600e-9),
        normalization=PhotonRateNormalization(), spatial_measure=CellIntegratedMeasure(),
        coherence=CoherentFieldCombination())
    field = ElectricField(metadata, pupil)
    camera = FraunhoferPropagation(field)
    image = IntensityMap(field, camera)
    det = rolling_test_detector(mode; T, group=3, qe=0.75)
    acq = prepare_detector_acquisition(det, image)
    frequency = 1.5
    render! = function (out, t)
        pupil[5, 5] = 3
        pupil[6, 7] = 2cispi(2frequency * t)
        propagate!(out, field, camera)
    end
    # Independent two-point Fraunhofer intensity. The phase ramp's time
    # average reduces contrast by sinc(f Δt), with Δt specific to each band.
    exact = zeros(n, n)
    for j in 1:n, i in 1:n
        lag = ((i - 1) ÷ 3) / 8
        start = mode == RollingExposure() ? lag : 0.0
        dt = 0.25 + lag - start
        spatial = ((i - 5) + 2 * (j - 5)) / n
        fringe = sinc(frequency * dt) * cospi(2 * (frequency * (start + dt / 2) - spatial))
        exact[i, j] = 0.75 * dt * (13 + 12fringe) / n^2
    end
    return map((1, 4, 16)) do samples
        fill!(output_frame(det), T(NaN))
        result = capture!(render!, prepare_rolling_exposure(acq; samples_per_interval=samples))
        norm(result - exact) / norm(exact)
    end
end

@testset "Rolling Fraunhofer interference agrees with analytic exposure" begin
    for mode in (RollingExposure(), GlobalResetExposure()), T in (Float32, Float64)
        coarse, medium, fine = rolling_interference_errors(T, mode)
        @test medium < coarse / 12
        @test fine < medium / 12
        @test fine < 6e-4
    end
end
