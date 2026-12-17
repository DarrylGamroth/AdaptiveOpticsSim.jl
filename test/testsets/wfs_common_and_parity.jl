struct CommonContractWFS <: WavefrontSensors.AbstractWFS end

@testset "Common WavefrontSensors ownership" begin
    @test !isdefined(WavefrontSensors, :ShackHartmannDirectFrontEnd)
    @test !isdefined(WavefrontSensors, :set_subaperture_calibration!)
    @test !isdefined(WavefrontSensors, :measure!)
    @test !isdefined(WavefrontSensors, :slopes)
    @test !isdefined(WavefrontSensors, :WFSNormalization)
    @test !isdefined(WavefrontSensors, :MeanValidFluxNormalization)
    @test !isdefined(WavefrontSensors, :IncidenceFluxNormalization)
    @test !isdefined(WavefrontSensors, :FluxThresholdValidSubapertures)
    for name in (:LiFT, :PreparedLiFTEstimator,
        :prepare_lift_estimator, :LiFTAnalyticJacobian,
        :LiFTNumericalJacobian, :LiFTSolveNormalEquations,
        :LiFTLevenbergMarquardt, :LiFTVarianceMapWeighting,
        :LiFTEstimationPlan, :reconstruct!, :reconstruct)
        @test !isdefined(WavefrontSensors, name)
    end
    @test MicrolensArray(; n_lenslets=2, n_pix_subap=2) isa
        MicrolensArray

    sensor = CommonContractWFS()
    @test @inferred(WavefrontSensors.sensing_mode(sensor)) isa Diffractive
    @test !(@inferred supports_sensor_preparation(sensor, nothing))
    @test !(@inferred supports_stacked_sources(sensor, nothing))
    @test !(@inferred supports_grouped_execution(sensor, nothing))
    @test @inferred(valid_subaperture_mask(sensor)) === nothing

    observation = @inferred WFSObservation(zeros(Float32, 2, 3);
        units=:electron_count, layout=:detector_frame)
    measurement = @inferred WFSMeasurement(zeros(Float32, 4);
        units=:radian, kind=:slope)
    @test observation_metadata(observation).dimensions == (2, 3)
    @test measurement_metadata(measurement).dimensions == (4,)
    observation_storage(observation)
    measurement_storage(measurement)
    @test @allocated(observation_storage(observation)) == 0
    @test @allocated(measurement_storage(measurement)) == 0
end

@testset "Pyramid batch limits and owned storage" begin
    W = WavefrontSensors
    field = zeros(ComplexF32, 32, 32)
    style = Backends.ScalarCPUStyle()
    choice = W._pyramid_batch_selection(style, field, 37, 12)
    @test choice.count == 1
    @test choice.stack_bytes == sizeof(field)
    @test_throws InvalidConfiguration W._pyramid_batch_selection(style, field, 37, 33)
    rectangular = similar(field, 32, 31)
    @test W._pyramid_modulation_batch_size(rectangular, 8) == 8
    @test_throws InvalidConfiguration W._pyramid_batch_selection(style, rectangular, 8, 12)

    # Exercise retained FFT families on the host without allocating a large stack.
    for columns in (nothing, 12)
        stack = zeros(ComplexF32, 32, 32, 2)
        fft, bfft, workspace = W._prepare_pyramid_transpose_fft(stack, columns)
        batch = W.PyramidModulationBatchWorkspace(stack, zeros(ComplexF32, 12, 12),
            ones(Float32, 6), fft, bfft, 2, workspace)
        resized = W._resize_pyramid_modulation_batch(batch, similar(field, 35, 35))
        @test typeof(resized) === typeof(batch)
        @test resized.pupil_phase === batch.pupil_phase
        @test resized.operating_weights === batch.operating_weights
        @test pointer(resized.fft_workspace.forward_input) == pointer(resized.field_stack)
        @test resized.fft_workspace.field_stack !== workspace.field_stack
        bytes = W._pyramid_batch_storage(resized)
        @test bytes.owned_bytes == 2 * 35^2 * 2 * 8 + 12^2 * 8 + 6 * 4
        @test isnothing(bytes.work_bytes) && isnothing(bytes.total_bytes)
    end
end

@testset "WFS convention controls" begin
    tel = Telescope(resolution=32, diameter=8.0, central_obstruction=0.0)
    pupil = PupilFunction(tel)
    src = Source(band=:I, magnitude=0.0)
    for i in 1:tel.params.resolution, j in 1:tel.params.resolution
        pupil.opd[i, j] = i + j / 10
    end

    pyr_auto = PyramidWFS(tel; pupil_samples=4, modulation=1.0)
    @test Optics.modulation_point_count(pyr_auto.front_end.modulation) == 8

    pyr_path = PyramidWFS(tel; pupil_samples=4, modulation=0.0,
        user_modulation_path=((1.0, 0.0), (0.0, 1.0)))
    @test Optics.modulation_point_count(pyr_path.front_end.modulation) == 2

    pyr_default = PyramidWFS(tel; pupil_samples=4, modulation=1.0)
    pyr_rooftop = PyramidWFS(tel; pupil_samples=4, modulation=1.0,
        rooftop=0.5, phase_mask_rotation_rad=0.2)
    @test pyramid_propagation_workspace(pyr_default).pyramid_mask !=
        pyramid_propagation_workspace(pyr_rooftop).pyramid_mask
    @test pyr_rooftop.front_end.phase_mask.rotation_rad == 0.2
    @test WavefrontSensors.pyramid_propagation_plan(
        pyr_default).modulation_propagation_strategy isa
        WavefrontSensors.PyramidPupilTiltStrategy
    @test WavefrontSensors._pyramid_modulation_batch_size(
        32, 8 * 1024 * 1024) == 32
    @test WavefrontSensors._pyramid_modulation_batch_size(
        32, 16 * 1024 * 1024) == 16
    @test WavefrontSensors._pyramid_modulation_batch_size(
        32, 64 * 1024 * 1024) == 4
    @test WavefrontSensors._pyramid_modulation_batch_size(
        12, 40 * 1024 * 1024) == 6
    @test WavefrontSensors._pyramid_modulation_batch_size(30, 1024, 8) == 6
    @test WavefrontSensors._pyramid_modulation_batch_size(31, 1024, 8) == 1
    @test WavefrontSensors._pyramid_modulation_batch_size(64, 1024, 64) == 64
    @test WavefrontSensors._pyramid_modulation_batch_size(
        64, 64 * 1024 * 1024, 64) == 4
    @test_throws InvalidConfiguration WavefrontSensors._pyramid_modulation_batch_size(0, 8)
    @test_throws InvalidConfiguration WavefrontSensors._pyramid_modulation_batch_size(8, 0)
    @test_throws InvalidConfiguration WavefrontSensors._pyramid_modulation_batch_size(8, 8, 0)

    @test_throws InvalidConfiguration PyramidWFS(tel;
        pupil_samples=4, phase_mask_rotation_rad=NaN)
    @test_throws InvalidConfiguration PyramidWFS(tel;
        pupil_samples=4, modulation_phase_offset_rad=NaN)
    @test_throws InvalidConfiguration BiOEdgeWFS(tel;
        pupil_samples=4, modulation_phase_offset_rad=NaN)

    bio_plain = BiOEdgeWFS(tel; pupil_samples=4, modulation=1.0)
    bio_gray = BiOEdgeWFS(tel; pupil_samples=4, modulation=1.0,
        grey_width=0.5, grey_length=1.0)
    amps = real.(bi_o_edge_propagation_workspace(
        bio_gray).bi_o_edge_masks[:, :, 1])
    @test any(x -> 0 < x < 1, amps)
    @test bi_o_edge_propagation_workspace(bio_plain).bi_o_edge_masks !=
        bi_o_edge_propagation_workspace(bio_gray).bi_o_edge_masks

    bio_gray_front_end = BiOEdgeOpticalFrontEnd(bio_gray, src)
    bio_gray_rate = photon_rate_map(bio_gray_front_end, pupil)
    bio_gray_plan = prepare_wfs_optics(
        bio_gray_front_end, pupil, bio_gray_rate)
    form_wfs_optical_products!(bio_gray_rate, pupil, bio_gray_plan)
    @test all(isfinite, bio_gray_rate.values)
end

@testset "WFS asterism and pupil-image geometry" begin
    tel = Telescope(resolution=20, diameter=8.0,
        central_obstruction=0.0)
    pupil = PupilFunction(tel)

    @test_throws InvalidConfiguration PyramidWFS(tel;
        pupil_samples=5, binning=2)
    @test_throws InvalidConfiguration BiOEdgeWFS(tel;
        pupil_samples=5, binning=2)
    @test_throws InvalidConfiguration PyramidWFS(tel;
        pupil_samples=0)
    @test_throws InvalidConfiguration BiOEdgeWFS(tel;
        pupil_samples=0)

    pyramid = PyramidWFS(tel; pupil_samples=4, diffraction_padding=3)
    WavefrontSensors.prepare_pyramid_sampling!(pyramid, pupil)
    @test size(pyramid_acquisition_products(pyramid).frame) == (12, 12)

    bi_o_edge = BiOEdgeWFS(tel; pupil_samples=4, diffraction_padding=3)
    WavefrontSensors.prepare_bi_o_edge_sampling!(bi_o_edge, pupil)
    @test size(WavefrontSensors.bi_o_edge_acquisition_products(
        bi_o_edge).frame) == (24, 24)

    ngs = Source(wavelength=589e-9, photon_irradiance=1.0)
    lgs = LGSSource(wavelength=589e-9, elongation_factor=1.4,
        photon_irradiance=1.0)
    heterogeneous = Asterism(AdaptiveOpticsSim.Optics.AbstractSource[ngs, lgs])
    bio_sensor = BiOEdgeWFS(tel; pupil_samples=4)
    heterogeneous_front_end = BiOEdgeOpticalFrontEnd(
        bio_sensor, heterogeneous)
    @test_throws WFSPreparationError photon_rate_map(
        heterogeneous_front_end, pupil)

    common_lgs = Asterism([
        LGSSource(wavelength=589e-9, elongation_factor=1.4,
            separation_arcsec=0.0, position_angle_deg=0.0, photon_irradiance=1.0),
        LGSSource(wavelength=589e-9, elongation_factor=1.4,
            separation_arcsec=3.0, position_angle_deg=90.0, photon_irradiance=2.0),
    ])
    @test AdaptiveOpticsSim.WavefrontSensors.common_wfs_calibration_source(
        common_lgs, "test WFS") === first(common_lgs.sources)
end
