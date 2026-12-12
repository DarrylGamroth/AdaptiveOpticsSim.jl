function prepared_direct_image_allocations(prepared)
    form_direct_image!(prepared)
    return @allocated form_direct_image!(prepared)
end

test_fraunhofer_normalization(Backends.CPUBackend())

@testset "Prepared CPU pupil centering" begin
    for T in (Float32, Float64), padding in (1, 2)
        pupil = PupilFunction(Telescope(resolution=9, diameter=T(4), T=T))
        src = Source(band=:custom, wavelength=T(800e-9), photon_irradiance=T(2), T=T)
        field = ElectricField(pupil, src; zero_padding=padding)
        centered = prepare_pupil_field(pupil, src, field; center_even_grid=true)
        plain = prepare_pupil_field(pupil, src, field)
        n = size(field.values, 1)
        @test isnothing(plain.centering_phases)
        @test iseven(n) ? length(centered.centering_phases) == 2n - 1 : isnothing(centered.centering_phases)
        for opd in (zero(T), T(3e-8))
            fill!(pupil.opd, opd)
            fill_electric_field!(field, pupil, plain)
            expected = copy(field.values)
            if iseven(n)
                for j in 1:n, i in 1:n
                    k = mod(-(n + 1) * (i + j - 2), 2n)
                    expected[i, j] *= cispi(k / n)
                end
            end
            fill_electric_field!(field, pupil, centered)
            @test field.values ≈ expected rtol=16eps(T)
        end
    end
end

@testset "Prepared direct-science formation" begin
    tel = Telescope(resolution=16, diameter=8.0,
        central_obstruction=0.0)
    src = Source(band=:custom, wavelength=0.8e-6,
        photon_irradiance=2.0)
    pupil = PupilFunction(tel)
    opd = reshape(collect(range(-5e-9, 5e-9; length=256)), 16, 16)
    apply_opd!(pupil, opd)
    field = ElectricField(pupil, src; zero_padding=2)
    propagation = FraunhoferPropagation(field)
    output = IntensityMap(field, propagation)
    prepared = prepare_direct_imaging(pupil, src, field, output)

    formed = @inferred form_direct_image!(prepared)
    @test formed === output
    @test output.metadata.kind isa FocalPlane
    @test output.metadata.coordinate_domain isa AngularCoordinates
    @test output.metadata.normalization isa PhotonRateNormalization
    @test output.metadata.spatial_measure isa CellIntegratedMeasure
    @test output.metadata.coherence isa IncoherentIntensityAddition
    @test output.metadata.spectral == MonochromaticChannel(wavelength(src))
    @test sum(output.values) ≈ sum(pupil_photon_rate_map(tel, src))
    @test @allocated(form_direct_image!(prepared)) == 0

    initial_output = copy(output.values)
    apply_opd!(pupil, 20 .* opd)
    @test form_direct_image!(prepared) === output
    @test output.values != initial_output
    @test sum(output.values) ≈ sum(pupil_photon_rate_map(tel, src))

    output_before = copy(output.values)
    replacement_values = similar(output.values)
    fill!(replacement_values, -1.0)
    replacement_output = IntensityMap(output.metadata, replacement_values)
    @test_throws InvalidConfiguration AdaptiveOpticsSim.Optics.
        _form_prepared_direct_image!(
        prepared, pupil, field, replacement_output, prepared.workspace)
    @test replacement_output.values == fill(-1.0, size(replacement_values))
    @test output.values == output_before

    replacement_field_values = copy(field.values)
    replacement_field = ElectricField(field.metadata,
        replacement_field_values)
    @test_throws InvalidConfiguration AdaptiveOpticsSim.Optics.
        _form_prepared_direct_image!(
        prepared, pupil, replacement_field, output, prepared.workspace)
    @test output.values == output_before

    replacement_pupil = PupilFunction(tel)
    @test_throws InvalidConfiguration AdaptiveOpticsSim.Optics.
        _form_prepared_direct_image!(
        prepared, replacement_pupil, field, output, prepared.workspace)
    @test output.values == output_before

    other_stage = prepare_direct_imaging(pupil, src;
        zero_padding=2)
    @test_throws InvalidConfiguration AdaptiveOpticsSim.Optics.
        _form_prepared_direct_image!(
        prepared, pupil, field, output, other_stage.workspace)
    @test output.values == output_before

    formation = prepare_pupil_field(pupil, src, field)
    fill_electric_field!(field, pupil, formation)
    preformed_output = IntensityMap(field, FraunhoferPropagation(field))
    preformed = prepare_direct_imaging(src, field, preformed_output)
    @test @inferred(form_direct_image!(preformed)) === preformed_output
    @test preformed_output.values ≈ output.values
    @test @allocated(form_direct_image!(preformed)) == 0

    normalized = Source(band=:custom, wavelength=wavelength(src),
        normalized_power=1.0)
    normalized_field = ElectricField(pupil, normalized; zero_padding=2)
    normalized_output = IntensityMap(normalized_field,
        FraunhoferPropagation(normalized_field))
    @test_throws InvalidConfiguration prepare_direct_imaging(pupil,
        normalized, normalized_field, normalized_output)

    one_sample_arcsec = focal_plane_pixel_scale_arcsec(output)
    positive_x = Source(band=:custom, wavelength=wavelength(src),
        photon_irradiance=photon_irradiance(src),
        separation_arcsec=one_sample_arcsec, position_angle_deg=0.0)
    positive_y = Source(band=:custom, wavelength=wavelength(src),
        photon_irradiance=photon_irradiance(src),
        separation_arcsec=one_sample_arcsec, position_angle_deg=90.0)
    on_axis = prepare_direct_imaging(pupil, src; zero_padding=2)
    x_shifted = prepare_direct_imaging(pupil, positive_x;
        zero_padding=2)
    y_shifted = prepare_direct_imaging(pupil, positive_y;
        zero_padding=2)
    @test isnothing(on_axis.workspace.unshifted_intensity)
    @test size(x_shifted.workspace.unshifted_intensity) == size(output.values)
    @test typeof(on_axis) === typeof(x_shifted)
    @test_throws InvalidConfiguration Optics._require_prepared_direct_workspace(
        on_axis.workspace, x_shifted.plan)
    on_axis_values = copy(intensity_values(form_direct_image!(on_axis)))
    x_values = intensity_values(form_direct_image!(x_shifted))
    y_values = intensity_values(form_direct_image!(y_shifted))
    @test x_shifted.plan.shift_samples == (1, 0)
    @test y_shifted.plan.shift_samples == (0, 1)
    @test x_values == circshift(on_axis_values, (1, 0))
    @test y_values == circshift(on_axis_values, (0, 1))

    oriented_values = copy(field.values)
    oriented_metadata = OpticalPlaneMetadata(PupilPlane(), oriented_values;
        coordinate_domain=field.metadata.coordinate_domain,
        sampling=field.metadata.sampling,
        origin=field.metadata.origin,
        centering=field.metadata.centering,
        orientation=PlaneAxisOrientation((:y, :x), (-1, 1)),
        spectral=field.metadata.spectral,
        normalization=field.metadata.normalization,
        spatial_measure=field.metadata.spatial_measure,
        coherence=field.metadata.coherence)
    oriented_field = ElectricField(oriented_metadata, oriented_values)
    oriented_on_axis = prepare_direct_imaging(src, oriented_field)
    oriented_x = prepare_direct_imaging(positive_x, oriented_field)
    oriented_y = prepare_direct_imaging(positive_y, oriented_field)
    oriented_reference = copy(intensity_values(
        form_direct_image!(oriented_on_axis)))
    oriented_x_values = intensity_values(form_direct_image!(oriented_x))
    oriented_y_values = intensity_values(form_direct_image!(oriented_y))
    @test oriented_x.plan.shift_samples == (0, 1)
    @test oriented_y.plan.shift_samples == (-1, 0)
    @test oriented_x_values == circshift(oriented_reference, (0, 1))
    @test oriented_y_values == circshift(oriented_reference, (-1, 0))

    unsupported_orientation = OpticalPlaneMetadata(PupilPlane(),
        oriented_values;
        coordinate_domain=field.metadata.coordinate_domain,
        sampling=field.metadata.sampling,
        origin=field.metadata.origin,
        centering=field.metadata.centering,
        orientation=PlaneAxisOrientation((:row, :column)),
        spectral=field.metadata.spectral,
        normalization=field.metadata.normalization,
        spatial_measure=field.metadata.spatial_measure,
        coherence=field.metadata.coherence)
    unsupported_field = ElectricField(unsupported_orientation,
        oriented_values)
    @test_throws InvalidConfiguration prepare_direct_imaging(src,
        unsupported_field)

    huge_offset = Source(band=:custom, wavelength=wavelength(src),
        photon_irradiance=photon_irradiance(src),
        separation_arcsec=1.0e17, position_angle_deg=0.0)
    field_before = copy(field.values)
    output_before_huge_offset = copy(output.values)
    @test_throws InvalidConfiguration prepare_direct_imaging(huge_offset,
        field, output)
    @test field.values == field_before
    @test output.values == output_before_huge_offset
end

@testset "Direct-science source composition" begin
    tel = Telescope(resolution=16, diameter=8.0,
        central_obstruction=0.0)
    wavelength_m = 0.8e-6
    on_axis = Source(band=:custom, wavelength=wavelength_m,
        photon_irradiance=2.0)
    one_pixel_arcsec = (180 * 3600 / pi) * wavelength_m /
        tel.params.diameter / 2
    off_axis = Source(band=:custom, wavelength=wavelength_m,
        photon_irradiance=1.0, separation_arcsec=one_pixel_arcsec, position_angle_deg=0.0)
    pupil = PupilFunction(tel)

    asterism = prepare_direct_imaging(pupil,
        Asterism([on_axis, off_axis]); zero_padding=2)
    @test asterism.components isa FixedSizeVector
    @test asterism.products isa FixedSizeVector
    @test isconcretetype(eltype(asterism.components))
    @test isconcretetype(eltype(asterism.products))
    combined = @inferred form_direct_image!(asterism)
    component_maps = asterism.products
    @test length(component_maps) == 2
    @test intensity_values(combined) ≈
        intensity_values(component_maps[1]) .+
        intensity_values(component_maps[2])
    @test prepared_direct_image_allocations(asterism) == 0

    replacement_products = copy(asterism.products)
    first_product = first(replacement_products)
    replacement_products[1] = IntensityMap(first_product.metadata,
        copy(first_product.values))
    combined_before_rejection = copy(combined.values)
    @test_throws InvalidConfiguration accumulate_intensity!(combined,
        replacement_products, asterism.accumulation)
    @test combined.values == combined_before_rejection

    first_component = asterism.components[1]
    second_component = asterism.components[2]
    first_bound_product = asterism.products[1]
    second_bound_product = asterism.products[2]
    asterism.components[1] = second_component
    asterism.components[2] = first_component
    asterism.products[1] = second_bound_product
    asterism.products[2] = first_bound_product
    fill!(combined.values, -3.0)
    @test_throws InvalidConfiguration form_direct_image!(asterism)
    @test all(==(-3.0), combined.values)
    asterism.components[1] = first_component
    asterism.components[2] = second_component
    asterism.products[1] = first_bound_product
    asterism.products[2] = second_bound_product
    form_direct_image!(asterism)

    mixed_lgs = LGSSource(wavelength=wavelength_m,
        photon_irradiance=0.5, separation_arcsec=one_pixel_arcsec, position_angle_deg=90.0)
    mixed_sources = AdaptiveOpticsSim.Optics.AbstractSource[on_axis, mixed_lgs]
    mixed = prepare_direct_imaging(pupil, Asterism(mixed_sources);
        zero_padding=2)
    @test mixed.components isa FixedSizeVector
    @test isconcretetype(eltype(mixed.components))
    mixed_output = form_direct_image!(mixed)
    mixed_explicit = zeros(eltype(mixed_output.values),
        size(mixed_output.values))
    for product in mixed.products
        mixed_explicit .+= product.values
    end
    @test mixed_output.values ≈ mixed_explicit
    @test prepared_direct_image_allocations(mixed) == 0

    extended = with_extended_source(on_axis,
        PointCloudSourceModel([(0.0, 0.0), (one_pixel_arcsec, 0.0)],
            [0.25, 0.75]))
    extended_prepared = prepare_direct_imaging(pupil,
        extended_source_asterism(extended); zero_padding=2)
    extended_output = form_direct_image!(extended_prepared)
    @test sum(intensity_values(extended_output)) ≈
        sum(pupil_photon_rate_map(tel, on_axis))
    @test_throws UnsupportedAlgorithm prepare_direct_imaging(pupil,
        extended; zero_padding=2)

    gaussian = with_extended_source(on_axis,
        GaussianDiskSourceModel(sigma_arcsec=one_pixel_arcsec,
            n_side=5))
    gaussian_prepared = prepare_direct_imaging(pupil,
        extended_source_asterism(gaussian); zero_padding=2)
    @test gaussian_prepared.components isa FixedSizeVector
    @test gaussian_prepared.products isa FixedSizeVector
    @test isconcretetype(eltype(gaussian_prepared.components))
    @test isconcretetype(eltype(gaussian_prepared.products))
    @test length(gaussian_prepared.components) == 25
    gaussian_output = form_direct_image!(gaussian_prepared)
    gaussian_explicit = zeros(eltype(gaussian_output.values),
        size(gaussian_output.values))
    for product in gaussian_prepared.products
        gaussian_explicit .+= product.values
    end
    @test gaussian_output.values ≈ gaussian_explicit
    @test sum(gaussian_output.values) ≈
        sum(pupil_photon_rate_map(tel, on_axis))
    @test prepared_direct_image_allocations(gaussian_prepared) == 0

    tiny_tel = Telescope(resolution=4, diameter=1.0,
        central_obstruction=0.0)
    tiny_source = Source(band=:custom, wavelength=wavelength_m,
        photon_irradiance=1.0)
    dense_model = GaussianDiskSourceModel(sigma_arcsec=0.1, n_side=11)
    dense_source = with_extended_source(tiny_source, dense_model)
    dense_prepared = prepare_direct_imaging(PupilFunction(tiny_tel),
        extended_source_asterism(dense_source);
        zero_padding=1)
    @test dense_prepared.components isa FixedSizeVector
    @test isconcretetype(eltype(dense_prepared.components))
    @test length(dense_prepared.components) == 121
    dense_output = form_direct_image!(dense_prepared)
    @test all(isfinite, dense_output.values)
    @test sum(dense_output.values) ≈
        sum(pupil_photon_rate_map(tiny_tel, tiny_source))
    @test prepared_direct_image_allocations(dense_prepared) == 0

    zero_source = Source(band=:custom, wavelength=wavelength_m,
        photon_irradiance=0.0)
    zero_off_axis = Source(band=:custom, wavelength=wavelength_m,
        photon_irradiance=0.0,
        separation_arcsec=one_pixel_arcsec, position_angle_deg=0.0)
    zero_asterism = prepare_direct_imaging(pupil,
        Asterism([zero_source, zero_off_axis]); zero_padding=2)
    @test all(iszero, form_direct_image!(zero_asterism).values)
    @test prepared_direct_image_allocations(zero_asterism) == 0

    spectral_source = with_spectrum(on_axis,
        SpectralBundle([0.7e-6, 0.9e-6], [0.4, 0.6]))
    spectral = prepare_direct_imaging(pupil, spectral_source;
        zero_padding=2)
    @test spectral.components isa FixedSizeVector
    @test isconcretetype(eltype(spectral.components))
    products = @inferred form_direct_image!(spectral)
    @test products isa OpticalProductBundle
    @test products.products isa FixedSizeVector
    @test isconcretetype(eltype(products.products))
    @test length(products) == 2
    @test products[1].metadata.sampling != products[2].metadata.sampling
    sum_values = similar(products[1].values)
    sum_output = IntensityMap(products[1].metadata, sum_values)
    @test_throws InvalidConfiguration prepare_incoherent_sum(sum_output,
        products[1], products[2])
    @test sum(sum(intensity_values(product)) for product in products) ≈
        sum(pupil_photon_rate_map(tel, on_axis))
    @test prepared_direct_image_allocations(spectral) == 0

    zero_spectral = prepare_direct_imaging(pupil,
        with_spectrum(zero_source,
            SpectralBundle([0.7e-6, 0.9e-6], [0.4, 0.6]));
        zero_padding=2)
    @test all(product -> all(iszero, product.values),
        form_direct_image!(zero_spectral))
    @test prepared_direct_image_allocations(zero_spectral) == 0

    float32_tel = Telescope(resolution=8, diameter=0.1f0,
        central_obstruction=0.0f0, T=Float32)
    representable_total = 2.0 * Float64(floatmax(Float32))
    high_flux = Source(band=:custom, wavelength=0.8e-6,
        photon_irradiance=representable_total)
    high_flux_spectral = with_spectrum(high_flux,
        SpectralBundle(Float32[0.7e-6, 0.9e-6], Float32[0.5, 0.5];
            T=Float32))
    high_flux_prepared = prepare_direct_imaging(PupilFunction(float32_tel),
        high_flux_spectral; zero_padding=1)
    high_flux_products = form_direct_image!(high_flux_prepared)
    @test all(product -> all(isfinite, intensity_values(product)),
        high_flux_products)

    unrepresentable_total = 4.0 * Float64(floatmax(Float32))
    excessive_flux = Source(band=:custom, wavelength=0.8e-6,
        photon_irradiance=unrepresentable_total)
    excessive_spectral = with_spectrum(excessive_flux,
        SpectralBundle(Float32[0.7e-6, 0.9e-6], Float32[0.5, 0.5];
            T=Float32))
    @test_throws InvalidConfiguration prepare_direct_imaging(
        PupilFunction(float32_tel), excessive_spectral; zero_padding=1)
    @test_throws InvalidConfiguration prepare_direct_imaging_batch(
        PupilFunction(float32_tel), excessive_spectral; zero_padding=1)

    leaf_excessive = Source(band=:custom, wavelength=0.8e-6,
        photon_irradiance=floatmax(Float64))
    @test_throws InvalidConfiguration prepare_direct_imaging(
        PupilFunction(float32_tel), leaf_excessive; zero_padding=1)
end

@testset "Direct-science detector fan-out" begin
    tel = Telescope(resolution=8, diameter=4.0, central_obstruction=0.0)
    src = Source(band=:custom, wavelength=0.8e-6,
        photon_irradiance=1.0)
    imaging = prepare_direct_imaging(PupilFunction(tel), src;
        zero_padding=1)
    rate_map = form_direct_image!(imaging)
    rate_before = copy(rate_map.values)

    short = Detector(exposure_duration=0.25, noise=NoiseNone(), qe=0.5,
        response_model=NullFrameResponse(), sensor=CMOSSensor())
    long = Detector(exposure_duration=1.5, noise=NoiseNone(), qe=0.5,
        response_model=NullFrameResponse())
    short_plan = prepare_detector_acquisition(short, rate_map)
    long_plan = prepare_detector_acquisition(long, rate_map)
    @test Detectors.detector_acquisition_input(short_plan).values ===
        rate_map.values
    @test Detectors.detector_acquisition_input(long_plan).values ===
        rate_map.values
    short_frame = copy(capture!(short_plan;
        rng=MersenneTwister(1)))
    long_frame = copy(capture!(long_plan;
        rng=MersenneTwister(2)))
    @test long_frame ≈ 6 .* short_frame
    @test rate_map.values == rate_before

    response_kernel = [0.0 0.125 0.0; 0.125 0.5 0.125; 0.0 0.125 0.0]
    skipper = Detector(exposure_duration=0.5, noise=NoiseReadout(0.05), qe=0.25,
        response_model=SampledFrameResponse(response_kernel),
        sensor=CCDSensor(sampling_mode=SkipperSampling(3)))
    skipper_plan = prepare_detector_acquisition(skipper, rate_map)
    @test Detectors.detector_acquisition_input(skipper_plan).values ===
        rate_map.values
    skipper_frame = capture!(skipper_plan;
        rng=MersenneTwister(4))
    @test all(isfinite, skipper_frame)
    @test skipper_frame !== short_frame
    @test readout_products(skipper) isa SkipperReadoutProducts
    @test rate_map.values == rate_before

    normalized_values = fill(2.0, 2, 2)
    normalized_metadata = OpticalPlaneMetadata(FocalPlane(),
        normalized_values; coordinate_domain=AngularCoordinates(),
        sampling=(0.1, 0.1),
        spectral=MonochromaticChannel(wavelength(src)),
        normalization=DimensionlessNormalization(),
        spatial_measure=CellIntegratedMeasure(),
        coherence=IncoherentIntensityAddition())
    normalized_map = IntensityMap(normalized_metadata, normalized_values)
    external = Detector(exposure_duration=0.5, noise=NoiseNone(), qe=0.25,
        response_model=NullFrameResponse())
    @test_throws InvalidConfiguration prepare_detector_acquisition(external,
        normalized_map)
    converted = prepare_detector_acquisition(external, normalized_map;
        normalized_to_photon_rate=40.0)
    @test capture!(converted;
        rng=MersenneTwister(3)) == fill(10.0, 2, 2)
end

function optical_quantity_allocations(pupil, λ, prepared)
    on_axis_strehl(pupil, λ)
    diffraction_limited_peak(prepared)
    return (@allocated(on_axis_strehl(pupil, λ)),
        @allocated(diffraction_limited_peak(prepared)))
end

@testset "Exact nominal-axis optical quantities" begin
    for T in (Float32, Float64), n in (7, 8), obstruction in (0, 0.4),
        apodized in (false, true)
        tel = Telescope(resolution=n, diameter=2, central_obstruction=obstruction, T=T)
        if apodized
            reflectivity = T[0.2 + 0.7 * (i + j) / (2n) for i in 1:n, j in 1:n]
            set_pupil_reflectivity!(tel, reflectivity)
        end
        pupil = PupilFunction(tel)
        λ = T(750e-9)
        source = Source(band=:custom, wavelength=λ, photon_irradiance=T(3), T=T)
        prepared = prepare_direct_imaging(pupil, source; zero_padding=1)
        image = form_direct_image!(prepared)
        original_image = copy(image.values)
        @test @inferred(on_axis_strehl(pupil, λ)) ≈ one(T)
        peak = @inferred diffraction_limited_peak(prepared)
        # Independent energy balance: irradiance × transmitting physical area.
        energy = T(3) * (T(2) / n)^2 * sum(abs2, pupil.amplitude)
        @test sum(image.values) ≈ energy rtol=5e-6
        @test peak ≈ energy * abs2(sum(pupil.amplitude)) /
            (length(image.values) * sum(abs2, pupil.amplitude)) rtol=5e-6
        if isodd(n)
            @test maximum(image.values) ≈ peak rtol=5e-6
        else
            # The optical axis lies between pixels under the even-grid ramp.
            @test maximum(image.values) < peak
        end
        @test on_axis_strehl(pupil, nextfloat(zero(T))) ≈ one(T)
        fill!(pupil.opd, λ / 3)
        @test on_axis_strehl(pupil, λ) ≈ one(T) rtol=5e-6
        # Two half-pupils at ±π/2 interfere with residual intensity set by
        # their amplitude imbalance, including asymmetric apodization.
        split = n ÷ 2
        left = sum(view(pupil.amplitude, 1:split, :))
        right = sum(view(pupil.amplitude, (split + 1):n, :))
        fill!(pupil.opd, λ / 4)
        view(pupil.opd, 1:split, :) .= -λ / 4
        @test on_axis_strehl(pupil, λ) ≈ ((left - right) / (left + right))^2 atol=1e-6
        @test diffraction_limited_peak(prepared) == peak
        @test image.values == original_image
        normalized_psf = similar(image.values)
        @. normalized_psf = image.values / peak
        @test image.values == original_image
        @test image.metadata.normalization isa PhotonRateNormalization
        @test optical_quantity_allocations(pupil, λ, prepared) == (0, 0)
        for invalid in (-λ, zero(T), T(Inf), T(NaN), big"1e1000", big"1e-1000")
            @test_throws InvalidConfiguration on_axis_strehl(pupil, invalid)
        end
        preformed = prepare_direct_imaging(source, prepared.field, image)
        @test !applicable(diffraction_limited_peak, preformed)
        fill!(pupil.amplitude, zero(T))
        @test_throws InvalidConfiguration on_axis_strehl(pupil, λ)
    end

    # A rectangular pupil's linear tilt has a geometric-series response. This
    # analytic Dirichlet ratio is independent of the implementation's phase sum.
    for n in (7, 8)
        tel = Telescope(resolution=n, diameter=2)
        set_pupil!(tel, trues(n, n))
        pupil = PupilFunction(tel)
        λ = 750e-9
        phase_step = 0.3
        pupil.opd .= [λ * phase_step * (i - (n + 1) / 2) / (2π)
            for i in 1:n, j in 1:n]
        expected = (sin(n * phase_step / 2) / (n * sin(phase_step / 2)))^2
        @test on_axis_strehl(pupil, λ) ≈ expected rtol=1e-12
        @test on_axis_strehl(pupil, λ) < 1
        pupil.opd .+= λ / 4
        @test on_axis_strehl(pupil, λ) ≈ expected rtol=1e-12
    end

    # Preserve the former REVOLT reference normalization for its binary pupil,
    # monochromatic physical flux and two-times-padded science grid.
    tel = Telescope(resolution=240, diameter=1.22,
        central_obstruction=0.20491803278688525, T=Float32)
    pupil = PupilFunction(tel)
    source = Source(band=:custom, wavelength=750e-9, photon_irradiance=1.0, T=Float32)
    prepared = prepare_direct_imaging(pupil, source; zero_padding=2)
    image = form_direct_image!(prepared)
    old_peak = sum(image.values) * abs2(sum(pupil.amplitude)) /
        (length(image.values) * sum(abs2, pupil.amplitude))
    @test diffraction_limited_peak(prepared) ≈ old_peak rtol=5e-6
    field_before = copy(prepared.field.values)
    pupil.opd .= [1f-8 * sin(Float32(i + 2j)) for i in 1:240, j in 1:240]
    @test diffraction_limited_peak(prepared) ≈ old_peak rtol=5e-6
    @test prepared.field.values == field_before
end
