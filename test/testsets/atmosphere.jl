@testset "Atmosphere physical axes" begin
    atmosphere_axis_checks(CPUBackend(), Array, ScalarCPUStyle();
        kernel_style=KA_CPU_STYLE)
end

@testset "Native screen runs keep the original fractional coordinates" begin
    # A constant fractional shift is not exact across exponent boundaries.
    # Check the original coordinate at every pixel, including wraps and
    # a near-integer that rounds up partway through the row.
    for T in (Float32, Float64), n in (1, 11, 17, 21)
        m = 17
        screen = randn(MersenneTwister(51), T, m, m)
        out = fill(T(NaN), n, n)
        for sx in (T(14.3), T(-34.75), T(17), T(7.1), prevfloat(T(8)), T(2)^precision(T))
            sy = T(-1.625)
            expected = map(CartesianIndices(out)) do index
                i, j = Tuple(index)
                x, y = sx + T(i - 1), sy + T(j - 1)
                a, b = floor(Int, x), floor(Int, y)
                fx, fy = x - T(a), y - T(b)
                sample(k) = (1 - fx) * screen[mod1(a, m), mod1(k, m)] +
                    fx * screen[mod1(a + 1, m), mod1(k, m)]
                return (1 - fy) * sample(b) + fy * sample(b + 1)
            end
            fill!(out, T(NaN))
            Atmospheres._extract_shifted_screen!(ScalarCPUStyle(), out,
                screen, sx, sy, one(T), one(T), n, m)
            @test out == expected
            Atmospheres._accumulate_shifted_screen!(ScalarCPUStyle(), out,
                screen, sx, sy, one(T), T(-0.5), n, m)
            @test out == expected ./ 2
        end
    end
end

function rendered_atmosphere_opd(atm::AbstractTimedAtmosphere,
    tel::Telescope,
    src::Union{AdaptiveOpticsSim.Optics.AbstractSource,Nothing}=nothing)
    renderer = prepare_atmosphere_renderer(atm, tel, src)
    pupil = PupilFunction(tel)
    render_atmosphere!(pupil, renderer, atm, current_epoch(atm))
    return copy(pupil.opd)
end

function unmasked_atmosphere_opd(atm::AbstractTimedAtmosphere,
    tel::Telescope)
    renderer = prepare_atmosphere_renderer(atm, tel)
    output = similar(pupil_reflectivity(tel))
    AdaptiveOpticsSim.Atmospheres.accumulate_rendered_layers!(output, atm.layers,
        renderer.shift_x, renderer.shift_y, renderer.footprint_scale)
    return output
end

function sampled_phase_structure_function(
    phase_rad::AbstractMatrix,
    lag::Int,
)
    lag > 0 || throw(ArgumentError("lag must be positive"))
    lag < min(size(phase_rad)...) || throw(ArgumentError(
        "lag must be smaller than both phase-screen dimensions"))
    horizontal_left = @view phase_rad[:, 1:(end - lag)]
    horizontal_right = @view phase_rad[:, (1 + lag):end]
    vertical_top = @view phase_rad[1:(end - lag), :]
    vertical_bottom = @view phase_rad[(1 + lag):end, :]
    total = zero(eltype(phase_rad))
    @inbounds for index in eachindex(horizontal_left, horizontal_right)
        total += abs2(horizontal_right[index] - horizontal_left[index])
    end
    @inbounds for index in eachindex(vertical_top, vertical_bottom)
        total += abs2(vertical_bottom[index] - vertical_top[index])
    end
    return total / (length(horizontal_left) + length(vertical_top))
end

mutable struct MutableTimedAtmosphereTestDefinition <:
    AbstractTimedAtmosphereDefinition
end

@testset "Cold timed-atmosphere definitions" begin
    T = Float64
    target = HostComputeDevice()
    telescope = Telescope(
        resolution=4,
        diameter=T(4),
        central_obstruction=zero(T),
        T=T,
    )

    kolmogorov_definition = KolmogorovAtmosphereDefinition(
        r0=T(0.2),
        reference_wavelength_m=T(TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M),
        L0=T(25),
        T=T,
    )
    kolmogorov = prepare_timed_atmosphere(
        kolmogorov_definition, telescope, target)
    @test kolmogorov isa KolmogorovAtmosphere
    @test all(isconcretetype, fieldtypes(typeof(kolmogorov)))
    @test compute_device(kolmogorov.state.phase_rad) == target
    @test compute_device(kolmogorov.state.psd) == target
    @test compute_device(kolmogorov.state.spectrum) == target
    @test compute_device(kolmogorov.state.freqs) == target

    multilayer_definition = MultiLayerAtmosphereDefinition(
        r0=T(0.2),
        reference_wavelength_m=T(TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M),
        L0=T(25),
        fractional_cn2=T[0.7, 0.3],
        wind_speed=T[8, 3],
        wind_direction_deg=T[15, 120],
        altitude=T[0, 8_000],
        layer_ids=(:ground, :high),
        T=T,
    )
    copied_layers = copy(multilayer_definition.layers)
    copied_layers[1] = copied_layers[2]
    @test all(isconcretetype, fieldtypes(typeof(multilayer_definition)))
    @test all(isconcretetype,
        fieldtypes(typeof(multilayer_definition.layers)))
    @test multilayer_definition.layers[1].id == AtmosphereLayerID(:ground)
    @test_throws CanonicalIndexError multilayer_definition.layers[1] =
        multilayer_definition.layers[2]
    retained_layers = getfield(multilayer_definition.layers, :_storage)
    @test retained_layers isa Tuple
    @test_throws MethodError setindex!(
        retained_layers, retained_layers[2], 1)
    first = prepare_timed_atmosphere(
        multilayer_definition, telescope, target)
    second = prepare_timed_atmosphere(
        multilayer_definition, telescope, target)
    @test first !== second
    @test first.identity !== second.identity
    @test first.state !== second.state
    @test map(layer -> layer.params.altitude, first.layers) == T[0, 8_000]
    @test first.params.layer_ids == second.params.layer_ids
    @test all(layer ->
        compute_device(layer.generator.state.phase_rad) == target,
        first.layers)
    @test all(layer -> compute_device(
        pupil_mask(layer.generator_telescope)) == target, first.layers)
    advance_by!(first, T(0); rng=MersenneTwister(0x205))
    @test epoch_sequence(current_epoch(first)) == UInt64(1)
    @test_throws AtmosphereEpochError current_epoch(second)

    infinite_definition = InfiniteMultiLayerAtmosphereDefinition(
        r0=T(0.2),
        reference_wavelength_m=T(TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M),
        L0=T(25),
        fractional_cn2=T[1],
        wind_speed=T[0],
        wind_direction_deg=T[0],
        altitude=T[0],
        layer_ids=(:ground,),
        screen_resolution=5,
        stencil_size=7,
        T=T,
    )
    infinite = prepare_timed_atmosphere(
        infinite_definition, telescope, target)
    @test infinite isa InfiniteMultiLayerAtmosphere
    @test compute_device(infinite.layers[1].screen.state.phase_rad) == target
    @test compute_device(infinite.layers[1].screen.state.boundary_buffer) ==
        target

    @test_throws InvalidConfiguration MultiLayerAtmosphereDefinition(
        r0=T(0.2),
        reference_wavelength_m=T(TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M),
        fractional_cn2=T[1],
        wind_speed=T[0],
        wind_direction_deg=T[0],
        altitude=T[0],
        layer_ids=nothing,
        T=T,
    )
    @test_throws InvalidConfiguration MultiLayerAtmosphereDefinition(
        r0=T(0.2),
        reference_wavelength_m=T(TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M),
        fractional_cn2=T[0.5, 0.5],
        wind_speed=T[0, 0],
        wind_direction_deg=T[0, 0],
        altitude=T[0, 1],
        layer_ids=(:duplicate, :duplicate),
        T=T,
    )
    @test_throws InvalidConfiguration MultiLayerAtmosphereDefinition(
        r0=T(0.2),
        reference_wavelength_m=T(TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M),
        fractional_cn2=T[0.4, 0.4],
        wind_speed=T[0, 0],
        wind_direction_deg=T[0, 0],
        altitude=T[0, 1],
        layer_ids=(:ground, :high),
        T=T,
    )
    @test_throws InvalidConfiguration InfiniteMultiLayerAtmosphereDefinition(
        r0=T(0.2),
        reference_wavelength_m=T(TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M),
        fractional_cn2=T[1],
        wind_speed=T[0],
        wind_direction_deg=T[0],
        altitude=T[0],
        layer_ids=(:ground,),
        screen_resolution=true,
        T=T,
    )
    @test_throws InvalidConfiguration prepare_timed_atmosphere(
        MutableTimedAtmosphereTestDefinition(), telescope, target)
    wrong_target = AcceleratorComputeDevice(CUDABackend(), 0)
    wrong_target_error = try
        prepare_timed_atmosphere(
            multilayer_definition, telescope, wrong_target)
        nothing
    catch error
        error
    end
    @test wrong_target_error isa Backends.ComputeDeviceError
    @test wrong_target_error.operation == :prepare_timed_atmosphere
    @test wrong_target_error.reason == :wrong_device
    @test wrong_target_error.device == wrong_target
end

@testset "Explicit atmosphere epochs and prepared renderers" begin
    tel = Telescope(resolution=16, diameter=8.0, central_obstruction=0.0)
    onaxis = Source(band=:I, magnitude=0.0)
    offaxis = Source(band=:I, magnitude=0.0, separation_arcsec=5.0, position_angle_deg=30.0)
    lgs = LGSSource(separation_arcsec=5.0, position_angle_deg=30.0, altitude=90_000.0)
    atm = MultiLayerAtmosphere(tel;
        r0=0.2,
        reference_wavelength_m=TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M,
        fractional_cn2=[0.6, 0.4],
        wind_speed=[4.0, 2.0],
        wind_direction_deg=[0.0, 90.0],
        altitude=[0.0, 5000.0],
    )
    onaxis_renderer = prepare_atmosphere_renderer(atm, tel, onaxis)
    offaxis_renderer = prepare_atmosphere_renderer(atm, tel, offaxis)
    lgs_renderer = prepare_atmosphere_renderer(atm, tel, lgs)
    onaxis_output = PupilFunction(tel)
    offaxis_output = PupilFunction(tel)
    lgs_output = PupilFunction(tel)

    @test_throws AtmosphereEpochError current_epoch(atm)
    @test_throws InvalidConfiguration prepare_atmosphere_renderer(atm, tel,
        onaxis; T=Float32)
    @test_throws InvalidConfiguration AtmosphericFieldPropagation(atm,
        PupilFunction(tel), onaxis; T=Float32)
    @test !hasfield(typeof(atm.state), :opd)
    @test !hasfield(typeof(atm.state), :source_geometry)

    rng = MersenneTwister(101)
    epoch_zero = advance_by!(atm, 0.0; rng=rng)
    @test epoch_time(epoch_zero) == 0.0
    @test epoch_sequence(epoch_zero) == 1
    single = AtmosphereEpoch(epoch_zero.identity, 1.0f0, epoch_sequence(epoch_zero))
    double = AtmosphereEpoch(epoch_zero.identity, 1.0, epoch_sequence(epoch_zero))
    @test isequal(single, double)
    @test hash(single, UInt(7)) == hash(double, UInt(7))
    @test double in Set([single])
    @test all(layer -> iszero(layer.state.offset_x) &&
        iszero(layer.state.offset_y), atm.layers)

    rng_zero_reference = copy(rng)
    @test advance_by!(atm, 0.0; rng=rng) == epoch_zero
    @test rand(rng, UInt64) == rand(rng_zero_reference, UInt64)

    epoch_quarter = advance_to!(atm, 0.25; rng=rng)
    @test epoch_time(epoch_quarter) == 0.25
    @test epoch_sequence(epoch_quarter) == 2
    @test atm.layers[1].state.offset_x == 2.0
    @test atm.layers[1].state.offset_y == 0.0
    @test atm.layers[2].state.offset_x ≈ 0.0 atol=1e-15
    @test atm.layers[2].state.offset_y == 1.0

    epoch = advance_by!(atm, 0.5; rng=rng)
    @test epoch_time(epoch) == 0.75
    @test atm.layers[1].state.offset_x == 6.0
    @test atm.layers[2].state.offset_y == 3.0
    offsets_before_error = [(layer.state.offset_x, layer.state.offset_y)
        for layer in atm.layers]
    @test_throws AtmosphereTimeError advance_to!(atm, 0.5; rng=rng)
    @test offsets_before_error == [(layer.state.offset_x, layer.state.offset_y)
        for layer in atm.layers]

    render_atmosphere!(offaxis_output, offaxis_renderer, atm, epoch)
    render_atmosphere!(onaxis_output, onaxis_renderer, atm, epoch)
    render_atmosphere!(lgs_output, lgs_renderer, atm, epoch)
    offaxis_reference = copy(offaxis_output.opd)
    onaxis_reference = copy(onaxis_output.opd)
    lgs_reference = copy(lgs_output.opd)
    render_atmosphere!(lgs_output, lgs_renderer, atm, epoch)
    render_atmosphere!(onaxis_output, onaxis_renderer, atm, epoch)
    render_atmosphere!(offaxis_output, offaxis_renderer, atm, epoch)
    @test onaxis_output.opd == onaxis_reference
    @test offaxis_output.opd == offaxis_reference
    @test lgs_output.opd == lgs_reference
    @test onaxis_output.opd != offaxis_output.opd
    @test lgs_output.opd != offaxis_output.opd

    rng_after_advance = copy(rng)
    render_atmosphere!(onaxis_output, onaxis_renderer, atm, epoch)
    @test rand(rng, UInt64) == rand(rng_after_advance, UInt64)

    fill!(onaxis_output.opd, 17.0)
    @test_throws AtmosphereEpochError render_atmosphere!(onaxis_output,
        onaxis_renderer, atm, epoch_quarter)
    @test all(==(17.0), onaxis_output.opd)

    other = MultiLayerAtmosphere(tel;
        r0=0.2,
        reference_wavelength_m=TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M,
        fractional_cn2=[0.6, 0.4],
        wind_speed=[4.0, 2.0],
        wind_direction_deg=[0.0, 90.0],
        altitude=[0.0, 5000.0],
    )
    other_epoch = advance_to!(other, 0.75; rng=MersenneTwister(102))
    @test_throws AtmosphereEpochError render_atmosphere!(onaxis_output,
        onaxis_renderer, other, other_epoch)
    @test all(==(17.0), onaxis_output.opd)

    render_atmosphere!(onaxis_output, onaxis_renderer, atm, epoch)
    if coverage_instrumented()
        @test_skip "allocation assertions are disabled under coverage instrumentation"
    else
        @test @allocated(render_atmosphere!(onaxis_output,
            onaxis_renderer, atm, epoch)) == 0
    end

    field_pupil = PupilFunction(tel)
    field_renderer = AtmosphericFieldPropagation(atm, field_pupil, offaxis)
    field = propagate_atmosphere_field!(field_renderer, atm, epoch)
    @test field.metadata == field_renderer.state.slices[1].field.metadata
    if coverage_instrumented()
        @test_skip "allocation assertions are disabled under coverage instrumentation"
    else
        @test @allocated(propagate_atmosphere_field!(field_renderer,
            atm, epoch)) == 0
    end

    profile = SodiumLayerProfile([80_000.0, 90_000.0, 100_000.0],
        [0.2, 0.6, 0.2])
    profile_source = LGSSource(sodium_layer_profile=profile)
    profile_renderer = prepare_atmosphere_renderer(atm, tel, profile_source)
    frozen_profile = copy(
        profile_renderer.source.params.sodium_layer_profile)
    profile.relative_weights .= 1.0
    @test profile_renderer.source.params.sodium_layer_profile ==
        frozen_profile
    profile_source.params.sodium_layer_profile.relative_weights .= 1.0
    @test profile_renderer.source.params.sodium_layer_profile ==
        frozen_profile

    image = [0.0 1.0 0.0; 1.0 2.0 1.0; 0.0 1.0 0.0]
    extended = with_extended_source(onaxis,
        SampledImageSourceModel(image; pixel_scale_arcsec=0.2))
    prepared_extended = prepare_atmosphere_renderers(atm, tel, extended)
    @test_throws InvalidConfiguration prepare_atmosphere_renderer(atm, tel,
        extended)
    @test_throws InvalidConfiguration prepare_atmosphere_renderer(atm, tel,
        Asterism([onaxis, offaxis]))
    prepared_coordinates = map(renderer ->
        coordinates_xy_arcsec(renderer.source),
        direction_renderers(prepared_extended))
    image .= 0.0
    extended.model.offsets_xy_arcsec[1] = (99.0, 99.0)
    @test length(direction_renderers(prepared_extended)) == 5
    @test map(renderer -> coordinates_xy_arcsec(renderer.source),
        direction_renderers(prepared_extended)) == prepared_coordinates

    wavelengths = [700e-9, 900e-9]
    weights = [0.4, 0.6]
    spectral = with_spectrum(onaxis,
        SpectralBundle(wavelengths, weights))
    spectral_renderer = AtmosphericFieldPropagation(atm, field_pupil,
        spectral)
    wavelengths .= 1.0
    weights .= 0.0
    spectral.bundle.samples[1] = SpectralSample(2.0, 1.0)
    spectral_intensity = atmospheric_intensity!(spectral_renderer, atm,
        epoch)
    spectral_reference = copy(spectral_intensity)
    @test atmospheric_intensity!(spectral_renderer, atm, epoch) ==
        spectral_reference
end

test_atmosphere_stream(CPUBackend())

@testset "Atmosphere propagation" begin
    tel = Telescope(resolution=32, diameter=8.0, central_obstruction=0.0)
    atm = KolmogorovAtmosphere(tel;
        r0=0.2,
        reference_wavelength_m=TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M,
        L0=25.0,
    )
    advance_by!(atm, TEST_ATMOSPHERE_STEP; rng=MersenneTwister(1))
    pupil = PupilFunction(tel)
    renderer = prepare_atmosphere_renderer(atm, tel)
    render_atmosphere!(pupil, renderer, atm, current_epoch(atm))
    @test size(atm.state.phase_rad) == (32, 32)
    @test sum(abs, pupil.opd) > 0

    delta = tel.params.diameter / tel.params.resolution
    ensure_psd!(atm, delta)
    psd_snapshot = copy(atm.state.psd)
    ensure_psd!(atm, delta)
    @test psd_snapshot == atm.state.psd

    atm = KolmogorovAtmosphere(tel;
        r0=0.1,
        reference_wavelength_m=TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M,
        L0=25.0,
    )
    ensure_psd!(atm, delta)
    @test psd_snapshot != atm.state.psd
end

@testset "Atmosphere physical normalization" begin
    r0 = 0.2
    L0 = 25.0
    frequencies = [0.0, 0.1, 1.0]
    expected_spectrum = @. 0.023 * r0^(-5 / 3) *
        (frequencies^2 + L0^(-2))^(-11 / 6)
    @test phase_spectrum(frequencies, r0, L0) ≈ expected_spectrum

    telescope = Telescope(
        resolution=32,
        diameter=8.0,
        central_obstruction=0.0,
    )
    atmosphere_500nm = KolmogorovAtmosphere(
        telescope;
        r0,
        reference_wavelength_m=500e-9,
        L0,
    )
    atmosphere_1000nm = KolmogorovAtmosphere(
        telescope;
        r0,
        reference_wavelength_m=1000e-9,
        L0,
    )
    epoch_500nm = advance_by!(
        atmosphere_500nm, 0.0; rng=MersenneTwister(0x500))
    epoch_1000nm = advance_by!(
        atmosphere_1000nm, 0.0; rng=MersenneTwister(0x500))
    @test atmosphere_500nm.state.phase_rad ==
        atmosphere_1000nm.state.phase_rad

    renderer_500nm = prepare_atmosphere_renderer(
        atmosphere_500nm, telescope)
    renderer_1000nm = prepare_atmosphere_renderer(
        atmosphere_1000nm, telescope)
    pupil_500nm = PupilFunction(telescope)
    pupil_1000nm = PupilFunction(telescope)
    render_atmosphere!(
        pupil_500nm, renderer_500nm, atmosphere_500nm, epoch_500nm)
    render_atmosphere!(
        pupil_1000nm, renderer_1000nm, atmosphere_1000nm, epoch_1000nm)
    expected_opd = atmosphere_500nm.state.phase_rad .*
        renderer_500nm.pupil .* (500e-9 / (2pi))
    @test pupil_500nm.opd ≈ expected_opd
    @test pupil_1000nm.opd ≈ 2 .* pupil_500nm.opd

    @test_throws UndefKeywordError KolmogorovAtmosphere(telescope; r0)
    @test_throws InvalidConfiguration KolmogorovAtmosphere(
        telescope; r0, reference_wavelength_m=0.0)

    structure_resolution = 128
    structure_diameter_m = 8.0
    structure_r0_m = 0.2
    structure_lag = 2
    structure_telescope = Telescope(
        resolution=structure_resolution,
        diameter=structure_diameter_m,
        central_obstruction=0.0,
    )
    structure_atmosphere = KolmogorovAtmosphere(
        structure_telescope;
        r0=structure_r0_m,
        reference_wavelength_m=500e-9,
        L0=1000.0,
    )
    structure_workspace = PhaseStatsWorkspace(
        structure_resolution; T=Float64)
    measured_structure = 0.0
    sample_count = 12
    sampling_m = structure_diameter_m / structure_resolution
    for seed in 1:sample_count
        phase_rad = ft_sh_phase_screen(
            structure_atmosphere,
            structure_resolution,
            sampling_m;
            rng=MersenneTwister(seed),
            ws=structure_workspace,
            subharmonics=true,
            profile=ScientificProfile(),
        )
        measured_structure += sampled_phase_structure_function(
            phase_rad, structure_lag)
    end
    measured_structure /= sample_count
    separation_m = structure_lag * sampling_m
    kolmogorov_structure = 6.88 *
        (separation_m / structure_r0_m)^(5 / 3)
    @test 0.75 < measured_structure / kolmogorov_structure < 1.30
end

@testset "Finite von Kármán phase-screen modal power" begin
    resolution = 12
    diameter_m = 3.0
    r0 = 0.22
    L0 = 5.0
    telescope = Telescope(; resolution, diameter=diameter_m)
    atmosphere = KolmogorovAtmosphere(telescope; r0, L0,
        reference_wavelength_m=TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M)
    modes = ((1, 0), (2, -3), (resolution ÷ 2, 0))
    waves = map(modes) do (kx, ky)
        [cispi(2 * (kx * i + ky * j) / resolution)
         for i in 0:(resolution - 1), j in 0:(resolution - 1)]
    end

    # Project the regenerated screens directly onto the sampled harmonics.
    # The mean-square Fourier coefficient is the PSD integrated over one bin.
    sample_count = 512
    rng = Xoshiro(0x8734)
    power = zeros(length(modes))
    relative_piston = 0.0
    for _ in 1:sample_count
        advance_by!(atmosphere, TEST_ATMOSPHERE_STEP; rng)
        phase_rad = atmosphere.state.phase_rad
        for k in eachindex(modes)
            power[k] += abs2(dot(waves[k], phase_rad) / length(phase_rad))
        end
        relative_piston = max(relative_piston,
            abs(mean(phase_rad)) / maximum(abs, phase_rad))
    end
    @test relative_piston <= 64eps(Float64)

    frequency_spacing = inv(diameter_m)
    for (k, (kx, ky)) in pairs(modes)
        frequency_sq = (kx^2 + ky^2) * frequency_spacing^2
        expected_power = 0.023 * r0^(-5 / 3) *
            (frequency_sq + L0^(-2))^(-11 / 6) * frequency_spacing^2
        # Ordinary coefficients have two Gaussian components. The Nyquist
        # coefficient is real, so its squared value has twice the variance.
        degrees_of_freedom = kx == resolution ÷ 2 ? 1 : 2
        relative_limit = 6 * sqrt(2 / (degrees_of_freedom * sample_count))
        @test power[k] / sample_count ≈ expected_power rtol=relative_limit
    end
end

@testset "Infinite atmosphere boundary math" begin
    tel = Telescope(resolution=32, diameter=8.0, central_obstruction=0.0)
    @test AdaptiveOpticsSim.Atmospheres.default_infinite_screen_resolution(tel.params.resolution) == 3 * tel.params.resolution
    @test AdaptiveOpticsSim.Atmospheres.default_infinite_stencil_size(tel.params.resolution) >= 257

    stencil = AdaptiveOpticsSim.Atmospheres.infinite_boundary_stencil(4, 0.25;
        stencil_size=9,
        orientation=:column,
        side=:positive,
        tail_stride=4,
        T=Float64,
    )
    @test size(stencil.boundary_coords) == (9, 2)
    @test size(stencil.stencil_positions, 2) == 2
    @test all(stencil.boundary_coords[:, 1] .== 0)

    row_stencil = AdaptiveOpticsSim.Atmospheres.infinite_boundary_stencil(4, 0.25;
        stencil_size=9,
        orientation=:row,
        side=:negative,
        tail_stride=4,
        T=Float64,
    )
    @test all(row_stencil.boundary_coords[:, 2] .== 10)

    op = AdaptiveOpticsSim.Atmospheres.boundary_injection_operator(stencil, 0.2, 25.0)
    @test size(op.predictor, 1) == size(stencil.boundary_coords, 1)
    @test size(op.predictor, 2) == size(stencil.stencil_coords, 1)
    @test size(op.residual_factor, 1) == size(stencil.boundary_coords, 1)
    @test isfinite(op.condition_ratio)
    @test op.condition_ratio > 0
    @test isapprox(op.residual_covariance, op.residual_factor * transpose(op.residual_factor); rtol=1e-10, atol=1e-10)

    rng = MersenneTwister(12)
    stencil_data = randn(rng, size(op.predictor, 2))
    nsamp = 4000
    samples = Matrix{Float64}(undef, size(op.predictor, 1), nsamp)
    expected_mean = op.predictor * stencil_data
    for i in 1:nsamp
        samples[:, i] = AdaptiveOpticsSim.Atmospheres.sample_boundary_line(op, stencil_data, rng)
    end
    empirical_mean = vec(mean(samples; dims=2))
    centered = samples .- empirical_mean
    empirical_cov = centered * transpose(centered) / (nsamp - 1)
    @test isapprox(empirical_mean, expected_mean; rtol=0.08, atol=0.08)
    @test isapprox(empirical_cov, op.residual_covariance; rtol=0.12, atol=0.12)

    screen = InfinitePhaseScreen(tel;
        r0=0.2,
        reference_wavelength_m=TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M,
        L0=25.0,
        screen_resolution=33,
        stencil_size=35,
    )
    @test size(screen.state.phase_rad) == (35, 35)
    @test size(screen.state.extract_phase_rad) == (32, 32)
    @test size(screen.state.column_positive.operator.predictor, 1) == 35
    @test size(screen.state.row_negative.operator.predictor, 1) == 35

    atm = InfiniteMultiLayerAtmosphere(tel;
        r0=0.2,
        reference_wavelength_m=TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M,
        L0=25.0,
        fractional_cn2=[1.0],
        wind_speed=[0.0],
        wind_direction_deg=[0.0],
        altitude=[0.0],
        screen_resolution=33,
        stencil_size=35,
    )
    @test length(atm.layers) == 1
    epoch = advance_by!(atm, TEST_ATMOSPHERE_STEP; rng=MersenneTwister(1))
    rendered = rendered_atmosphere_opd(atm, tel)
    pupil = PupilFunction(tel)
    renderer = prepare_atmosphere_renderer(atm, tel)
    render_atmosphere!(pupil, renderer, atm, epoch)
    @test size(atm.layers[1].screen.state.phase_rad) == (35, 35)
    @test atm.layers[1].screen.state.initialized
    @test atm.layers[1].state.integer_shift_x == 0
    @test atm.layers[1].state.integer_shift_y == 0
    @test epoch == current_epoch(atm)
    @test size(rendered) == (32, 32)
    @test pupil.opd == rendered

    @test_throws InvalidConfiguration AdaptiveOpticsSim.Atmospheres.infinite_boundary_stencil(4, 0.25;
        stencil_size=8,
        orientation=:column,
        side=:positive,
    )
    @test_throws NumericalConditionError AdaptiveOpticsSim.Atmospheres.boundary_injection_operator(stencil, 0.2, 25.0; conditioning_tol=1.0)
end

@testset "Infinite atmosphere stepping regressions" begin
    tel = Telescope(resolution=16, diameter=8.0, central_obstruction=0.0)

    normalized_correlation(a::AbstractMatrix, b::AbstractMatrix) =
        dot(vec(a), vec(b)) / sqrt(dot(vec(a), vec(a)) * dot(vec(b), vec(b)))

    stationary = InfiniteMultiLayerAtmosphere(tel;
        r0=0.2,
        reference_wavelength_m=TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M,
        L0=25.0,
        fractional_cn2=[1.0],
        wind_speed=[0.0],
        wind_direction_deg=[0.0],
        altitude=[0.0],
        screen_resolution=33,
        stencil_size=35,
    )
    advance_by!(stationary, TEST_ATMOSPHERE_STEP; rng=MersenneTwister(4))
    stationary_snapshot = rendered_atmosphere_opd(stationary, tel)
    advance_by!(stationary, TEST_ATMOSPHERE_STEP; rng=MersenneTwister(5))
    @test rendered_atmosphere_opd(stationary, tel) == stationary_snapshot
    @test stationary.layers[1].state.integer_shift_x == 0
    @test stationary.layers[1].state.integer_shift_y == 0

    small_step = InfiniteMultiLayerAtmosphere(tel;
        r0=0.2,
        reference_wavelength_m=TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M,
        L0=25.0,
        fractional_cn2=[1.0],
        wind_speed=[50.0],
        wind_direction_deg=[0.0],
        altitude=[0.0],
        screen_resolution=33,
        stencil_size=35,
    )
    rng = MersenneTwister(6)
    advance_by!(small_step, TEST_ATMOSPHERE_STEP; rng=rng)
    opd_1 = rendered_atmosphere_opd(small_step, tel)
    advance_by!(small_step, TEST_ATMOSPHERE_STEP; rng=rng)
    opd_2 = rendered_atmosphere_opd(small_step, tel)
    corr = normalized_correlation(opd_1, opd_2)
    @test corr > 0.95
    @test small_step.layers[1].state.integer_shift_x == 0

    row_step = InfiniteMultiLayerAtmosphere(tel;
        r0=0.2,
        reference_wavelength_m=TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M,
        L0=25.0,
        fractional_cn2=[1.0],
        wind_speed=[500.0],
        wind_direction_deg=[90.0],
        altitude=[0.0],
        screen_resolution=33,
        stencil_size=35,
    )
    advance_by!(row_step, TEST_ATMOSPHERE_STEP; rng=MersenneTwister(7))
    @test row_step.layers[1].state.integer_shift_y == 1
    @test row_step.layers[1].state.integer_shift_x == 0

    diagonal_speed = 250.0 * sqrt(2)
    diagonal_step = InfiniteMultiLayerAtmosphere(tel;
        r0=0.2,
        reference_wavelength_m=TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M,
        L0=25.0,
        fractional_cn2=[1.0],
        wind_speed=[diagonal_speed],
        wind_direction_deg=[45.0],
        altitude=[0.0],
        screen_resolution=33,
        stencil_size=35,
    )
    diagonal_rng = MersenneTwister(71)
    advance_by!(diagonal_step, TEST_ATMOSPHERE_STEP; rng=diagonal_rng)
    advance_by!(diagonal_step, TEST_ATMOSPHERE_STEP; rng=diagonal_rng)
    @test diagonal_step.layers[1].state.integer_shift_x == 1
    @test diagonal_step.layers[1].state.integer_shift_y == 1
    @test abs(diagonal_step.layers[1].state.offset_x) < 1e-10
    @test abs(diagonal_step.layers[1].state.offset_y) < 1e-10

    function infinite_trace(; seed::Integer=73, steps::Int=10)
        tel_local = Telescope(resolution=16, diameter=8.0, central_obstruction=0.0)
        src_local = Source(band=:I, magnitude=0.0, separation_arcsec=15.0, position_angle_deg=30.0)
        atm = InfiniteMultiLayerAtmosphere(tel_local;
            r0=0.2,
            reference_wavelength_m=TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M,
            L0=25.0,
            fractional_cn2=[0.7, 0.3],
            wind_speed=[6.0, 3.0],
            wind_direction_deg=[0.0, 120.0],
            altitude=[0.0, 5000.0],
            screen_resolution=33,
            stencil_size=35,
        )
        rng = MersenneTwister(seed)
        pupil = PupilFunction(tel_local)
        renderer = prepare_atmosphere_renderer(atm, tel_local, src_local)
        opd_trace = Matrix{Float64}[]
        for _ in 1:steps
            advance_by!(atm, TEST_ATMOSPHERE_STEP; rng=rng)
            render_atmosphere!(pupil, renderer, atm, current_epoch(atm))
            push!(opd_trace, copy(Array(pupil.opd)))
        end
        return (;
            opd_trace,
            phase_rad=copy(Array(atm.layers[1].screen.state.phase_rad)),
        )
    end

    trace_a = infinite_trace()
    trace_b = infinite_trace()
    @test trace_a.opd_trace == trace_b.opd_trace
    @test trace_a.phase_rad == trace_b.phase_rad

    function trajectory_std_windows(; seed::Integer=79, steps::Int=24)
        tel_local = Telescope(resolution=16, diameter=8.0, central_obstruction=0.0)
        atm = InfiniteMultiLayerAtmosphere(tel_local;
            r0=0.2,
            reference_wavelength_m=TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M,
            L0=25.0,
            fractional_cn2=[0.5, 0.5],
            wind_speed=[10.0, 6.0],
            wind_direction_deg=[0.0, 90.0],
            altitude=[0.0, 5000.0],
            screen_resolution=33,
            stencil_size=35,
        )
        rng = MersenneTwister(seed)
        stds = Float64[]
        for _ in 1:steps
            advance_by!(atm, TEST_ATMOSPHERE_STEP; rng=rng)
            push!(stds, std(vec(Array(rendered_atmosphere_opd(atm,
                tel_local)))))
        end
        midpoint = steps ÷ 2
        return mean(@view(stds[1:midpoint])), mean(@view(stds[midpoint + 1:end]))
    end

    early_std, late_std = trajectory_std_windows()
    @test isapprox(late_std, early_std; rtol=0.2)

    wind_speed_px = tel.params.diameter / tel.params.resolution / TEST_ATMOSPHERE_STEP
    finite = MultiLayerAtmosphere(tel;
        r0=0.2,
        reference_wavelength_m=TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M,
        L0=25.0,
        fractional_cn2=[1.0],
        wind_speed=[wind_speed_px],
        wind_direction_deg=[0.0],
        altitude=[0.0],
    )
    infinite = InfiniteMultiLayerAtmosphere(tel;
        r0=0.2,
        reference_wavelength_m=TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M,
        L0=25.0,
        fractional_cn2=[1.0],
        wind_speed=[wind_speed_px],
        wind_direction_deg=[0.0],
        altitude=[0.0],
        screen_resolution=33,
        stencil_size=35,
    )
    finite_rng = MersenneTwister(8)
    infinite_rng = MersenneTwister(8)
    advance_by!(finite, TEST_ATMOSPHERE_STEP; rng=finite_rng)
    advance_by!(infinite, TEST_ATMOSPHERE_STEP; rng=infinite_rng)
    finite_snapshot = rendered_atmosphere_opd(finite, tel)
    infinite_snapshot = rendered_atmosphere_opd(infinite, tel)
    period = AdaptiveOpticsSim.Atmospheres.moving_layer_screen_resolution(tel.params.resolution)
    for _ in 1:period
        advance_by!(finite, TEST_ATMOSPHERE_STEP; rng=finite_rng)
        advance_by!(infinite, TEST_ATMOSPHERE_STEP; rng=infinite_rng)
    end
    @test rendered_atmosphere_opd(finite, tel) == finite_snapshot
    @test !isapprox(rendered_atmosphere_opd(infinite, tel),
        infinite_snapshot; rtol=1e-8, atol=1e-8)
    for _ in 1:(2 * period)
        advance_by!(finite, TEST_ATMOSPHERE_STEP; rng=finite_rng)
        advance_by!(infinite, TEST_ATMOSPHERE_STEP; rng=infinite_rng)
    end
    @test rendered_atmosphere_opd(finite, tel) == finite_snapshot
    @test normalized_correlation(rendered_atmosphere_opd(infinite, tel),
        infinite_snapshot) < 0.9
end

@testset "Source-aware atmosphere extraction" begin
    tel = Telescope(resolution=16, diameter=8.0, central_obstruction=0.0)
    onaxis = Source(band=:I, magnitude=0.0, separation_arcsec=0.0, position_angle_deg=0.0)
    offaxis = Source(band=:I, magnitude=0.0, separation_arcsec=100.0, position_angle_deg=0.0)
    lgs = LGSSource(magnitude=0.0, separation_arcsec=100.0, position_angle_deg=0.0, altitude=10_000.0)

    shift_x_ngs, shift_y_ngs, footprint_ngs = AdaptiveOpticsSim.Atmospheres.layer_source_geometry(offaxis, 5000.0, tel, Float64)
    shift_x_lgs, shift_y_lgs, footprint_lgs = AdaptiveOpticsSim.Atmospheres.layer_source_geometry(lgs, 5000.0, tel, Float64)
    @test shift_x_ngs ≈ shift_x_lgs
    @test shift_y_ngs ≈ shift_y_lgs
    @test shift_y_ngs ≈ 0.0
    @test footprint_ngs == 1.0
    @test footprint_lgs ≈ 0.5

    function fill_x_ramp!(screen::AbstractMatrix)
        @inbounds for j in axes(screen, 2), i in axes(screen, 1)
            screen[i, j] = i
        end
        return screen
    end

    function offaxis_shift_regression(constructor; seed::Integer=41, kwargs...)
        atm = constructor(tel;
            r0=0.2,
            reference_wavelength_m=TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M,
            L0=25.0,
            fractional_cn2=[1.0],
            wind_speed=[0.0],
            wind_direction_deg=[0.0],
            altitude=[5000.0],
            kwargs...,
        )
        advance_by!(atm, TEST_ATMOSPHERE_STEP; rng=MersenneTwister(seed))
        if atm isa MultiLayerAtmosphere
            fill_x_ramp!(atm.layers[1].generator.state.phase_rad)
            atm.layers[1].state.offset_x = 0.0
            atm.layers[1].state.offset_y = 0.0
        else
            fill_x_ramp!(atm.layers[1].screen.state.phase_rad)
            atm.layers[1].state.offset_x = 0.0
            atm.layers[1].state.offset_y = 0.0
        end
        onaxis_pupil = PupilFunction(tel)
        offaxis_pupil = PupilFunction(tel)
        lgs_pupil = PupilFunction(tel)
        epoch = current_epoch(atm)
        render_atmosphere!(onaxis_pupil,
            prepare_atmosphere_renderer(atm, tel, onaxis), atm, epoch)
        render_atmosphere!(offaxis_pupil,
            prepare_atmosphere_renderer(atm, tel, offaxis), atm, epoch)
        render_atmosphere!(lgs_pupil,
            prepare_atmosphere_renderer(atm, tel, lgs), atm, epoch)
        onaxis_opd = copy(onaxis_pupil.opd)
        offaxis_opd = copy(offaxis_pupil.opd)
        lgs_opd = copy(lgs_pupil.opd)
        return (; onaxis_opd, offaxis_opd, lgs_opd)
    end

    finite_offaxis = offaxis_shift_regression(MultiLayerAtmosphere)
    infinite_offaxis = offaxis_shift_regression(InfiniteMultiLayerAtmosphere; screen_resolution=33, stencil_size=35)
    @test mean(finite_offaxis.offaxis_opd) > mean(finite_offaxis.onaxis_opd)
    @test mean(infinite_offaxis.offaxis_opd) > mean(infinite_offaxis.onaxis_opd)
    @test std(vec(finite_offaxis.lgs_opd)) < std(vec(finite_offaxis.offaxis_opd))
    @test std(vec(infinite_offaxis.lgs_opd)) < std(vec(infinite_offaxis.offaxis_opd))

    function path_local_renderer_regression(constructor; kwargs...)
        atm = constructor(tel;
            r0=0.2,
            reference_wavelength_m=TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M,
            L0=25.0,
            fractional_cn2=[0.7, 0.3],
            wind_speed=[6.0, 3.0],
            wind_direction_deg=[0.0, 120.0],
            altitude=[0.0, 5000.0],
            kwargs...,
        )
        rng = MersenneTwister(52)
        onaxis_renderer = prepare_atmosphere_renderer(atm, tel, onaxis)
        offaxis_renderer = prepare_atmosphere_renderer(atm, tel, offaxis)
        onaxis_output = PupilFunction(tel)
        offaxis_output = PupilFunction(tel)
        epoch = advance_by!(atm, TEST_ATMOSPHERE_STEP; rng=rng)
        render_atmosphere!(offaxis_output, offaxis_renderer, atm, epoch)
        render_atmosphere!(onaxis_output, onaxis_renderer, atm, epoch)
        reordered_onaxis = copy(onaxis_output.opd)
        reordered_offaxis = copy(offaxis_output.opd)
        render_atmosphere!(onaxis_output, onaxis_renderer, atm, epoch)
        render_atmosphere!(offaxis_output, offaxis_renderer, atm, epoch)
        @test onaxis_output.opd == reordered_onaxis
        @test offaxis_output.opd == reordered_offaxis
        @test onaxis_output.opd != offaxis_output.opd
        return atm
    end

    path_local_renderer_regression(MultiLayerAtmosphere)
    path_local_renderer_regression(InfiniteMultiLayerAtmosphere;
        screen_resolution=33, stencil_size=35)

    function ensemble_std(constructor, fractions; nsamp::Int=12, kwargs...)
        acc = 0.0
        for s in 1:nsamp
            atm = constructor(tel;
                r0=0.2,
                reference_wavelength_m=
                    TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M,
                L0=25.0,
                fractional_cn2=fractions,
                wind_speed=fill(0.0, length(fractions)),
                wind_direction_deg=fill(0.0, length(fractions)),
                altitude=fill(0.0, length(fractions)),
                kwargs...,
            )
            advance_by!(atm, TEST_ATMOSPHERE_STEP; rng=MersenneTwister(s))
            acc += std(vec(rendered_atmosphere_opd(atm, tel)))
        end
        return acc / nsamp
    end

    finite_single_std = ensemble_std(MultiLayerAtmosphere, [1.0])
    infinite_single_std = ensemble_std(InfiniteMultiLayerAtmosphere, [1.0]; screen_resolution=33, stencil_size=35)
    infinite_equal_std = ensemble_std(InfiniteMultiLayerAtmosphere, [0.5, 0.5]; screen_resolution=33, stencil_size=35)
    infinite_uneven_std = ensemble_std(InfiniteMultiLayerAtmosphere, [0.8, 0.2]; screen_resolution=33, stencil_size=35)
    @test isapprox(infinite_single_std, finite_single_std; rtol=0.2)
    @test isapprox(infinite_equal_std, infinite_single_std; rtol=0.2)
    @test isapprox(infinite_uneven_std, infinite_single_std; rtol=0.2)
end

@testset "Sub-harmonic phase screens" begin
    tel = Telescope(resolution=32, diameter=8.0, central_obstruction=0.0)
    atm = KolmogorovAtmosphere(tel;
        r0=0.2,
        reference_wavelength_m=TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M,
        L0=25.0,
    )
    delta = tel.params.diameter / tel.params.resolution
    rng = MersenneTwister(11)
    ws = PhaseStatsWorkspace(32; T=Float64)
    phs_base = ft_sh_phase_screen(atm, 32, delta; rng=rng, ws=ws, subharmonics=false)
    rng = MersenneTwister(11)
    phs_sh = ft_sh_phase_screen(atm, 32, delta; rng=rng, ws=ws, subharmonics=true,
        mode=FidelitySubharmonics())
    @test sum(abs.(phs_sh .- phs_base)) > 0
    @test AdaptiveOpticsSim.Atmospheres.resolve_subharmonic_levels(25.0, 8.0) == 4
    @test AdaptiveOpticsSim.Atmospheres.resolve_subharmonic_levels(200.0, 8.0) > 4

    atm_large = KolmogorovAtmosphere(tel;
        r0=0.2,
        reference_wavelength_m=TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M,
        L0=200.0,
    )
    rng = MersenneTwister(11)
    phs_default = ft_sh_phase_screen(atm_large, 32, delta; rng=rng, ws=ws,
        subharmonics=true, mode=FidelitySubharmonics())
    rng = MersenneTwister(11)
    phs_legacy = ft_sh_phase_screen(atm_large, 32, delta; rng=rng, ws=ws,
        subharmonics=true, mode=FastSubharmonics())
    @test sum(abs.(phs_default .- phs_legacy)) > 0

    metrics_25_none = subharmonic_metrics(atm, tel.params.diameter; subharmonics=false)
    metrics_25_legacy = subharmonic_metrics(atm, tel.params.diameter;
        subharmonics=true, mode=FastSubharmonics())
    metrics_25_default = subharmonic_metrics(atm, tel.params.diameter;
        subharmonics=true, mode=FidelitySubharmonics())
    @test metrics_25_none.tiptilt < metrics_25_legacy.tiptilt < metrics_25_default.tiptilt
    @test metrics_25_none.structure < metrics_25_legacy.structure < metrics_25_default.structure

    metrics_200_none = subharmonic_metrics(atm_large, tel.params.diameter; subharmonics=false)
    metrics_200_legacy = subharmonic_metrics(atm_large, tel.params.diameter;
        subharmonics=true, mode=FastSubharmonics())
    metrics_200_default = subharmonic_metrics(atm_large, tel.params.diameter;
        subharmonics=true, mode=FidelitySubharmonics())
@test metrics_200_none.tiptilt < metrics_200_legacy.tiptilt < metrics_200_default.tiptilt
@test metrics_200_none.structure < metrics_200_legacy.structure < metrics_200_default.structure
end

@testset "Fidelity profiles" begin
    @test default_fidelity_profile() isa ScientificProfile
    @test default_subharmonic_mode(ScientificProfile()) isa FidelitySubharmonics
    @test default_subharmonic_mode(FastProfile()) isa FastSubharmonics

    tel = Telescope(resolution=16, diameter=8.0, central_obstruction=0.0)
    atm = KolmogorovAtmosphere(tel;
        r0=0.15,
        reference_wavelength_m=TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M,
        L0=200.0,
    )
    scientific = ft_sh_phase_screen(atm, 16, 0.1; rng=MersenneTwister(3), profile=ScientificProfile())
    fast = ft_sh_phase_screen(atm, 16, 0.1; rng=MersenneTwister(3), profile=FastProfile())
    @test !all(scientific .== fast)

end

@testset "Multi-layer atmosphere" begin
    tel = Telescope(resolution=16, diameter=8.0, central_obstruction=0.0)
    delta = tel.params.diameter / tel.params.resolution
    one_pixel_speed = delta / TEST_ATMOSPHERE_STEP
    quarter_pixel_speed = 0.25 * one_pixel_speed

    atm = MultiLayerAtmosphere(tel;
        r0=0.2,
        reference_wavelength_m=TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M,
        L0=25.0,
        fractional_cn2=[1.0],
        wind_speed=[one_pixel_speed],
        wind_direction_deg=[0.0],
        altitude=[0.0],
    )
    advance_by!(atm, TEST_ATMOSPHERE_STEP; rng=MersenneTwister(3))
    first = unmasked_atmosphere_opd(atm, tel)
    advance_by!(atm, TEST_ATMOSPHERE_STEP; rng=MersenneTwister(3))
    second = unmasked_atmosphere_opd(atm, tel)
    pupil = PupilFunction(tel)
    renderer = prepare_atmosphere_renderer(atm, tel)
    render_atmosphere!(pupil, renderer, atm, current_epoch(atm))
    @test size(second) == (16, 16)
    @test sum(abs, pupil.opd) > 0
    @test second[2:end, :] ≈ first[1:end-1, :]

    stationary = MultiLayerAtmosphere(tel;
        r0=0.2,
        reference_wavelength_m=TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M,
        L0=25.0,
        fractional_cn2=[1.0],
        wind_speed=[0.0],
        wind_direction_deg=[0.0],
        altitude=[0.0],
    )
    advance_by!(stationary, TEST_ATMOSPHERE_STEP; rng=MersenneTwister(4))
    static_first = rendered_atmosphere_opd(stationary, tel)
    advance_by!(stationary, TEST_ATMOSPHERE_STEP; rng=MersenneTwister(4))
    @test rendered_atmosphere_opd(stationary, tel) ≈ static_first

    subpixel = MultiLayerAtmosphere(tel;
        r0=0.2,
        reference_wavelength_m=TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M,
        L0=25.0,
        fractional_cn2=[1.0],
        wind_speed=[quarter_pixel_speed],
        wind_direction_deg=[0.0],
        altitude=[0.0],
    )
    advance_by!(subpixel, TEST_ATMOSPHERE_STEP; rng=MersenneTwister(5))
    subpixel_first = unmasked_atmosphere_opd(subpixel, tel)
    for _ in 1:4
        advance_by!(subpixel, TEST_ATMOSPHERE_STEP; rng=MersenneTwister(5))
    end
    @test unmasked_atmosphere_opd(subpixel, tel)[2:end, :] ≈
        subpixel_first[1:end-1, :]

    function ensemble_std(fractions; nsamp::Int=16)
        acc = 0.0
        for s in 1:nsamp
            atm_local = MultiLayerAtmosphere(tel;
                r0=0.2,
                reference_wavelength_m=
                    TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M,
                L0=25.0,
                fractional_cn2=fractions,
                wind_speed=fill(0.0, length(fractions)),
                wind_direction_deg=fill(0.0, length(fractions)),
                altitude=fill(0.0, length(fractions)),
            )
            advance_by!(atm_local, TEST_ATMOSPHERE_STEP; rng=MersenneTwister(s))
            acc += std(vec(rendered_atmosphere_opd(atm_local, tel)))
        end
        return acc / nsamp
    end

    single_std = ensemble_std([1.0])
    equal_std = ensemble_std([0.5, 0.5])
    uneven_std = ensemble_std([0.8, 0.2])
    @test isapprox(equal_std, single_std; rtol=0.15)
    @test isapprox(uneven_std, single_std; rtol=0.15)

    replay_a = moving_atmosphere_trace(
        seed=11,
        steps=5,
        resolution=16,
        fractional_cn2=[0.7, 0.3],
        wind_speed=[one_pixel_speed, quarter_pixel_speed],
        wind_direction_deg=[0.0, 90.0],
        altitude=[0.0, 5000.0],
    )
    replay_b = moving_atmosphere_trace(
        seed=11,
        steps=5,
        resolution=16,
        fractional_cn2=[0.7, 0.3],
        wind_speed=[one_pixel_speed, quarter_pixel_speed],
        wind_direction_deg=[0.0, 90.0],
        altitude=[0.0, 5000.0],
    )
    replay_c = moving_atmosphere_trace(
        seed=12,
        steps=5,
        resolution=16,
        fractional_cn2=[0.7, 0.3],
        wind_speed=[one_pixel_speed, quarter_pixel_speed],
        wind_direction_deg=[0.0, 90.0],
        altitude=[0.0, 5000.0],
    )
    @test replay_a == replay_b
    @test any(!=(0.0), abs.(replay_a[1] .- replay_c[1]))
end

@testset "Moving-atmosphere regressions" begin
    rates_a = moving_wfs_rate_trace(seed=21, steps=4)
    rates_b = moving_wfs_rate_trace(seed=21, steps=4)
    rates_c = moving_wfs_rate_trace(seed=22, steps=4)
    @test rates_a == rates_b
    @test any(norm(rates_a[i + 1] - rates_a[i]) > 0 for i in 1:length(rates_a)-1)
    @test any(norm(rates_a[i] - rates_c[i]) > 0 for i in eachindex(rates_a))

end

@testset "Finite moving-screen low-frequency completion" begin
    n = 20
    diameter = 8.0
    tel = Telescope(resolution=n, diameter=diameter)
    params = (; r0=0.2, L0=25.0, reference_wavelength_m=500e-9,
        fractional_cn2=[0.7, 0.3], wind_speed=[1.0, 1.0],
        wind_direction_deg=[0.0, 180.0], altitude=[0.0, 4000.0])
    native = MultiLayerAtmosphere(tel; params...)
    completed = MultiLayerAtmosphere(tel; params..., low_frequency_completion=true)
    advance_by!(native, 0; rng=MersenneTwister(198))
    rng = MersenneTwister(198)
    advance_by!(completed, 0; rng)

    native_period = 3diameter
    coarse_period = 27native_period
    screens = map(completed.layers) do layer
        return layer.low_frequency.state.phase_rad
    end
    for (base, layer) in zip(native.layers, completed.layers)
        base_state = base.generator.state
        native_state = layer.generator.state
        @test base_state.noise_re == native_state.noise_re
        @test base_state.noise_im == native_state.noise_im
        # The native grid keeps its original PSD outside the refined cells.
        expected_psd = copy(base_state.psd)
        native_n = size(expected_psd, 1)
        for j in 1:native_n, i in 1:native_n
            if min(i - 1, native_n - i + 1) <= 6 && min(j - 1, native_n - j + 1) <= 6
                expected_psd[i, j] = 0
            end
        end
        @test native_state.psd == expected_psd
        low = layer.low_frequency
        psd = low.state.psd
        @test size(psd) == (1296, 1296)
        @test size(psd, 1) * low.params.sampling_m ≈ coarse_period
        @test psd[1, 1] == 0
        @test count(!iszero, psd) == (27 * 13)^2 - 1
        @test psd[2, 1] ≈ 0.023 * params.r0^(-5 / 3) *
            (inv(coarse_period)^2 + inv(params.L0)^2)^(-11 / 6)
        @test psd[176, 1] > 0 && psd[1, 176] > 0
        @test iszero(psd[177, 1]) && iszero(psd[1, 177])
    end

    initial_native = rendered_atmosphere_opd(native, tel)
    initial_completed = rendered_atmosphere_opd(completed, tel)
    rng_snapshot = copy(rng)
    Atmospheres.initialize_atmosphere!(completed, rng)
    @test rng == rng_snapshot
    # Wind moves exactly one native period along each layer's x axis.
    advance_by!(native, native_period; rng=MersenneTwister(198))
    advance_by!(completed, native_period; rng)
    repeated_native = rendered_atmosphere_opd(native, tel)
    @test repeated_native ≈ initial_native
    @test norm(rendered_atmosphere_opd(completed, tel) - initial_completed) > 1e-8
    advance_by!(completed, coarse_period - native_period; rng)
    @test rendered_atmosphere_opd(completed, tel) ≈ initial_completed atol=1e-18
    @test rng == rng_snapshot

    # Reset redraws the original two bands with the same seed and bindings.
    snapshots = map(copy, screens)
    Atmospheres._reset_multilayer_atmosphere!(completed, MersenneTwister(198))
    @test all(screens[i] == snapshots[i] for i in eachindex(screens))
    @test rendered_atmosphere_opd(completed, tel) == initial_completed

    # An off-axis finite-height source exercises the coarse cone footprint.
    src = LGSSource(magnitude=0.0, separation_arcsec=12.0,
        position_angle_deg=38.0, altitude=80_000.0)
    advance_by!(completed, 0.37; rng)
    expected = rendered_atmosphere_opd(completed, tel, src)
    output = zeros(n, n, 1)
    prepared = prepare_atmosphere_direction_batch(completed, tel, [src], output)
    render_atmosphere_directions!(prepared, completed, current_epoch(completed))
    @test output[:, :, 1] == expected
    Atmospheres._render_atmosphere_direction_batch!(KA_CPU_STYLE, prepared, completed)
    @test output[:, :, 1] ≈ expected atol=1e-18

    # Replay carries identical native-pixel displacement for both grids, then
    # converts it before wrapping at each screen's own period.
    renderer = prepare_atmosphere_renderer(completed, tel, src)
    replay = Atmospheres._prepare_moving_screen_replay(completed, renderer, 0.001)
    plan = replay.plan
    state = replay.state
    workspace = replay.workspace
    state.offset_x .= (3n * 1.5, 3n * 1.5, -3n * 1.5, -3n * 1.5)
    Backends.launch_kernel!(KA_CPU_STYLE, Atmospheres.advance_moving_screen_replay_kernel!,
        state.offset_x, state.offset_y, workspace.start_x, workspace.start_y,
        plan.offset_increment_x, plan.offset_increment_y, plan.base_start_x, plan.base_start_y,
        plan.screen_period, plan.sampling_ratio, 4; ndrange=4)
    @test state.offset_x[1:2:end] == state.offset_x[2:2:end]
    @test plan.sampling_ratio ≈ [1, 48 / (3n), 1, 48 / (3n)]
    @test workspace.start_x ≈ 1 .+ mod.(
        plan.base_start_x .- state.offset_x .* plan.sampling_ratio .- 1, plan.screen_period)

    # A physical cutoff above coarse Nyquist is valid on the native grid and
    # applies to every occupied mode on the coarse grid.
    rejection = SpatialAORejection(control_cutoff_cycles_per_m=1.1, residual_amplitude=0.25)
    filter = Atmospheres._prepare_spatial_ao_rejection(rejection, completed)
    Atmospheres._apply_spatial_ao_rejection!(filter)
    @test all(screens[i] ≈ 0.25 .* snapshots[i] for i in eachindex(screens))
end
