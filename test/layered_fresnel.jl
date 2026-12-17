# Direct Fourier sums on a small periodic grid, independent of AOS propagation
# plans, FFT frequency ordering, screen extraction and centering code.
function drift_transfer_reference(n, sampling, wavelength, distance)
    bins = [k <= (n - 1) ÷ 2 ? k : k - n for k in 0:n-1]
    frequencies = bins ./ (n * sampling)
    return [cispi(-wavelength * distance * (fx^2 + fy^2))
        for fx in frequencies, fy in frequencies]
end

function drift_reference(field, sampling, wavelength, distance)
    n = size(field, 1)
    T = promote_type(Float64, real(eltype(field)))
    transform = [cispi(T(-2k * x) / n) for k in 0:n-1, x in 0:n-1]
    phase = drift_transfer_reference(n, T(sampling), T(wavelength), T(distance))
    spectrum = transform * field * transpose(transform)
    return adjoint(transform) * (spectrum .* phase) * conj(transform) / n^2
end

# Odd sampling avoids a receiver centering ramp. Unit photon rate per cell
# makes each expected field independent of the prepared source coefficients.
function atmospheric_spectrum_checks(storage)
    T = Float32
    n, dx, λ = 9, T(1 / 64), T(2.0^-20)
    target = Backends.compute_device(storage(zeros(T, 1)))
    backend = Backends.compute_device_backend(target)
    tel = Telescope(; resolution=n, diameter=n * dx, T, backend)
    pupil = PupilFunction(tel)
    source = Source(; band=:custom, wavelength=λ, photon_irradiance=inv(dx^2), T)
    spectrum = with_spectrum(source, SpectralBundle(T[λ, 1.5λ], T[0.25, 0.75]))
    phase(k, i, j) = k == 1 ? 0.13sinpi(2j/n) : 0.41cospi(6i/n)
    samples(k) = [phase(k, i, j) for i in 1:n, j in 1:n]
    fractions = T[0.25, 0.75]
    @testset "Atmospheric products ($layers, $model, height $height)" for
            layers in (MultiLayerAtmosphere, InfiniteMultiLayerAtmosphere),
            (model, height) in ((GeometricAtmosphericPropagation(; T), 256),
                (LayeredFresnelAtmosphericPropagation(; T), 0),
                (LayeredFresnelAtmosphericPropagation(; T), 256))
        atm = layers(tel; r0=0.2, reference_wavelength_m=λ, fractional_cn2=fractions,
            wind_speed=zeros(T, 2), wind_direction_deg=zeros(T, 2), altitude=T[0, height], T)
        rng = Backends._prepare_graph_rng(target, UInt64(21))
        epoch = advance_by!(atm, zero(T), rng)
        for (k, layer) in enumerate(atm.layers)
            screen = layers === MultiLayerAtmosphere ?
                layer.generator.state.phase_rad : layer.screen.state.phase_rad
            offset = (size(screen, 1) - n) ÷ 2
            copyto!(screen, T[phase(k, i-offset, j-offset) / sqrt(fractions[k])
                for i in axes(screen, 1), j in axes(screen, 2)])
        end
        function reference(ratio)
            incident = cis.(samples(2) ./ ratio)
            if model isa LayeredFresnelAtmosphericPropagation && height > 0
                incident = drift_reference(incident, dx, λ * ratio, height)
            end
            return Array(pupil.amplitude) .* incident .* cis.(samples(1) ./ ratio)
        end
        expected = reference(1.0)
        weighted = 0.25 .* abs2.(expected) .+ 0.75 .* abs2.(reference(1.5))
        mono = AtmosphericFieldPropagation(atm, pupil, source; model)
        multi = AtmosphericFieldPropagation(atm, pupil, spectrum; model)
        dest = ElectricField(pupil, source)
        fill!(dest.values, ComplexF32(NaN))
        @test propagate_atmosphere_field!(dest, mono, atm, epoch) === dest
        @test Array(dest.values) ≈ expected rtol=2e-5
        @test Array(atmospheric_intensity!(mono, atm, epoch)) ≈ abs2.(expected) rtol=2e-5
        out = fill!(similar(pupil.opd), T(NaN))
        @test atmospheric_intensity!(out, multi, atm, epoch) === out
        @test Array(out) ≈ weighted rtol=2e-5
        @test sum(Array(out)) ≈ sum(weighted) rtol=2e-5

        # Reject stale epochs before the first write to either destination.
        advance_by!(atm, T(0.001), rng)
        fill!(out, T(-1))
        fill!(dest.values, zero(ComplexF32))
        @test_throws AtmosphereEpochError atmospheric_intensity!(out, multi, atm, epoch)
        @test_throws AtmosphereEpochError propagate_atmosphere_field!(dest, mono, atm, epoch)
        @test all(==(-1), Array(out)) && all(iszero, Array(dest.values))
    end
end

function layered_fresnel_checks(storage)
    atmospheric_spectrum_checks(storage)
    target = Backends.compute_device(storage(zeros(Float32, 1)))
    backend = Backends.compute_device_backend(target)
    @testset "Layered Fresnel field ($T, $n samples, padding $padding)" for
            T in (Float32, Float64), (n, padding) in ((8, 1), (8, 2), (7, 2), (8, 5))
        dx = T(1 / 128)
        λ = T(2.0^-20)
        # At this distance odd harmonics acquire −i and even harmonics 1.
        z = T((n * dx)^2 / (2λ))
        tel = Telescope(; resolution=n, diameter=n * dx, central_obstruction=0.25, T, backend)
        pupil = PupilFunction(tel)
        # This local aberration must never travel through the atmosphere.
        copyto!(pupil.opd, T[λ * (i - j) / 16 for i in 1:n, j in 1:n])
        src = Source(; band=:custom, wavelength=λ, photon_irradiance=1, T)
        tol = T === Float32 ? 2e-5 : 3e-13
        m = padding * n
        offset = (m - n) ÷ 2
        phase(layer, i, j) = layer == 1 ? 0.12sinpi(2j/n) :
            layer == 2 ? 0.31cospi(2i/n) : 0.23cospi(2(i - j)/n)
        screen(layer, size, shift) =
            [phase(layer, i-shift, j-shift) for i in 0:size-1, j in 0:size-1]
        heights = T[0, z, 0.375z]
        fractions = T[0.25, 0.25, 0.5]
        expected = cis.(screen(2, m, offset))
        expected = drift_reference(expected, dx, λ, heights[2] - heights[3])
        expected .*= cis.(screen(3, m, offset))
        expected = drift_reference(expected, dx, λ, heights[3])
        expected .*= cis.(screen(1, m, offset))
        first_field = nothing
        for order in ([1, 2, 3], [3, 2, 1])
            atm = MultiLayerAtmosphere(tel; r0=0.2, reference_wavelength_m=λ,
                L0=25, fractional_cn2=fractions[order], wind_speed=zeros(T, 3),
                wind_direction_deg=zeros(T, 3), altitude=heights[order], T, backend)
            epoch = advance_by!(atm, zero(T), Backends._prepare_graph_rng(target, UInt64(21)))
            # The 5z/8 and 3z/8 drifts both exceed the limit at width 1.
            # Only the longer drift exceeds it at width 2, and neither does at 5.
            warning_count = padding == 1 ? 2 : padding == 2 ? 1 : 0
            warnings = ntuple(_ -> (:warn, r"Fresnel transfer phase"), warning_count)
            plan = @test_logs warnings... AtmosphericFieldPropagation(atm, pupil, src;
                model=LayeredFresnelAtmosphericPropagation(; T), zero_padding=padding)
            slice = only(plan.state.slices)
            @test isnothing(slice.phase_buffer)
            @test isnothing(slice.wave.phase_opd) == (storage !== Array)
            if padding <= 2
                # A half-width passband doubles the limit. Only the longer
                # unpadded drift still exceeds it. Test integer and fractional cutoffs.
                expected_logs = padding == 1 ? ((:warn, r"Fresnel transfer phase"),) : ()
                half = @test_logs expected_logs... AtmosphericFieldPropagation(
                    atm, pupil, src; model=LayeredFresnelAtmosphericPropagation(;
                        band_limit_factor=0.5, T), zero_padding=padding)
                transfers = only(half.state.slices).wave.transfers
                keep = [k <= m / 4 || k >= 3m / 4 for k in 0:(m - 1)]
                # Apply the actual operator, including any implicit coefficients.
                function coefficients(transfer)
                    buffer = fill!(similar(slice.wave.values), one(Complex{T}))
                    Optics._complex_hadamard!(Backends.execution_style(buffer), buffer, transfer)
                    return Array(buffer)
                end
                for k in 1:2
                    @test coefficients(transfers[k]) ==
                        coefficients(slice.wave.transfers[k]) .* (keep .* keep')
                end
            end
            # A flat wave must arrive undisturbed. Diffraction by the telescope
            # cannot occur before reception, even on the padded grid.
            for layer in atm.layers
                fill!(layer.generator.state.phase_rad, zero(T))
            end
            receiving = ElectricField(pupil, src; zero_padding=padding)
            fill_electric_field!(receiving, pupil, prepare_pupil_field(pupil, src, receiving))
            flat = Array(receiving.values)
            propagate() = Array(propagate_atmosphere_field!(plan, atm, epoch).values)
            @test propagate() ≈ flat rtol=tol
            set_phase(k) = copyto!(atm.layers[findfirst(==(k), order)].generator.state.phase_rad,
                T.(screen(k, 3n, n) ./ sqrt(fractions[k])))
            set_phase(2)
            if iseven(n)
                # Even periods preserve the parity of wrapped harmonics.
                # exp(i a cos θ) becomes cos(a cos θ) + sin(a cos θ).
                scintillation = 1 .+ sin.(2 .* screen(2, m, offset))
                @test abs2.(propagate()) ≈ abs2.(flat) .* scintillation rtol=tol
            end
            # A zero passband preserves only the mean complex phasor.
            dc = @test_logs AtmosphericFieldPropagation(atm, pupil, src;
                model=LayeredFresnelAtmosphericPropagation(; band_limit_factor=0, T),
                zero_padding=padding)
            dc_field = propagate_atmosphere_field!(dc, atm, epoch)
            @test Array(dc_field.values) ≈ flat .* mean(cis.(screen(2, m, offset))) rtol=tol
            set_phase(1)
            set_phase(3)
            actual = propagate()
            @test actual ≈ flat .* expected rtol=tol
            @test all(iszero, actual[iszero.(flat)])
            @test sum(abs2, Array(slice.wave.values)) ≈ m^2 rtol=tol
            if isnothing(first_field)
                first_field = actual
            else
                @test actual == first_field
            end
        end
    end
end

function bound_sensor_pupil_checks(storage)
    n = 16
    opd = storage(zeros(Float32, n, n))
    amplitude = similar(opd)
    target = Backends.compute_device(opd)
    options = (; resolution=n, telescope_diameter_m=2, source_wavelength_m=750e-9,
        source_photon_irradiance_m2_s=8, opd_schema="test.opd/1",
        amplitude_schema="test.amplitude/1", photon_rate_schema="test.rate/1", T=Float32)
    sh = shack_hartmann_rate_node(:sensor; options..., n_lenslets=2,
        n_pix_subap=4, pixel_scale_arcsec=0.15, detector_sampling=:fourier)
    pyramid = pyramid_rate_node(:sensor; options..., pupil_samples=8, modulation=0)
    @testset "$family live pupil" for (family, node) in ((:ShackHartmann, sh), (:Pyramid, pyramid))
        fill!(opd, 0)
        fill!(amplitude, 1)
        definition = algorithm_graph((node,);
            inputs=(graph_input(:opd, :sensor => :opd, opd),
                graph_input(:amplitude, :sensor => :amplitude, amplitude)),
            outputs=(graph_output(:rate, :sensor => :photon_rate),))
        graph = prepare_algorithm_graph(definition; target, execution=StreamGraphExecution())
        pupil = AlgorithmGraphs.prepared_graph_node(graph, Val(:sensor)).prepared.input
        @test pupil.opd === opd
        @test pupil.amplitude === amplitude
        step_graph!(graph)
        flat = Array(graph_output(graph, Val(:rate)))
        copyto!(opd, Float32[50e-9 * (i - j) for i in 1:n, j in 1:n])
        step_graph!(graph)
        tilted = Array(graph_output(graph, Val(:rate)))
        @test sum(tilted) > 0
        @test !isapprox(tilted, flat; rtol=1e-3)
        fill!(amplitude, 0.5f0)
        step_graph!(graph)
        @test Array(graph_output(graph, Val(:rate))) ≈ 0.25f0 .* tilted rtol=2f-5
    end
end

function layered_graph_checks(storage)
    bound_sensor_pupil_checks(storage)
    target = Backends.compute_device(storage(zeros(Float32, 1)))
    @testset "Layered pupil graph" for low_frequency_completion in (false, true)
        physical = (; resolution=16, telescope_diameter_m=1.22, central_obstruction_ratio=0.2,
            pupil_reflectivity=0.64)
        settings = (; physical..., r0=0.15, reference_wavelength_m=500e-9,
            fractional_cn2=(0.55, 0.20, 0.25), wind_speed=(10, 12, 15),
            wind_direction_deg=(0, 45, 90), altitude=(0, 4500, 10000),
            layer_ids=(:ground, :middle, :high), atmosphere_step=0.001, rng_seed=17,
            source_separation_arcsec=8, source_position_angle_deg=35, low_frequency_completion,
            atmosphere_opd_schema="test.opd/1")
        fresnel = (; propagation=:fresnel, source_wavelength_m=800e-9,
            amplitude_schema="test.amplitude/1")
        # Exercise the default guard and a grid wider than one native period.
        guard = low_frequency_completion ? (; padding=5) : (;)
        atmosphere = multilayer_atmosphere_opd_node(:sky; settings..., fresnel..., guard...)
        @test_throws AlgorithmGraphError multilayer_atmosphere_opd_node(:sky;
            settings..., propagation=:fresnel)
        @test_throws AlgorithmGraphError multilayer_atmosphere_opd_node(:sky;
            settings..., fresnel..., padding=0)
        @test_throws AlgorithmGraphError multilayer_atmosphere_opd_node(:sky;
            settings..., padding=2)
        sensor(λ; amplitude=fresnel.amplitude_schema) = shack_hartmann_rate_node(
            :sh; physical..., n_lenslets=2,
            n_pix_subap=4, pixel_scale_arcsec=0.15, detector_sampling=:fourier,
            opd_schema=settings.atmosphere_opd_schema, amplitude_schema=amplitude,
            source_wavelength_m=λ,
            source_photon_irradiance_m2_s=100, photon_rate_schema="test.rate/1")
        links = (link(:sky => :atmosphere_opd, :sh => :opd),
            link(:sky => :atmosphere_amplitude, :sh => :amplitude))
        build(sh, bindings=links; sky=atmosphere) = algorithm_graph((sky, sh); name=:layered,
            links=bindings,
            outputs=(graph_output(:opd, :sky => :atmosphere_opd),
                graph_output(:amplitude, :sky => :atmosphere_amplitude),
                graph_output(:rate, :sh => :photon_rate)))
        @test_throws AlgorithmGraphError prepare_algorithm_graph(build(sensor(750e-9)); target)
        @test_throws AlgorithmGraphError prepare_algorithm_graph(
            build(sensor(800e-9; amplitude=""), (first(links),)); target)
        definition = build(sensor(fresnel.source_wavelength_m))
        streamed = prepare_algorithm_graph(definition; target, execution=StreamGraphExecution())
        graphs = storage === Array ? (streamed,) : (streamed,
            prepare_algorithm_graph(definition; target, execution=CapturedGraphExecution()))
        if storage !== Array
            @test captured_graph_node_count(last(graphs)) == 2
        end
        reference = nothing
        for graph in graphs
            sky = AlgorithmGraphs.prepared_graph_node(graph, Val(:sky))
            @test isnothing(sky.layered.wave.phase_opd) == (storage !== Array)
            sh = AlgorithmGraphs.prepared_graph_node(graph, Val(:sh)).prepared
            @test sh.input.amplitude === graph_output(graph, Val(:amplitude))
            frames = map(1:3) do _
                step_graph!(graph)
                amp = Array(graph_output(graph, Val(:amplitude)))
                opd = Array(graph_output(graph, Val(:opd)))
                offset = low_frequency_completion ? 32 : 8
                crop = (offset + 1):(offset + 16)
                relative = Array(sky.layered.wave.values)[crop, crop]
                @test amp .* cispi.(2 .* opd ./ 800e-9) ≈
                    Array(sky.pupil.amplitude) .* relative rtol=1e-5
                rate = Array(graph_output(graph, Val(:rate)))
                @test all(isfinite, rate) && sum(rate) > 0
                rate
            end
            @test frames[1] != frames[2]
            if isnothing(reference)
                reference = frames
            else
                for (frame, expected) in zip(frames, reference)
                    @test frame ≈ expected rtol=1e-4
                end
            end
            reset_graph!(graph)
            @test all(iszero, Array(graph_output(graph, Val(:amplitude))))
            step_graph!(graph)
            @test Array(graph_output(graph, Val(:rate))) == frames[1]
        end
        # Each altitude has its own wind. Sampling the screen at half a
        # step must agree with propagation at the matching odd 1 ms epoch.
        mid = multilayer_atmosphere_opd_node(:sky; settings..., fresnel..., guard...,
            sample_at=:midpoint, atmosphere_step=0.002)
        execution = storage === Array ? StreamGraphExecution() : CapturedGraphExecution()
        candidate = prepare_algorithm_graph(build(sensor(fresnel.source_wavelength_m);
            sky=mid); target, execution)
        function field(graph)
            amplitude = Array(graph_output(graph, Val(:amplitude)))
            opd = Array(graph_output(graph, Val(:opd)))
            return amplitude .* cispi.(2 .* opd ./ fresnel.source_wavelength_m)
        end
        reset_graph!(streamed)
        for _ in 1:3
            step_graph!(streamed)
            step_graph!(candidate)
            @test field(candidate) ≈ field(streamed) rtol=1e-4
            step_graph!(streamed)
        end
    end
end
