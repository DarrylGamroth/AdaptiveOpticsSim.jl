# These 16 × 16 cases share a pupil, two wavelengths and an angular detector
# pitch. The two sensor references operate on complex photon amplitudes.
const REPLAY_IRRADIANCE = 6250.0  # photons m⁻² s⁻¹ across both channels
# Each lenslet pixel spans 1.25 Fourier bins at 800 nm on a 12-sample grid.
replay_pixel_scale_arcsec(dx) = 1.25 * 800e-9 / (12dx) * (648000 / π)
replay_pixel_width(λ) = 1.25 * 800e-9 / λ

function reference_aperture(n)
    x = (1:n) .- (n + 1) / 2
    return [i^2 + j^2 <= (n / 2)^2 for i in x, j in x]
end

# The ideal four-sided pyramid translates each quadrant by half a pupil.
# Evaluate the forward and inverse sums explicitly on a twice-padded grid.
function reference_pyramid(field)
    n = size(field, 1)
    m = 2n
    x = (1:m) .- (m + 1) / 2
    dft = [cispi(-2u * v / m) / sqrt(m) for u in x, v in x]
    mask = [cispi(-n * (abs(u) + abs(v)) / m) for u in x, v in x]
    padded = zeros(ComplexF64, m, m)
    center = (1:n) .+ div(n, 2)
    padded[center, center] .= field
    focal = dft * padded * transpose(dft)
    detector = adjoint(dft) * (mask .* focal) * conj(dft)
    # Two propagation samples per detector pixel on each axis.
    return [sum(abs2, @view detector[2i-1:2i, 2j-1:2j]) for i in 1:n, j in 1:n]
end

# Coordinates are the centers of N cells across D. A tilt of one λ/D
# introduces one wave across the full diameter, or 1/N wave per cell.
function reference_modulated_pyramid(pupil, x, radius, samples)
    image = zeros(size(pupil))
    for k in 0:samples-1
        θ = 2π * k / samples
        waves = radius .* (sin(θ) .* x .+ cos(θ) .* transpose(x))
        image .+= reference_pyramid(pupil .* cispi.(2 .* waves))
    end
    return image ./ samples
end

function check_pyramid_sensitivity(storage, T, radius)
    n, λ, probe = 16, 800e-9, 1 / 32
    samples = iszero(radius) ? 1 : 24
    node = pyramid_rate_node(:sensor; resolution=n, telescope_diameter_m=n,
        source_wavelength_m=λ, source_photon_irradiance_m2_s=1, pupil_samples=n ÷ 2,
        modulation=radius, modulation_points=samples, opd_schema="test.opd/1",
        photon_rate_schema="test.rate/1", T)
    input = storage(zeros(T, n, n))
    definition = algorithm_graph((node,);
        inputs=(graph_input(:opd, :sensor => :opd, input),),
        outputs=(graph_output(:rate, :sensor => :photon_rate),))
    target = Backends.compute_device(input)
    captured = storage !== Array
    execution = captured ? CapturedGraphExecution() : StreamGraphExecution()
    graph = prepare_algorithm_graph(definition; target, execution)
    @test captured_graph_node_count(graph) == Int(captured)
    x = ((1:n) .- (n + 1) / 2) ./ n
    aperture = reference_aperture(n)
    flux = count(aperture)
    tol = T === Float32 ? 2e-5 : 2e-12
    # Use equal and opposite optical path probes. Differencing the entire
    # image preserves the orientation and sign of the response in every face.
    @testset "Axis $axis" for axis in 1:2
        ramp = axis == 1 ? repeat(x, 1, n) : repeat(transpose(x), n, 1)
        pairs = map((-probe, probe)) do a
            waves = a .* ramp
            AlgorithmGraphs.copyto_graph_input!(graph, :opd, T.(λ .* waves))
            step_graph!(graph)
            measured = Float64.(Array(graph_output(graph, :rate)))
            expected = reference_modulated_pyramid(aperture .* cispi.(2 .* waves),
                x, radius, samples)
            @test sum(measured) ≈ flux rtol=tol
            @test norm(measured - expected) / norm(expected) < tol
            return (; measured, expected)
        end
        minus, plus = pairs
        response = (plus.measured - minus.measured) ./ (2probe * flux)
        reference = (plus.expected - minus.expected) ./ (2probe * flux)
        @test norm(response - reference) / norm(reference) < tol
    end
end

# The spectral bundle uses native-cell overlap. The graph uses the continuous
# Fourier integral of the same lenslet. Both detectors crop without rescaling.
function reference_lenslets(field, ratio; fourier)
    sub, pixels, pad = 4, 4, 12
    bins = (1:pad) .- (pad + 1) / 2
    dft = [cispi(-2u * v / pad) / sqrt(pad) for u in bins, v in 0:sub-1]
    edges = ((0:pixels) .- pixels / 2) .* ratio
    overlap = [max(0, min(edges[i+1], u + 0.5) - max(edges[i], u - 0.5))
        for i in 1:pixels, u in bins]
    mosaic = zeros(size(field))
    for i in 1:sub:size(field, 1), j in 1:sub:size(field, 2)
        rows, cols = i:i+sub-1, j:j+sub-1
        lenslet = field[rows, cols]
        mosaic[rows, cols] .= if fourier
            sh_integrated_spot(lenslet, pixels, pad, ratio, false)
        else
            spot = abs2.(dft * lenslet * transpose(dft))
            overlap * spot * transpose(overlap)
        end
    end
    return mosaic
end

function check_physical_rate(actual, expected, tol)
    rate = Array(actual)
    @test rate ≈ expected rtol=tol
    @test sum(Float64, rate) ≈ sum(expected) rtol=tol
end

function check_spectral_sensors(config, backend, T, tol)
    n = config["n"]
    dx = config["pitch_m"]
    tel = Telescope(; resolution=n, diameter=n * dx, central_obstruction=0, T, backend)
    pupil = PupilFunction(tel; T, backend)
    opd = [8e-9 * (i - 2j + 3sin(i + 2j)) for i in 1:n, j in 1:n]
    copyto!(pupil.opd, T.(opd))
    wavelengths, weights = config["wavelengths_m"], config["weights"]
    source = Source(; band=:custom, wavelength=800e-9, photon_irradiance=REPLAY_IRRADIANCE, T)
    spectral = with_spectrum(source, SpectralBundle(T.(wavelengths), T.(weights); T))
    sh = ShackHartmannWFS(tel; n_lenslets=4, n_pix_subap=4,
        diffraction_padding=3, pixel_scale_arcsec=replay_pixel_scale_arcsec(dx), T)
    pyramid = PyramidWFS(tel; pupil_samples=8, modulation=0, T)
    for (name, optics) in ((:sh, shack_hartmann_optics(sh, spectral)),
            (:pyramid, PyramidOpticalFrontEnd(pyramid, spectral)))
        rates = name === :sh ? photon_rate_map(sh, pupil, spectral) :
            photon_rate_map(optics, pupil)
        model = prepare_wfs_optics(optics, pupil, rates)
        form_wfs_optical_products!(rates, pupil, model)
        @test length(rates) == length(weights)
        @testset "$name at $λ m" for (k, λ) in enumerate(wavelengths)
            # Each channel carries its share of the photon rate exactly once.
            field = dx * sqrt(REPLAY_IRRADIANCE * weights[k]) .* reference_aperture(n) .*
                cispi.(2 .* opd ./ λ)
            expected = name === :sh ?
                reference_lenslets(field, replay_pixel_width(λ); fourier=false) :
                reference_pyramid(field)
            check_physical_rate(rates[k].values, expected, tol)
        end
    end
end

function physical_graph(c, λ, weight, T, target, execution)
    dx = c["pitch_m"]
    physical = (; resolution=c["n"], telescope_diameter_m=c["n"] * dx, T)
    wave = (; source_wavelength_m=λ, amplitude_schema="test.amplitude/1")
    sky = multilayer_atmosphere_opd_node(:sky; physical..., wave..., padding=1,
        propagation=:fresnel, r0=0.15, reference_wavelength_m=c["reference_m"],
        fractional_cn2=c["fraction"], wind_speed=c["speed_m_s"],
        wind_direction_deg=c["direction_deg"], altitude=c["altitude_m"],
        layer_ids=(:ground, :high, :middle), atmosphere_step=c["step_s"], rng_seed=17,
        source_separation_arcsec=c["separation_arcsec"], source_position_angle_deg=c["angle_deg"],
        atmosphere_opd_schema="test.opd/1")
    sensor = (; physical..., wave..., source_photon_irradiance_m2_s=REPLAY_IRRADIANCE * weight,
        opd_schema="test.opd/1", photon_rate_schema="test.rate/1")
    sh = shack_hartmann_rate_node(:sh; sensor..., n_lenslets=4, n_pix_subap=4,
        diffraction_padding=3, detector_sampling=:fourier,
        pixel_scale_arcsec=replay_pixel_scale_arcsec(dx))
    pyramid = pyramid_rate_node(:pyramid; sensor..., pupil_samples=8, modulation=0)
    definition = algorithm_graph((sky, sh, pyramid);
        links=(link(:sky => :atmosphere_opd, :sh => :opd),
            link(:sky => :atmosphere_amplitude, :sh => :amplitude),
            link(:sky => :atmosphere_opd, :pyramid => :opd),
            link(:sky => :atmosphere_amplitude, :pyramid => :amplitude)),
        outputs=(graph_output(:opd, :sky => :atmosphere_opd),
            graph_output(:amplitude, :sky => :atmosphere_amplitude),
            graph_output(:sh, :sh => :photon_rate),
            graph_output(:pyramid, :pyramid => :photon_rate)))
    return prepare_algorithm_graph(definition; target, execution)
end

# Only replace the initial phase. The graph advances its own wind offsets
# and computes the off-axis footprint, layer order and phase-to-OPD scale.
function install_reference_screens!(sky, n, T)
    screens = ((x, y) -> 20 + 0.8sin(0.43x + 0.11y),
        (x, y) -> 1.2cos(0.29x - 0.53y + 0.4),
        (x, y) -> 0.9sin(0.18x + 0.47y + 0.03x*y))
    for (layer, phase) in zip(sky.atmosphere.layers, screens)
        coords = -n:2n-1
        copyto!(layer.generator.state.phase_rad, T[phase(x, y) for x in coords, y in coords])
    end
    Backends.synchronize_backend!(Backends.execution_style(sky.pupil.opd))
end

function scintillation_index(field)
    intensity = abs2.(field)
    return var(intensity; corrected=false) / mean(intensity)^2
end

function check_layered_replay(c, λ, weight, T, target, captured, tol)
    execution = captured ? CapturedGraphExecution() : StreamGraphExecution()
    graph = physical_graph(c, λ, weight, T, target, execution)
    @test captured_graph_node_count(graph) == (captured ? 3 : 0)
    sky = AlgorithmGraphs.prepared_graph_node(graph, Val(:sky))
    n = c["n"]
    install_reference_screens!(sky, n, T)
    first_frame = nothing
    readouts() = map(key -> Array(graph_output(graph, key)), (:amplitude, :opd, :sh, :pyramid))
    for step in 1:2
        frame = only(f for f in c["frames"] if f["wavelength_m"] == λ && f["step"] == step)
        wave = complex.(hcat(frame["real"]...), hcat(frame["imag"]...))
        step_graph!(graph)
        amp, opd, sh, pyramid = readouts()
        step == 1 && (first_frame = (amp, opd, sh, pyramid))
        incident = Array(sky.layered.wave.values)
        @test incident ≈ wave rtol=tol
        @test sum(abs2, incident) ≈ n^2 rtol=tol
        @test scintillation_index(incident) ≈ scintillation_index(wave) rtol=tol
        aperture = reference_aperture(n)
        received = aperture .* wave
        # The ground piston puts every illuminated sample on branch +1.
        # An error of one wavelength is invisible in the complex field.
        @test opd ≈ aperture .* (λ .* (1 .+ angle.(wave) ./ (2π))) rtol=tol
        @test amp .* cispi.(2 .* opd ./ λ) ≈ received rtol=tol
        field = c["pitch_m"] * sqrt(REPLAY_IRRADIANCE * weight) .* received
        check_physical_rate(sh, reference_lenslets(field, replay_pixel_width(λ); fourier=true), tol)
        check_physical_rate(pyramid, reference_pyramid(field), tol)
    end
    reset_graph!(graph)
    install_reference_screens!(sky, n, T)
    step_graph!(graph)
    @test readouts() == first_frame
    if captured
        backend = Backends.compute_device_backend(target)
        @test optical_train_host_allocations(() -> step_graph!(graph), backend) == 0
    end
end

function test_physical_replay(storage)
    c = TOML.parsefile(joinpath(@__DIR__, "reference_propagation", "fields.toml"))["layered"]
    target = Backends.compute_device(storage(zeros(Float32, 1)))
    backend = Backends.compute_device_backend(target)
    @testset "Physical sensor replay ($T)" for T in (Float32, Float64)
        tol = T === Float32 ? 2e-5 : 2e-12
        @testset "Spectral bundle" check_spectral_sensors(c, backend, T, tol)
        @testset "Pyramid sensitivity at $radius λ/D" for radius in (0, 1.5, 3)
            check_pyramid_sensitivity(storage, T, radius)
        end
        @testset "Layered field at $λ m" for (λ, weight) in zip(c["wavelengths_m"], c["weights"])
            check_layered_replay(c, λ, weight, T, target, storage !== Array, tol)
        end
    end
end
