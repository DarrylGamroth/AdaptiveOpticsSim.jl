module VectorVortexAndFiber

using AdaptiveOpticsSim.Optics
using AdaptiveOpticsSim.AlgorithmGraphs
using AdaptiveOpticsSim.Atmospheres: SpatialAORejection

# A clear 1 m aperture sampled on a 1.5 m computational plane.
function sampled_pupil(n, wavelength_m)
    pitch = 1.5 / n
    x = [(index - (n + 1) / 2) * pitch for index in 1:n]
    shifts = ((1:8) .- 4.5) .* (pitch / 8)
    aperture = [sum(abs2(a + u) + abs2(b + v) < 0.25
            for u in shifts, v in shifts) / 64 for a in x, b in x]
    values = ComplexF64.(aperture ./ sqrt(sum(abs2, aperture)))
    metadata = OpticalPlaneMetadata(PupilPlane(), values; coordinate_domain=MetricCoordinates(),
        sampling=(pitch, pitch), spectral=MonochromaticChannel(wavelength_m),
        normalization=DimensionlessNormalization(), spatial_measure=CellIntegratedMeasure(),
        coherence=CoherentFieldCombination())
    return ElectricField(metadata, values), x
end

function vector_vortex_lyot(n, wavelength_m)
    pupil, x = sampled_pupil(n, wavelength_m)
    input = polarize!(JonesField(pupil), pupil, JonesVector(inv(sqrt(2)), im / sqrt(2)))
    nf = 3n
    dtheta = wavelength_m / (nf * plane_metadata(pupil).sampling[1])
    forward = Optics.MatrixFourierPropagation(pupil,
        Optics.MatrixFourierPlan(pupil; dimensions=(nf, nf), sampling=(dtheta, dtheta)))
    retardance = pi * 700e-9 / wavelength_m
    vortex = prototype -> vector_vortex(prototype, 2; retardance_rad=retardance)
    stop = ComplexF64[a^2 + b^2 < 0.44^2 for a in x, b in x]
    off_diagonal = zeros(ComplexF64, size(stop))
    stop_element = JonesMap(plane_metadata(pupil), stop, off_diagonal, off_diagonal, stop)
    model = prepare_vector_propagation(input, forward, vortex, forward', stop_element)
    lyot = propagate!(model)
    ex, ey = field_values(lyot)
    reference = sum(abs2, stop .* field_values(pupil))
    leak = sum(abs2, ex - im * ey) / (2reference)
    converted = sum(abs2, ex + im * ey) / (2reference)
    return (; leak, converted, lyot)
end

function fiber_characterization(wavelength_m; n=96, focal_length_m=1.0)
    pupil, x = sampled_pupil(n, wavelength_m)
    dtheta = wavelength_m / 8
    forward = Optics.MatrixFourierPropagation(pupil,
        Optics.MatrixFourierPlan(pupil; dimensions=(96, 96), sampling=(dtheta, dtheta)))
    focus = ElectricField(pupil, forward)
    fiber = GaussianFiberMode(0.72 * wavelength_m * focal_length_m)
    injection = prepare_fiber_coupling(focus, fiber; focal_length_m)
    nullers = map((1, 2)) do charge
        prepare_vortex_fiber_nulling(pupil, forward, fiber, charge; focal_length_m)
    end
    return (; pupil, x, forward, focus, injection, nullers)
end

function fiber_step!(experiment, unaberrated, direction_rad, opd)
    values, x = field_values(experiment.pupil), experiment.x
    k = 2pi / plane_metadata(experiment.pupil).spectral.wavelength_m
    for j in eachindex(x), i in eachindex(x)
        values[i, j] = unaberrated[i, j] * cis(k * (opd[i, j] + direction_rad * x[i]))
    end
    propagate!(experiment.focus, experiment.pupil, experiment.forward)
    direct = abs2(only(modal_amplitudes(couple!(experiment.injection))))
    vortex = map(nuller -> abs2(only(modal_amplitudes(couple!(nuller)))), experiment.nullers)
    return (direct, vortex...)
end

# Use the same instantaneous OPD in a second, scalar science arm. Compare
# with the quiet PSF through the same Lyot stop and angular pixels.
function lyot_camera(experiment, λ)
    pupil, x = experiment.pupil, experiment.x
    pitch = λ/8
    relay = Optics.MatrixFourierPlan(pupil; dimensions=(97,97), sampling=(pitch,pitch))
    stop = [a^2 + b^2 < 0.44^2 for a in x, b in x]
    mask = Optics.LyotCoronagraphPlan(relay, CircularOcculter(2λ);
        lyot_stop=stop, supersampling=8)
    camera = prepare_optical_train(pupil,mask,relay)
    image = ElectricField(pupil,camera)
    reference = prepare_optical_train(pupil,Optics.SampledTransmissionPlan(pupil,stop),relay)
    peak = maximum(abs2,field_values(propagate!(image,pupil,reference)))
    annulus = [CartesianIndex(i,j) for i in 1:97 for j in 1:97 if 3 ≤ hypot(i-49,j-49)/8 < 5]
    return function ()
        propagate!(image,pupil,camera)
        return sum(i -> abs2(field_values(image)[i]),annulus)/(length(annulus)*peak)
    end
end

function residual_graph(n, residual)
    rejection = SpatialAORejection(control_cutoff_cycles_per_m=8, residual_amplitude=residual)
    node = spatial_ao_residual_node(:residual; resolution=n, telescope_diameter_m=1.5,
        r0=0.16, reference_wavelength_m=500e-9, fractional_cn2=(0.7, 0.3),
        wind_speed=(5.0, 9.0), wind_direction_deg=(0.0, 90.0),
        altitude=(0.0, 2500.0), layer_ids=(:ground, :high),
        atmosphere_step=0.001, rng_seed=17, T=Float64, rejection,
        residual_opd_schema="tutorial.fiber-opd-m/1")
    return prepare_algorithm_graph(algorithm_graph((node,);
        outputs=(graph_output(:opd, :residual => :residual_opd),)))
end


function atmospheric_fiber_replay(; n=48, wavelength_m=700e-9)
    experiment = fiber_characterization(wavelength_m; n)
    unaberrated = copy(field_values(experiment.pupil))
    contrast = lyot_camera(experiment, wavelength_m)
    function run!(graph)
        return map(1:6) do frame
            step_graph!(graph)
            # Signed update in applied pupil OPD, with one held command per frame.
            correction = (isodd(frame) ? 15e-9 : -15e-9) .* experiment.x
            opd = graph_output(graph, Val(:opd)) .+ correction
            coupling = fiber_step!(experiment, unaberrated, 0.0, opd)
            return (; coupling, contrast=contrast())
        end
    end

    uncorrected, corrected = residual_graph(n,1.0), residual_graph(n,0.08)
    raw = run!(uncorrected)
    residual = run!(corrected)
    reset_graph!(corrected)
    replay = run!(corrected)
    return (; raw=getproperty.(raw,:coupling), residual=getproperty.(residual,:coupling),
        replay=getproperty.(replay,:coupling), raw_contrast=getproperty.(raw,:contrast),
        contrast=getproperty.(residual,:contrast), replay_contrast=getproperty.(replay,:contrast))
end

if abspath(PROGRAM_FILE) == @__FILE__
    wavelengths = (600e-9, 700e-9, 830e-9)
    weights = (0.2, 0.55, 0.25)
    vector = map(λ -> vector_vortex_lyot(80, λ), wavelengths)
    for (λ, result) in zip(wavelengths, vector)
        println("Vector vortex at ", λ * 1e9, " nm")
        println("  Retardance leakage: ", result.leak, "  Converted residual: ", result.converted)
    end
    println("Weighted Lyot residual: ", sum(w * (r.leak + r.converted) for (w, r) in zip(weights, vector)))
    result = atmospheric_fiber_replay()
    println("Uncorrected direct coupling: ", first.(result.raw))
    println("Corrected direct coupling: ", first.(result.residual))
    println("Corrected charge-1 vortex coupling: ", getindex.(result.residual, 2))
    println("Uncorrected Lyot contrast ", result.raw_contrast)
    println("Corrected Lyot contrast ", result.contrast)
    println("Deterministic replay ", result.residual == result.replay &&
        result.contrast == result.replay_contrast)
end

end
