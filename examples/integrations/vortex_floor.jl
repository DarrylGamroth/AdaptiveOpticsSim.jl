# Run with julia --project=. examples/integrations/vortex_floor.jl.
using AdaptiveOpticsSim.Optics
using LinearAlgebra
using Statistics

function vortex_contrasts(n)
    wavelength_m = 700e-9
    pupil_diameter_m = 1.0
    telescope = Telescope(; resolution=n, diameter=4.0, T=Float64)
    pupil = PupilFunction(telescope)
    source = Source(; band=:custom, wavelength=wavelength_m, photon_irradiance=1.0, T=Float64)
    field = ElectricField(pupil, source)
    formation = prepare_pupil_field(pupil, source, field)

    metadata = plane_metadata(field)
    dx = metadata.sampling[1]
    x = metadata.origin[1] .+ dx .* (0:n-1)
    radius = hypot.(x, transpose(x))
    offsets = dx .* ((1:8) .- 4.5) ./ 8
    disk(a) = [sum(hypot(u + s, v + t) <= a for s in offsets, t in offsets) / 64
               for u in x, v in x]
    circular = disk(pupil_diameter_m / 2)
    obscured = circular - disk(0.15)
    stop = (0.21 .< radius) .& (radius .< 0.42)

    angle = wavelength_m / pupil_diameter_m
    relay(m, pitch) = Optics.MatrixFourierPlan(field; dimensions=(m, m),
        sampling=(angle * pitch, angle * pitch))
    plan = Optics.LyotCoronagraphPlan((relay(n, 1/4), relay(96, 1/20)), ScalarVortexMask(2);
        transitions_rad=((0.75angle, 2.25angle),), lyot_stop=stop)
    science = relay(64, 1/4)
    camera = prepare_optical_train(field, plan, science)
    reference = prepare_optical_train(field, Optics.SampledTransmissionPlan(field, stop), science)
    image = ElectricField(field, camera)
    clear = ElectricField(field, reference)

    u = ((1:64) .- 32.5) ./ 4
    separation = hypot.(u, transpose(u))
    annulus = (2 .<= separation) .& (separation .< 6)

    # Raw contrast is the annular mean divided by the matching clear peak.
    # Both branches retain the same Lyot stop. Vary the pupil sampling and
    # coarse focal extent together to observe the clear aperture's floor.
    function contrast(amplitude)
        copyto!(pupil_amplitude(pupil), amplitude)
        fill_electric_field!(field, pupil, formation)
        propagate!(image, field, camera)
        propagate!(clear, field, reference)
        return mean(abs2, field_values(image)[annulus]) / maximum(abs2, field_values(clear))
    end
    return contrast(circular), contrast(obscured)
end

function main()
    BLAS.set_num_threads(1)
    println("Pupil samples\tClear aperture\tCentral obstruction")
    for n in (48, 96, 128)
        clear, obscured = vortex_contrasts(n)
        println(n, '\t', clear, '\t', obscured)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
