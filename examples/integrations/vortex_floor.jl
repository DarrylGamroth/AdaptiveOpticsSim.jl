# Run with julia --project=. examples/integrations/vortex_floor.jl.
using AdaptiveOpticsSim.Optics
using LinearAlgebra
using Statistics

# Only boundary pixels need integration. Average the amplitude over the cell.
function sampled_disk(axis, radius, pitch, samples)
    offsets = pitch .* ((1:samples) .- (samples + 1) / 2) ./ samples
    function coverage(x, y)
        r = hypot(x, y)
        r > radius + pitch && return 0.0
        r < radius - pitch && return 1.0
        return sum((x + u)^2 + (y + v)^2 <= radius^2
            for u in offsets, v in offsets) / samples^2
    end
    return [coverage(x, y) for x in axis, y in axis]
end

function science_annulus()
    axis = ((1:64) .- 32.5) ./ 4
    radius = hypot.(axis, transpose(axis))
    return axis, (2 .<= radius) .& (radius .< 6)
end

# Pupil lengths in metres for D = 1 m. Focal coordinates are in λ/D.
# Sampling across D and the zero border are independent of the Fourier grids.
function vortex_fields(::Type{T}, storage; samples, padding, extent, coarse=4, fine=20,
        edge_samples=8, stop_samples=1, mask_samples=1) where {T}
    λ = 700e-9
    dx = 1 / samples
    n = samples * padding
    axis = ((1:n) .- (n + 1) / 2) .* dx
    disk(r, count) = sampled_disk(axis, r, dx, count)
    circular = disk(0.5, edge_samples)
    obscured = circular - disk(0.15, edge_samples)
    stop = disk(0.42, stop_samples) - disk(0.21, stop_samples)

    values = storage(zeros(Complex{T}, n, n))
    metadata = OpticalPlaneMetadata(PupilPlane(), values; coordinate_domain=MetricCoordinates(),
        sampling=(dx, dx), spectral=MonochromaticChannel(λ),
        normalization=DimensionlessNormalization(), spatial_measure=CellIntegratedMeasure(),
        coherence=CoherentFieldCombination())
    field = ElectricField(metadata, values)
    relay(m, pitch) = Optics.MatrixFourierPlan(field; dimensions=(m, m),
        sampling=(λ * pitch, λ * pitch))
    outer = relay(2 * extent * coarse, 1 / coarse)
    inner = relay(round(Int, 4.8 * fine), 1 / fine)
    plan = Optics.LyotCoronagraphPlan((outer, inner), ScalarVortexMask(2);
        transitions_rad=((0.75λ, 2.25λ),), lyot_stop=stop, supersampling=mask_samples)
    science = relay(64, 1/4)
    camera = prepare_optical_train(field, plan, science)
    reference = prepare_optical_train(field, Optics.SampledTransmissionPlan(field, stop), science)
    image = ElectricField(field, camera)
    clear = ElectricField(field, reference)
    _, annulus = science_annulus()

    # Both arms retain the same Lyot stop. Reduce in double precision on
    # the host to isolate the propagation precision in the comparison.
    function normalized_field(amplitude)
        copyto!(values, Complex{T}.(dx .* amplitude))
        propagate!(image, field, camera)
        propagate!(clear, field, reference)
        peak = maximum(abs, ComplexF64.(Array(field_values(clear))))
        return ComplexF64.(Array(field_values(image))[annulus]) ./ peak
    end
    return (; clear=normalized_field(circular), obstructed=normalized_field(obscured))
end

function vortex_contrasts(n)
    # Original coupled refinement, with four pupil diameters of support.
    n > 0 && n % 8 == 0 || throw(ArgumentError("expected a positive multiple of eight"))
    fields = vortex_fields(Float64, Array; samples=n ÷ 4, padding=4, extent=n ÷ 8)
    return mean(abs2, fields.clear), mean(abs2, fields.obstructed)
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
