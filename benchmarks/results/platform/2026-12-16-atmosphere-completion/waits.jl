# Run in a fresh Julia process. Count explicit AOS waits, preserving their behavior.
import AMDGPU
using AdaptiveOpticsSim
using AdaptiveOpticsSim.Atmospheres
using AdaptiveOpticsSim.Backends
using AdaptiveOpticsSim.Optics

const waits = Ref(0)
function Backends.synchronize_backend!(style::Backends.AcceleratorStyle{AMDGPU.ROCBackend})
    waits[] += 1
    return invoke(Backends.synchronize_backend!, Tuple{Backends.AcceleratorStyle}, style)
end

function measure(f, args...)
    f(args...)
    AMDGPU.synchronize()
    waits[] = 0
    bytes = @allocated f(args...)
    count = waits[]
    AMDGPU.synchronize()
    return count, bytes
end

function check(layers, height, model)
    T = Float32
    tel = Telescope(; resolution=16, diameter=2, T, backend=AMDGPUBackend())
    pupil = PupilFunction(tel)
    source = Source(; band=:custom, wavelength=750f-9, photon_irradiance=1, T)
    spectrum = with_spectrum(source, SpectralBundle(T[750f-9, 900f-9], T[0.75, 0.25]))
    atm = layers(tel; r0=0.2, reference_wavelength_m=750f-9, fractional_cn2=T[0.25, 0.75],
        wind_speed=T[1, 2], wind_direction_deg=T[0, 90], altitude=T[0, height], T)
    rng = Backends._prepare_graph_rng(Backends.compute_device(pupil.opd), UInt64(21))
    epoch = advance_by!(atm, zero(T), rng)
    mono = AtmosphericFieldPropagation(atm, pupil, source; model)
    multi = AtmosphericFieldPropagation(atm, pupil, spectrum; model)
    dest = ElectricField(pupil, source)
    results = (measure(propagate_atmosphere_field!, mono, atm, epoch),
        measure(propagate_atmosphere_field!, dest, mono, atm, epoch),
        measure(atmospheric_intensity!, mono, atm, epoch),
        measure(atmospheric_intensity!, multi, atm, epoch))
    counts = first.(results)
    println(layers, " ", height, " ", nameof(typeof(model)), " ", counts,
        " host bytes ", last.(results))
    flush(stdout)
    if isempty(ARGS)
        field = model isa GeometricAtmosphericPropagation ? 0 : 1
        @assert counts == (field, field, 1, 1)
    end
end

AMDGPU.allowscalar(false)
for layers in (MultiLayerAtmosphere, InfiniteMultiLayerAtmosphere)
    check(layers, 300, GeometricAtmosphericPropagation(; T=Float32))
    for height in (0, 300)
        check(layers, height, LayeredFresnelAtmosphericPropagation(; T=Float32))
    end
end
