# Hold FFTW plans, modulation, phase, output, and scratch addresses fixed.
# Only the materialization of the tilted pupil differs between methods.
using AdaptiveOpticsSim, AdaptiveOpticsSim.Backends, AdaptiveOpticsSim.Optics
using AdaptiveOpticsSim.WavefrontSensors
using LinearAlgebra
const W = WavefrontSensors
BLAS.set_num_threads(1)
Backends.set_fft_provider_threads!(1)

struct Fused{A}
    incident::A
end
W._pyramid_fft_pupil(::W.ScalarCPUStyle, scratch, active, x::Fused) = x.incident

function points!(front, pupil, src, ::Val{stage}) where {stage}
    ws = W.pyramid_propagation_workspace(front)
    n = size(pupil.opd, 1)
    scale, cycles = W._pupil_scales(pupil, src, Float32)
    phase = W._pupil_phase!(ws, pupil.opd, cycles)
    m = front.modulation
    return W._pyramid_points!(ws.intensity, front, n, m) do k
        incident = W._modulated_pupil_field(pupil.amplitude, phase, m, k, scale)
        return stage ? incident : Fused(incident)
    end
end

function trial(io, n)
    T = Float32
    tel = Telescope(; resolution=n, diameter=T(8), T)
    pupil = PupilFunction(tel; T)
    pupil.opd .= T[100e-9 * sinpi((i + 3j)/n) for i in 1:n, j in 1:n]
    src = Source(; band=:custom, wavelength=T(750e-9), photon_irradiance=T(1e6), T)
    sensor = PyramidWFS(tel; pupil_samples=n÷2, modulation=2, modulation_points=8,
        diffraction_padding=2, T)
    front = PyramidOpticalFrontEnd(sensor, src)
    staged() = points!(front, pupil, src, Val(true))
    fused() = points!(front, pupil, src, Val(false))
    ref = copy(staged())
    fill!(W.pyramid_propagation_workspace(front).intensity, NaN32)
    @assert fused() ≈ ref rtol=2f-6
    GC.gc(true)
    for f in (staged, fused)
        f()
    end
    for pair in 1:40
        for stage in (isodd(pair), iseven(pair))
            start = time_ns()
            bytes = @allocated (stage ? staged() : fused())
            elapsed = time_ns() - start
            @assert iszero(bytes)
            println(io, join((n, pair, stage, elapsed), ','))
        end
    end
end

open(only(ARGS), "w") do io
    println(io, "pupil,pair,staged,ns")
    trial(io, 128)
    trial(io, 240)
end
