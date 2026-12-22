# Standalone benchmark process. Select the reference only during preparation.
using AdaptiveOpticsSim, AdaptiveOpticsSim.Optics, AdaptiveOpticsSim.WavefrontSensors
using LinearAlgebra, Statistics
const W = WavefrontSensors
const use_tiles = Ref(true)

function W._pyramid_cpu_mask(storage::Matrix{ComplexF32}, centered::Bool, width::Int)
    use_tiles[] || return storage
    return invoke(W._pyramid_cpu_mask, Tuple{Matrix{ComplexF32},Any,Any},
        storage, centered, width)
end

function camera(tel, source, n, padding, tiled)
    use_tiles[] = tiled
    front = W._prepare_pyramid(PyramidOpticalFrontEnd, tel, source, nothing;
        pupil_samples=n ÷ 4, diffraction_padding=padding, modulation=3,
        modulation_points=4, phase_mask_rotation_rad=0.13, T=Float32)
    ws = W.pyramid_propagation_workspace(front)
    @assert !isnothing(ws.points.column_fft.tiles) == tiled
    pupil = PupilFunction(tel)
    opd_map(pupil) .= [1f-7 * sinpi((i - 2j) / n) for i in 1:n, j in 1:n]
    rate = photon_rate_map(front, pupil)
    return (; rate, pupil, prepared=prepare_wfs_optics(front, pupil, rate))
end

expose!(c) = form_wfs_optical_products!(c.rate, c.pupil, c.prepared)

function paired(reference, candidate)
    expose!(reference)
    saved = copy(reference.rate.values)
    fill!(candidate.rate.values, NaN32)
    expose!(candidate)
    error = norm(candidate.rate.values - saved) / norm(saved)
    @assert error < 3e-6
    @assert (@allocated expose!(candidate)) == 0
    a, b = zeros(12), zeros(12)
    GC.gc()
    for i in eachindex(a)
        if isodd(i)
            a[i] = @elapsed expose!(reference)
            b[i] = @elapsed expose!(candidate)
        else
            b[i] = @elapsed expose!(candidate)
            a[i] = @elapsed expose!(reference)
        end
    end
    return (; full_ms=1e3 * median(a), tiled_ms=1e3 * median(b), faster=count(b .< a), error)
end

BLAS.set_num_threads(1)
Backends.set_fft_provider_threads!(1)
for (side, padding) in ((512, 2), (544, 2), (768, 2), (960, 4), (1024, 2),
        (1152, 2), (1536, 4), (2048, 4))
    n = side ÷ padding
    tel = Telescope(; resolution=n, diameter=8, T=Float32)
    source = Source(; wavelength=760e-9, band=:custom, photon_irradiance=1, T=Float32)
    reference = camera(tel, source, n, padding, false)
    candidate = camera(tel, source, n, padding, true)
    println(side, " ", paired(reference, candidate))
    flush(stdout)
end
