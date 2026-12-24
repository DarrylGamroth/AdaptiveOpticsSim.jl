struct _OPDPlan
    wavenumber_per_m::FixedSizeVectorDefault{Float64}
    opd_m::FixedSizeVectorDefault{Float64}
    bins::FixedSizeVectorDefault{Int}
    phase::FixedSizeVectorDefault{ComplexF64}
    weights::FixedSizeVectorDefault{Float64}
    divisor::Float64
    descending::Bool
end

struct _OPDWorkspace{F,I}
    channels::Matrix{Float64}
    spectrum::Matrix{ComplexF64}
    forward::F
    inverse::I
end

"""Uniform wavenumber calibration and single-writer host FFT workspace."""
struct PreparedOPDTransform{W<:_OPDWorkspace}
    plan::_OPDPlan
    workspace::W
end

"""
    prepare_opd_transform(wavenumber_per_m; bins, window, gain, mask,
        normalization=:mean, tile_pixels=32)

Prepare a one-sided transform of real signed channels on an increasing or
decreasing uniform wavenumber grid. `bins` selects distinct zero-based indices
from 0 through floor(N/2), by default all. `plan.opd_m` gives their nonnegative
delays in metres. The transform uses exp(−2π i σ d) with absolute wavenumber σ.

Supply nonnegative band weights `window`, multiplicative `gain` and a Boolean
validity `mask` in input order. All default to unity. `:mean` divides by the
sum of unmasked window weights before gain. `:sum` gives the raw weighted sum.
There is no factor of two for interior bins. FFT storage scales as N times
`tile_pixels`. Scan apodization is a separate operation in the OPD domain.
"""
function prepare_opd_transform(wavenumber_per_m::AbstractVector{<:Real};
        bins=0:(length(wavenumber_per_m) ÷ 2), window=nothing, gain=nothing,
        mask=nothing, normalization=:mean, tile_pixels::Int=32)
    σ = Float64.(collect(wavenumber_per_m))
    n = length(σ)
    n >= 2 && all(x -> isfinite(x) && x > 0, σ) ||
        throw(ArgumentError("expected at least two finite positive wavenumbers"))
    step = (last(σ) - first(σ)) / (n - 1)
    tol = 32eps(maximum(σ))
    abs(step) > tol && isfinite(inv(abs(step))) ||
        throw(ArgumentError("unresolved wavenumber spacing"))
    for i in 2:n
        abs(σ[i] - σ[i - 1] - step) <= max(tol, abs(step) * 1e-9) ||
            throw(ArgumentError("wavenumber sampling must be uniform"))
    end
    tile_pixels > 0 || throw(ArgumentError("expected a positive pixel count"))
    selected = collect(bins)
    !isempty(selected) && all(k -> k isa Integer && 0 <= k <= n ÷ 2, selected) &&
        allunique(selected) || throw(ArgumentError("invalid or repeated OPD bins"))
    for v in (window, gain, mask)
        isnothing(v) && continue
        v isa AbstractVector && axes(v) == axes(σ) ||
            throw(DimensionMismatch("one calibration value per channel required"))
    end
    isnothing(mask) || eltype(mask) === Bool || throw(ArgumentError("expected a Boolean mask"))
    weights = zeros(n)
    total = 0.0
    for c in 1:n
        w = isnothing(window) ? 1.0 : Float64(window[c])
        g = isnothing(gain) ? 1.0 : Float64(gain[c])
        w >= 0 && isfinite(w * g) || throw(ArgumentError("invalid spectral weights"))
        !isnothing(mask) && !mask[c] && continue
        weights[c] = w * g
        total += w
    end
    isfinite(total) && total > 0 || throw(ArgumentError("empty or nonfinite spectral window"))
    normalization in (:mean, :sum) || throw(ArgumentError("expected :mean or :sum"))
    divisor = normalization === :mean ? total : 1.0
    opd = [(k / n) / abs(step) for k in selected]
    origin = minimum(σ)
    phase = [cispi(-2 * origin * d) for d in opd]
    all(isfinite, phase) || throw(ArgumentError("OPD phase overflow"))
    plan = _OPDPlan(FixedSizeVectorDefault{Float64}(σ), FixedSizeVectorDefault{Float64}(opd),
        FixedSizeVectorDefault{Int}(selected), FixedSizeVectorDefault{ComplexF64}(phase),
        FixedSizeVectorDefault{Float64}(weights), divisor, step < 0)
    # Transform real channels along the second axis. Pixels in a channel
    # are contiguous on input, in the FFT tiles and on output.
    _bind_fftw_threading!()
    channels = zeros(tile_pixels, n)
    spectrum = zeros(ComplexF64, tile_pixels, n ÷ 2 + 1)
    workspace = _OPDWorkspace(channels, spectrum, FFTW.plan_rfft(channels, 2),
        FFTW.plan_brfft(spectrum, n, 2))
    return PreparedOPDTransform(plan, workspace)
end

function _opd_grid(cube::AbstractArray{<:Real,3}, plan, out)
    _cube_host(cube)
    size(cube, 3) == length(plan.weights) || throw(DimensionMismatch("wrong channel count"))
    Base.mightalias(out, cube) && throw(ArgumentError("OPD and spectral storage overlap"))
    return (size(cube, 1), size(cube, 2))
end

function _opd_grid(cube::PreparedSpectralCube, plan, out)
    wavelengths = cube.plan.wavelengths_m
    length(wavelengths) == length(plan.weights) &&
        all(c -> isapprox(wavelengths[c] * plan.wavenumber_per_m[c], 1.0; rtol=1e-12),
            eachindex(wavelengths)) || throw(ArgumentError("different spectral grid"))
    any(e -> Base.mightalias(out, e), cube.envelopes) &&
        throw(ArgumentError("OPD and input storage overlap"))
    return size(first(cube.envelopes))
end

function _opd_channel!(tile, row, cube::AbstractArray, c, start, count, weight)
    offset = (c - 1) * size(cube, 1) * size(cube, 2) + start
    @inbounds for p in 1:count
        tile[p, row] = weight * cube[offset + p]
    end
end

function _opd_channel!(tile, row, cube::PreparedSpectralCube, c, start, count, weight)
    block = length(cube.workspace.image)
    for offset in 0:block:(count - 1)
        len = min(block, count - offset)
        image = _spectral_tile!(cube, c, start + offset, len)
        @inbounds for p in 1:len
            tile[p + offset, row] = weight * image[p]
        end
    end
end

"""
    transform_opd!(planes, transform, cube)

Overwrite complex `planes[x,y,bin]` from a real spectral cube with channels last
or directly from a prepared spectral synthesis cube. The latter evaluates
tiles in calibration precision without storing the full spectrum. Zero-weight
channels are skipped, so excluded samples may be missing (NaN).
"""
function transform_opd!(planes::AbstractArray{<:Complex,3}, transform::PreparedOPDTransform, cube)
    plan, work = transform.plan, transform.workspace
    _cube_host(planes)
    grid = _opd_grid(cube, plan, planes)
    size(planes) == (grid..., length(plan.bins)) || throw(DimensionMismatch("wrong OPD grid"))
    pixels = prod(grid)
    tile = work.channels
    block, n = size(tile)
    for start in 0:block:(pixels - 1)
        count = min(block, pixels - start)
        fill!(tile, 0.0)
        for c in 1:n
            weight = plan.weights[c]
            iszero(weight) && continue
            row = plan.descending ? n + 1 - c : c
            _opd_channel!(tile, row, cube, c, start, count, weight)
        end
        mul!(work.spectrum, work.forward, tile)
        for k in eachindex(plan.bins)
            row = plan.bins[k] + 1
            factor = plan.phase[k] / plan.divisor
            offset = (k - 1) * pixels + start
            @inbounds for p in 1:count
                planes[offset + p] = factor * work.spectrum[p, row]
            end
        end
    end
    return planes
end

_scan_weight(::Nothing, d) = 1.0
_scan_weight(scan::Union{FiniteOPDScan,HannOPDScan}, d) = _cube_visibility(scan, d)

"""
    reconstruct_spectrum!(output, transform, planes; scan=nothing)

Reconstruct signed real samples in the original channel order. Missing bins
are zero. `scan` can be a `FiniteOPDScan` or `HannOPDScan`. The inverse retains
the band window, gain and validity mask. DC and even-length Nyquist terms
are projected onto the real axis after undoing the wavenumber-origin phase.
"""
function reconstruct_spectrum!(output::AbstractArray{<:AbstractFloat,3},
        transform::PreparedOPDTransform, planes::AbstractArray{<:Complex,3}; scan=nothing)
    plan, work = transform.plan, transform.workspace
    _cube_host(planes)
    grid = _opd_grid(output, plan, planes)
    size(planes) == (grid..., length(plan.bins)) || throw(DimensionMismatch("wrong OPD grid"))
    pixels = prod(grid)
    tile = work.channels
    block, n = size(tile)
    for start in 0:block:(pixels - 1)
        count = min(block, pixels - start)
        fill!(work.spectrum, 0)
        for k in eachindex(plan.bins)
            b = plan.bins[k]
            factor = conj(plan.phase[k]) * (plan.divisor / n) * _scan_weight(scan, plan.opd_m[k])
            offset = (k - 1) * pixels + start
            for p in 1:count
                z = factor * planes[offset + p]
                work.spectrum[p, b + 1] = b == 0 || 2b == n ? real(z) : z
            end
        end
        mul!(tile, work.inverse, work.spectrum)
        for c in 1:n
            row = plan.descending ? n + 1 - c : c
            offset = (c - 1) * pixels + start
            @inbounds for p in 1:count
                output[offset + p] = tile[p, row]
            end
        end
    end
    return output
end
