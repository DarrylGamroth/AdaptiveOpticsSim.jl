"""
    ContrastImage(image, reference; incident_power, diameter_m, wavelength_m)
    ContrastImage(images::Tuple, references::Tuple; weights, incident_power,
                  diameter_m, wavelength_m)

Prepare CPU photometry from matching angular, cell-integrated intensity maps.
The reference is the clear on-axis PSF at the same flux and sampling. Supply
incident power *before* losses, one value per wavelength. For multiple channels
apply the supplied nonnegative factors to both images and incident powers
before normalization. Pass unit weights for already weighted photon rates.

The fixed wavelength and entrance diameter set the angular unit λ₀/D across
all channels. A cropped reference uses its brightest retained sample. Arrays
are snapshotted in Float64. A detector response and pixel integration, if
desired, must already have been applied consistently.
"""
struct ContrastImage{S}
    power::Matrix{Float64}
    reference_peak::Float64
    incident_power::Float64
    sampling::NTuple{2,Float64}
    origin::NTuple{2,Float64}
    orientation::PlaneAxisOrientation
    wavelength_m::Float64
    diameter_m::Float64
    channels::S
end

function ContrastImage(image::IntensityMap, reference::IntensityMap;
        incident_power::Real, diameter_m, wavelength_m)
    return ContrastImage((image,), (reference,); weights=(1,), incident_power=(incident_power,),
        diameter_m, wavelength_m)
end

function ContrastImage(images::Tuple, references::Tuple; weights::Tuple,
        incident_power::Tuple, diameter_m::Real, wavelength_m::Real)
    length(images) == length(references) == length(weights) == length(incident_power) > 0 ||
        throw(DimensionMismatchError("require one reference, weight and incident power per band"))
    λ, D = Float64(wavelength_m), Float64(diameter_m)
    all(x -> isfinite(x) && x > 0, (λ, D, incident_power...)) ||
        throw(InvalidConfiguration("wavelength, diameter and incident powers must be positive"))
    all(x -> isfinite(x) && x >= 0, weights) ||
        throw(InvalidConfiguration("spectral weights must be finite and nonnegative"))
    md = first(images).metadata
    md.device isa HostComputeDevice && md.coordinate_domain isa AngularCoordinates ||
        throw(InvalidConfiguration("photometry needs host images on an angular grid"))
    _require_cell_integrated_field(md.spatial_measure)
    md.normalization isa UnspecifiedNormalization &&
        throw(InvalidConfiguration("photometry requires an explicit power normalization"))
    power = zeros(md.dimensions)
    clear = zeros(md.dimensions)
    channels = map(images, references, weights, incident_power) do image, reference, w, flux
        require_incoherent_addition(image.metadata, reference.metadata)
        _require_declared_intensity_spectral(image.metadata.spectral, "photometry")
        require_same_plane_grid(md, image.metadata; require_spectral=false)
        require_compatible_radiometry(md, image.metadata)
        for (out, samples) in ((power, image.values), (clear, reference.values))
            Base.require_one_based_indexing(samples)
            all(x -> isfinite(x) && x >= 0, samples) ||
                throw(InvalidConfiguration("photometric samples must be finite and nonnegative"))
            out .+= Float64(w) .* samples
        end
        return (image.metadata.spectral, Float64(w), Float64(flux))
    end
    incident = sum(c -> c[2]*c[3], channels)
    peak = maximum(clear)
    all(isfinite, power) && isfinite(incident) && incident > 0 && isfinite(peak) && peak > 0 ||
        throw(InvalidConfiguration("invalid integrated power or zero reference peak"))
    return ContrastImage(power, peak, incident, Float64.(md.sampling), Float64.(md.origin),
        md.orientation, λ, D, channels)
end

"""Stellar image divided by the matched clear peak. No noise or detection threshold is implied."""
raw_contrast(image::ContrastImage) = image.power ./ image.reference_peak

"""Mean cell power, integrated energy, raw contrast and fraction of incident power."""
struct AperturePhotometry
    area_pixels::Float64
    energy::Float64
    mean_intensity::Float64
    contrast::Float64
    throughput::Float64
end

function _photometry(image, energy, area)
    area > 0 || throw(InvalidConfiguration("no sampled area inside the photometric region"))
    intensity = energy / area
    return AperturePhotometry(area, energy, intensity, intensity / image.reference_peak,
        energy / image.incident_power)
end

"""
    photometry(image; inner=0, outer=Inf, center=(0,0), subsamples=1, mask=nothing)

Integrate a disk or half-open annulus [inner, outer) in λ₀/D. Coordinates
are in signed optical-axis order. A mask supplies additional per-cell area
fractions in [0,1], for example an asymmetric dark hole. Midpoint subcells
approximate the intersection area, assuming uniform power inside each pixel.
The aperture is clipped to the recorded image. A zero-area region is an error.
Use the energy for encircled power, or throughput for an off-axis source.
"""
function photometry(image::ContrastImage; inner::Real=0, outer::Real=Inf,
        center::Tuple{Real,Real}=(0,0), subsamples::Int=1, mask=nothing)
    (0 <= inner < outer && subsamples > 0 && all(isfinite, center)) ||
        throw(InvalidConfiguration("invalid aperture radii, center or subdivision"))
    if !isnothing(mask)
        axes(mask) == axes(image.power) || throw(DimensionMismatchError("photometric mask size"))
        compute_device(mask) == HostComputeDevice() ||
            throw(InvalidConfiguration("photometry requires a host mask"))
        all(w -> 0 <= w <= 1, mask) || throw(InvalidConfiguration("invalid pixel fraction"))
    end
    pitch = image.sampling .* (image.diameter_m/image.wavelength_m)
    offset = image.origin .* (image.diameter_m/image.wavelength_m) .-
        image.orientation.signs .* center
    area = energy = 0.0
    for j in axes(image.power, 2), i in axes(image.power, 1)
        x, y = offset[1] + (i-1)*pitch[1], offset[2] + (j-1)*pitch[2]
        count = 0
        for v in 1:subsamples, u in 1:subsamples
            dx = ((u-0.5)/subsamples - 0.5) * pitch[1]
            dy = ((v-0.5)/subsamples - 0.5) * pitch[2]
            count += inner <= hypot(x+dx, y+dy) < outer
        end
        w = count / Float64(subsamples)^2
        isnothing(mask) || (w *= mask[i,j])
        area += w
        energy += w * image.power[i,j]
    end
    return _photometry(image, energy, area)
end

"""Azimuthal mean raw contrast between each successive pair of radial edges in λ₀/D."""
function contrast_profile(image::ContrastImage, edges::AbstractVector; kwargs...)
    length(edges) >= 2 || throw(InvalidConfiguration("at least two profile edges required"))
    return [photometry(image; inner=edges[i], outer=edges[i+1], kwargs...).contrast
        for i in firstindex(edges):lastindex(edges)-1]
end

"""
    working_angles(separations, throughput; threshold)

Return the inner and outer separations of each connected interval meeting
an absolute throughput threshold. Interpolate linearly between measured
samples. A boundary beyond the sampled range is reported as `missing`.
"""
function working_angles(separations::AbstractVector, throughput::AbstractVector; threshold::Real)
    axes(separations) == axes(throughput) && length(separations) >= 2 ||
        throw(DimensionMismatchError("working angles need at least two paired samples"))
    Base.require_one_based_indexing(separations, throughput)
    isfinite(threshold) && threshold >= 0 &&
        all(x -> isfinite(x) && x >= 0, throughput) &&
        all(x -> isfinite(x) && x >= 0, separations) &&
        all(>(0), diff(Float64.(separations))) ||
        throw(InvalidConfiguration("require increasing separations and finite nonnegative data"))
    Edge = Union{Float64,Missing}
    results = NamedTuple{(:inner,:outer),Tuple{Edge,Edge}}[]
    inner = missing
    for i in 2:length(separations)
        y0, y1 = Float64(throughput[i-1]), Float64(throughput[i])
        (y0 >= threshold) == (y1 >= threshold) && continue
        x0, x1 = Float64(separations[i-1]), Float64(separations[i])
        crossing = x0 + (x1-x0) * ((threshold-y0)/(y1-y0))
        if y1 >= threshold
            inner = crossing
        else
            push!(results, (; inner, outer=crossing))
        end
    end
    last(throughput) >= threshold && push!(results, (; inner, outer=missing))
    return results
end
