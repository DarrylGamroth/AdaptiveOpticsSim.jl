# The common conversion preserves relative throughput. The reference is
# a flat 2 ms exposure. Noise is added once, after intensity integration.
struct Camera
    scale::Float64
    dark::Float64
    read::Float64
    well::Float64
end

function cameras(flat; peak=1000.0)
    rate = peak / (maximum(flat.low) * 0.002)
    isfinite(rate) && rate > 0 || throw(ArgumentError("invalid flat conversion"))
    model(t) = Camera(rate * t, 365t, 23, 33_000)
    return (; low=model(0.002), scc=model(0.010))
end

function readout(image, model, seed, index)
    stream = UInt64(seed)
    sequence = (UInt64(index),)
    result = similar(image, Float32)
    saturated = 0
    for i in eachindex(result, image)
        μ = image[i] * model.scale + model.dark
        isfinite(μ) && μ >= 0 || throw(DomainError(μ))
        charge = B._counter_poisson_sample(μ, stream, sequence, i)
        read = model.read * B._counter_normal_sample(Float64, stream, sequence, i)
        saturated += charge >= model.well
        result[i] = (min(charge, model.well) - model.dark + read) / model.scale
    end
    return result, saturated
end

function detect(images, camera, seed)
    frames = map(enumerate(images)) do (index, image)
        readout(image, camera, seed, index)
    end
    return (; values=first.(frames), saturated=sum(last, frames))
end

# Charge fluctuations and read noise add in variance. Independence of
# neighboring exposures holds before forming the rolling differences.
variance(image, m) = (Float64.(image) .* m.scale .+ (m.dark + m.read^2)) ./ m.scale^2

function chopped(frames)
    length(frames) >= 2 || throw(ArgumentError("missing second chop state"))
    return [isodd(i) ? frames[i] - frames[i-1] : frames[i-1] - frames[i]
        for i in 2:length(frames)]
end

function measurements(images, models, seed)
    a = detect(images.low, models.low, 2seed)
    b = detect(images.scc, models.scc, 2seed+1)
    matrix(images) = reduce(hcat, pixels.(images))
    low = (; clean=matrix(images.low), noisy=matrix(a.values),
        variance=pixels(variance(mean(images.low), models.low)), saturated=a.saturated)
    # An even number of chop states gives equal weight to F and U.
    iseven(length(images.scc)) || throw(ArgumentError("unbalanced chop states"))
    scc = (; clean=matrix(chopped(images.scc)), noisy=matrix(chopped(b.values)),
        variance=2 .* pixels(variance(mean(images.scc), models.scc)), saturated=b.saturated)
    return (; low, scc)
end
