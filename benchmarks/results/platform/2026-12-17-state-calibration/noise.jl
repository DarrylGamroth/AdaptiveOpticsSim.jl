# If source brightness scales by f, pre-clipping variance in calibrated
# units is S/f + R/f². Sum independent variances across both arms and,
# for SCC, across the two distinct exposures entering each difference.
function variance_terms(images, camera, model)
    step = camera == :low ? 1 : 2
    shot = map(1:step:length(images.base)) do i
        photons = zeros(Float64, size(first(images.base)))
        for j in i:i+step-1
            photons .+= images.base[j]
            photons .+= images.signal[j]
        end
        pixels(photons) ./ model.scale
    end
    constant = 2step * (model.dark + model.read^2) / model.scale^2
    peak = max(maximum(maximum, images.base), maximum(maximum, images.signal))
    ceiling = (model.well - model.dark) / (peak * model.scale)
    return (; shot=reduce(vcat, shot), constant, ceiling)
end

function noise_budget(K, terms, mode)
    # Sum the variance of DC, sine and cosine. Cross-covariances do not
    # enter the expectation of squared Euclidean error.
    S, R = 0.0, 0.0
    for j in mode:2:6, i in axes(K, 1)
        weight = abs2(Float64(K[i, j]))
        S += weight * terms.shot[i]
        R += weight * terms.constant
    end
    rms(f) = sqrt(S / f + R / f^2)
    return (; shot=sqrt(S), electronics=sqrt(R), nominal=rms(1), limit=rms(terms.ceiling))
end

function detector_budget(scratch, folder)
    models = cameras(deserialize(joinpath(scratch, "nominal.bin")))
    open(joinpath(folder, "noise-budget.csv"), "w") do io
        println(io, "seed,camera,mode,shot_nm,electronics_nm,total_nm,at_well_nm,well_factor")
        for seed in SKY_SEEDS, camera in (:low, :scc)
            K = deserialize(joinpath(scratch, "$seed-$camera-current.bin"))
            terms = variance_terms(integrated(scratch, seed, camera), camera, models[camera])
            for j in 1:2
                row = (seed, camera, j, values(noise_budget(K, terms, j))..., terms.ceiling)
                println(io, join(row, ','))
            end
        end
    end
end
