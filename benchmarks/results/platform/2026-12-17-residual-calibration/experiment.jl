const training_seeds = (31, 32, 33, 34)
const validation_seeds = (71, 72)
const low_order = 28
const high_order = 128

function fit_tracks(reg, scratch, caldir, dest, folder)
    isempty(intersect(training_seeds, validation_seeds)) || error("track reuse")
    basis = pupil_basis(reg, caldir, low_order + high_order)
    models = cameras(deserialize(joinpath(scratch, "flat-cu.bin")))
    training = [sample_track(scratch, "cu", seed, reg.support, basis, models, low_order)
        for seed in training_seeds]
    open(joinpath(folder, "training.csv"), "w") do io
        println(io, "seed,branch,samples,saturated,mean_pixel_variance,mode_rms_nm")
        for t in training, branch in keys(t)
            d = getproperty(t, branch)
            println(io, join((d.seed, branch, size(d.clean, 2), d.saturated,
                mean(d.variance), sqrt(mean(abs2, d.truth))), ','))
        end
    end
    train(folder, dest, training)
    fit_response(caldir, joinpath(dest, "response"), training, low_order, high_order)
    return nothing
end

function evaluate_tracks(reg, device, label, scratch, caldir, dest, folder)
    basis = pupil_basis(reg, caldir, low_order + high_order)
    models = cameras(deserialize(joinpath(scratch, "flat-cu.bin")))
    evaluate(device, label, "cu", folder, scratch, caldir, dest, reg, basis,
        models, validation_seeds, low_order)
    if label == "amd"
        evaluate(device, label, "amd", folder, scratch, caldir, dest, reg, basis,
            models, validation_seeds, low_order)
        compare_exposures(folder, scratch, validation_seeds)
    end
    return nothing
end
