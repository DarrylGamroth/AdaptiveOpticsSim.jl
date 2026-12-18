# The residual is in the virtual controller coordinates before integration.
# Project the full woofer (including tilt) once, without subtracting tilt
# or applying the dynamics of the physical steering stage.
function mirror_terms(reg, ctrl, woofer, residuals)
    zero_w = copy(woofer.surface(zeros(Float32, size(ctrl.W, 1))))
    w = ctrl.W * residuals
    t = ctrl.T * (ctrl.select * residuals)
    function surface(response, flat, commands)
        maps = [response.surface(commands[:, i]) - flat for i in axes(commands, 2)]
        return wavefronts(maps, reg.support)
    end
    return surface(woofer, zero_w, w), surface(reg.s.response, reg.s.flat, t)
end

# Reduce each seed to its triangular factor before pooling rows.
mirror_factor(w, t, y) = qr(hcat(vec(w), vec(t), vec(y))).R
function fit_gains(factors)
    R = reduce(vcat, factors)
    A = R[:, 1:2]
    cond(A) < 1e4 || error("unresolved mirror gains")
    return A \ R[:, 3]
end

function estimated_pupils(support, predicted_nm)
    return map(eachcol(predicted_nm)) do column
        pupil = zeros(Float32, size(support))
        pupil[support] = column .* 1e-9
        pupil
    end
end

function pupil_errors(io, seed, w, t, truth_nm, gains)
    ref = view(truth_nm, :, 2:size(truth_nm, 2))
    fitted = gains[1] * w + gains[2] * t
    raw = w + t
    for (name, estimate) in ((:zero, zero(ref)), (:raw, raw[:, 2:end]),
            (:inverted, -raw[:, 2:end]), (:fitted, fitted[:, 2:end]),
            (:delayed, fitted[:, 1:end-1]))
        rms(x) = sqrt(mean(abs2, x))
        row = (seed, name, rms(ref), rms(estimate), rms(estimate - ref), relative(estimate, ref))
        println(io, join(row, ','))
    end
end

function estimate_tracks(reg, root, scratch, folder)
    s = reg.s
    ctrl = controller(root)
    woofer = IC.prepare_mirror_response(s.source, s.settings, "woofer";
        target=B.HostComputeDevice(), simulation_graph="calibration")
    function terms(seed)
        residuals = deserialize(joinpath(scratch, "residual-$seed.bin"))
        return mirror_terms(reg, ctrl, woofer, residuals)
    end
    reference(seed) = wavefronts(fetch_track(scratch, seed), reg.support)
    factors = [mirror_factor(terms(seed)..., reference(seed)) for seed in TRAIN]
    gains = fit_gains(factors)
    open(joinpath(folder, "gains.csv"), "w") do io
        println(io, "woofer,tweeter,condition")
        println(io, join((gains..., cond(reduce(vcat, factors)[:, 1:2])), ','))
    end
    open(joinpath(folder, "pupil.csv"), "w") do io
        println(io, "seed,method,true_nm,estimate_nm,error_nm,relative")
        for seed in TEST
            w, t = terms(seed)
            predicted = estimated_pupils(reg.support, gains[1] * w + gains[2] * t)
            publish(joinpath(scratch, "frames-model-$seed.bin"), predicted)
            pupil_errors(io, seed, w, t, reference(seed), gains)
            println("predicted ", seed, " ", gains)
            flush(stdout)
        end
    end
end
