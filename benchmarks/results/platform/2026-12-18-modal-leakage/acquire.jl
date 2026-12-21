const STRATA = 16
const WINDOW = SLOT * length(probe_ids)
const BRANCHES = (:low, :scc)

# Only the unprobed ordinary fit is needed. Use the same flat variances,
# ±0.5 nm derivatives and joint QR as in the atmospheric floor sweep.
function ordinary_fit(reg, fields, caldir, flat)
    s = reg.s
    models = cameras((; low=read_image(joinpath(caldir, "low-flat.fits"))); peak=1000)
    jac = map(ARMS) do arm
        camera = camera_for(s, arm)
        stack(d -> response(s, camera, s.flat, d), eachcol(fields))
    end
    J = NamedTuple{ARMS}(jac)
    function fit(branch)
        noise(arm) = pixels(variance(flat[arm], models[branch]))
        v = branch == :low ? noise(:low) : noise(:f) + noise(:u)
        A = camera_signal(J, branch)
        inverse = inverse_blocks([A], [v])
        return (; K=only(inverse.blocks), condition=inverse.κ)
    end
    return (; low=fit(:low), scc=fit(:scc))
end

function mean_pupil(pupils)
    avg = zeros(Float64, size(first(pupils)))
    for pupil in pupils
        avg .+= pupil
    end
    return avg ./ length(pupils)
end

# Choose a different stratum in each window before inspecting results.
anchor_index(seed, rotation) = 1 + 2 * (2 * (seed - first(FLOOR_SEEDS)) + rotation - 1)
shot_path(dir, label, seed, rotation, k) = joinpath(dir, "$label-$seed-$rotation-$k.bin")

function render_split(reg, basis, pupil)
    parts = split_pupil(basis, reg.s.flat, pupil)
    shots = map(x -> observation(reg.s, x), parts.inputs)
    return (; parts.coefficients, parts.metrics, shots)
end

function replay(reg, caldir, scratch, label)
    basis = modal_basis(directions(reg, caldir, probe_ids), reg.support)
    flat = observation(reg.s, reg.s.flat)
    publish(joinpath(scratch, "flat-$label.bin"), flat)
    if label != "cpu"
        fit = ordinary_fit(reg, basis.fields, caldir, flat)
        publish(joinpath(scratch, "fit-$label.bin"), fit)
        println("fit ", fit.low.condition, " ", fit.scc.condition)
        flush(stdout)
    end
    for seed in FLOOR_SEEDS
        track = fetch_track(scratch, seed)
        for rotation in 1:ROTATIONS
            pupils = view(track, (rotation-1)*WINDOW+1:rotation*WINDOW)
            times = sample_indices(WINDOW, STRATA)
            indices = label == "cpu" ? (anchor_index(seed, rotation),) : 0:STRATA
            for k in indices
                path = shot_path(scratch, label, seed, rotation, k)
                pupil = iszero(k) ? mean_pupil(pupils) : pupils[times[k]]
                publish(path, render_split(reg, basis, pupil))
                println("rendered ", seed, " ", rotation, " ", k)
                flush(stdout)
            end
        end
        GC.gc()
    end
end
