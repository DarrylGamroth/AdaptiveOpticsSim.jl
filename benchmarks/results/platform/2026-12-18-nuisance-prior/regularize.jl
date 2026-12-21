# Z has one column of physical nuisance coefficients (nm) per sample
# or per window mean. Factor the second moment without an inverse, so
# a direction with no measured energy has exactly zero prior variance.
function prior_factor(Z, kind)
    n = size(Z, 2)
    n > 0 && all(isfinite, Z) || throw(ArgumentError("invalid training samples"))
    if kind == :diagonal
        return Diagonal(sqrt.(vec(mean(abs2, Z; dims=2))))
    elseif kind == :joint
        return Matrix(qr(transpose(Z)).R') / sqrt(n)
    end
    throw(ArgumentError("unknown nuisance prior"))
end

# Set z = L u, with LL' the measured nuisance second moment. Minimize
# ‖V^(-1/2)(y - A x - N L u)‖² + ‖u‖². Only nuisance coordinates
# receive a penalty. A measurement has zeros in the added rows.
function regularized_rows(A, N, v, which, L)
    r = size(L, 2)
    design = [A N*L; zeros(r, size(A, 2)) Matrix{Float64}(I, r, r)]
    fit = weighted_rows(design, [v; ones(r)], which)
    K = fit.K[1:length(v), :]
    return (; K, fit.κ)
end

function fit_output(A, N, v, slot, Z, kind)
    if kind == :free
        fit = weighted_rows(hcat(A, N), v, (slot,))
    else
        fit = regularized_rows(A, N, v, (slot,), prior_factor(Z, kind))
    end
    k = vec(fit.K)
    e = zeros(size(A, 2))
    e[slot] = 1
    error = norm(A' * k - e, Inf)
    @assert error < 1e-9
    return (; k, fit.κ, error)
end

# Noise uses the camera pixels only, excluding the deterministic penalty
# rows. Score the same physical pupil samples for every fit of this set.
function budget(k, N, v, Z)
    detector = sqrt(dot(k, v .* k))
    leak = sqrt(mean(abs2, Z' * (N' * k)))
    return (; detector, leak, total=hypot(detector, leak))
end

function fit_set!(io, maps, groups, b, group, A, N, v, samples, baseline)
    for kind in (:free, :diagonal, :joint)
        name = Symbol(group.name, "_", kind)
        push!(groups, (; name, group.ids))
        K = similar(baseline)
        for (j, slot) in enumerate(owned(b))
            case = CASES[j+1]
            # For the static window the average of independent detector
            # reads reduces the flat variance by the sample count.
            noise = case == :fixed ? v / STRATA : v
            Z = samples[case]
            ref = budget(view(baseline, :, j), N, noise, Z)
            fit = fit_output(A, N, noise, slot, Z, kind)
            K[:, j] = fit.k
            est = budget(fit.k, N, noise, Z)
            gain = est.detector / ref.detector
            @assert gain >= 1 - 1e-9
            if kind == :joint
                @assert est.total <= ref.total * (1 + 1e-9)
            end
            row = (b, name, length(group.ids), case, probe_ids[slot], fit.κ,
                fit.error, ref.detector, est.detector, gain, ref.leak, est.leak,
                ref.total, est.total)
            println(io, join(row, ','))
        end
        push!(maps, K)
    end
end

function prior_maps(reg, caldir, scratch, b, v, Y, fit_io, moment_io)
    sets = mode_sets(b)
    ids = shortlist(sets)
    fields = directions(reg, caldir, ids)
    P = modal_basis(fields, reg.support).P
    D = measure_directions(reg, caldir, scratch, b, ids)
    A = D[:, 1:4]
    baseline = weighted_rows(A, v, owned(b)).K
    maps = [baseline]
    groups = [(name=:base, ids=Int[])]
    for group in sets
        cols = [only(findall(==(id), ids)) for id in group.ids]
        samples = nuisance_samples(P[:, [1:4; cols]], Y, STRATA)
        write_moments(moment_io, b, group, samples)
        fit_set!(fit_io, maps, groups, b, group, A, D[:, cols], v, samples, baseline)
    end
    return (; groups, K=reduce(hcat, maps))
end

function prepare_priors(reg, caldir, scratch, folder)
    flat = deserialize(joinpath(scratch, "flat-amd.bin"))
    models = camera_models(caldir)
    Y = training_pupils(reg, scratch)
    open(joinpath(folder, "budget.csv"), "w") do fit_io
        open(joinpath(folder, "moments.csv"), "w") do moment_io
            println(moment_io, "branch,selection,case,row_mode,col_mode,samples,moment_nm2")
            println(fit_io, "branch,selection,nuisance,case,mode,design_condition," *
                "identity_error,base_noise_nm,noise_nm,gain,base_leak_nm,leak_nm," *
                "base_predicted_nm,predicted_nm")
            for b in BRANCHES
                v = pixel_noise(flat, b, models[b])
                fit = prior_maps(reg, caldir, scratch, b, v, Y, fit_io, moment_io)
                publish(joinpath(scratch, "fit-$b.bin"), fit)
            end
        end
    end
    @assert observation(reg.s, reg.s.flat) == flat
end
