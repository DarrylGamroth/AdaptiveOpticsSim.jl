# Only the first four columns are scientific targets. A fit includes
# those four in order, then any nuisance columns. Keep just the two
# rows assigned to this camera. WA = QR and K' = E' R⁻¹ Q' W.
function weighted_rows(A, v, which)
    all(x -> isfinite(x) && x > 0, v) || throw(ArgumentError("invalid variance"))
    w = inv.(sqrt.(v))
    F = qr(w .* A)
    R = F.R
    σ = svdvals(R)
    last(σ) > first(σ) * maximum(size(A)) * eps(Float64) ||
        throw(ArgumentError("rank deficient calibration"))
    E = Matrix{Float64}(I, size(A, 2), size(A, 2))[:, collect(which)]
    Q = Matrix(F.Q)
    K = w .* (Q * (transpose(R) \ E))
    error = norm(transpose(K) * A - transpose(E), Inf)
    @assert error < 1e-7
    noise = vec(sqrt.(sum(v .* abs2.(K); dims=1)))
    return (; K, noise, error, Q, σmin=last(σ), σmax=first(σ), κ=first(σ)/last(σ))
end

# Rank the response to 1 nm RMS in each candidate direction. Leakage
# includes its amplitude. Overlap is the cosine of its angle to the
# whitened target span and does not depend on amplitude.
function screen_modes(D, v, which)
    ids = setdiff(axes(D, 2), probe_ids)
    fit = weighted_rows(Float64.(D[:, collect(probe_ids)]), v, which)
    w = inv.(sqrt.(v))
    leakage = zeros(size(D, 2))
    overlap = similar(leakage)
    fill!(overlap, 0)
    for block in Iterators.partition(ids, BLOCK)
        cols = Float64.(view(D, :, block))
        projected = transpose(fit.K) * cols
        cols .*= w
        in_span = transpose(fit.Q) * cols
        for (j, id) in enumerate(block)
            leakage[id] = norm(view(projected, :, j))
            scale = norm(view(cols, :, j))
            overlap[id] = iszero(scale) ? 0.0 : norm(view(in_span, :, j)) / scale
        end
    end
    @assert maximum(overlap) <= 1 + 1e-10
    rank_by(x) = sort(ids; by=i -> (-x[i], i))
    return (; ids, leakage, overlap, by_leakage=rank_by(leakage), by_overlap=rank_by(overlap))
end

function choices(ranking)
    groups = [(name=:base, ids=Int[])]
    for (name, ids) in ((:leakage, ranking.by_leakage), (:overlap, ranking.by_overlap))
        for n in COUNTS
            push!(groups, (; name, ids=first(ids, n)))
        end
    end
    push!(groups, (name=:order, ids=first(ranking.ids, 16)))
    return groups
end

function write_ranking(io, branch, ranking)
    ranks(order) = Dict(id => i for (i, id) in enumerate(order))
    a, b = ranks(ranking.by_leakage), ranks(ranking.by_overlap)
    for id in ranking.ids
        row = (branch, id, ranking.leakage[id], ranking.overlap[id], a[id], b[id])
        println(io, join(row, ','))
    end
end

shortlist(groups) = unique(vcat(collect(probe_ids), (g.ids for g in groups)...))

function branch_fits(D, ids, groups, v, b, fit_io)
    which = owned(b)
    maps = Matrix{Float64}[]
    baseline = zeros(2)
    columns = Dict(id => i for (i, id) in enumerate(ids))
    for (idx, group) in pairs(groups)
        selected = [probe_ids...; group.ids]
        fit = weighted_rows(D[:, [columns[id] for id in selected]], v, which)
        idx == 1 && copyto!(baseline, fit.noise)
        for (j, mode) in enumerate(which)
            row = (b, group.name, length(group.ids), probe_ids[mode], fit.κ,
                fit.σmax, fit.σmin, fit.error, fit.noise[j], fit.noise[j]/baseline[j])
            println(fit_io, join(row, ','))
        end
        push!(maps, fit.K)
    end
    return (; groups, K=reduce(hcat, maps))
end

function compare_steps(io, b, ids, D, archived, v)
    base = weighted_rows(D[:, 1:4], v, owned(b))
    for (i, id) in enumerate(ids)
        d = view(D, :, i)
        old = view(archived, :, i)
        cosine = norm(base.Q' * (d ./ sqrt.(v))) / norm(d ./ sqrt.(v))
        leak = norm(base.K' * d)
        println(io, join((b, id, relative(d, old), leak, cosine), ','))
    end
end

# Freeze both selections from the archived calibration before fitting
# any of the new derivatives. No atmospheric images enter this step.
function rank_archive(caldir, scratch, folder)
    flat = wait_for(joinpath(scratch, "flat-amd.bin"))
    models = camera_models(caldir)
    n = length(flat.low)
    archived = read_image(joinpath(caldir, "interaction.fits"))
    @assert size(archived) == (n + length(flat.f), NMODES)
    open(joinpath(folder, "ranking.csv"), "w") do io
        println(io, "branch,id,leakage_nm_per_nm,overlap,leakage_rank,overlap_rank")
        for b in BRANCHES
            rows = b == :low ? (1:n) : (n+1:size(archived, 1))
            prior = view(archived, rows, :)
            v = pixel_noise(flat, b, models[b])
            ranking = screen_modes(prior, v, owned(b))
            write_ranking(io, b, ranking)
            groups = choices(ranking)
            ids = shortlist(groups)
            challenge = first(ranking.by_leakage)
            data = (; groups, challenge, ids, v, prior=prior[:, ids])
            publish(joinpath(scratch, "selection-$b.bin"), data)
        end
    end
end

function prepare_fits(reg, caldir, scratch, folder)
    open(joinpath(folder, "conditioning.csv"), "w") do fit_io
        open(joinpath(folder, "remeasured.csv"), "w") do step_io
            println(fit_io, "branch,selection,nuisance,mode,condition,max_singular,min_singular,max_identity_error,flat_sigma_nm,noise_gain")
            println(step_io, "branch,id,relative_change,leakage_nm_per_nm,overlap")
            for b in BRANCHES
                selection = wait_for(joinpath(scratch, "selection-$b.bin"))
                (; groups, challenge, ids, v, prior) = selection
                D = measure_directions(reg, caldir, scratch, b, ids)
                compare_steps(step_io, b, ids, D, prior, v)
                fit = branch_fits(D, ids, groups, v, b, fit_io)
                response = D[:, only(findall(==(challenge), ids))]
                publish(joinpath(scratch, "fit-$b.bin"), (; fit..., challenge, response))
                flush(fit_io)
            end
        end
    end
    @assert observation(reg.s, reg.s.flat) == deserialize(joinpath(scratch, "flat-amd.bin"))
end
