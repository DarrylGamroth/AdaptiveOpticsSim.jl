read_table(path) = split.(readlines(path)[2:end], ',')

function compare_projections(folder, source)
    read_estimates(label) = read_table(joinpath(folder, "estimates-$label.csv"))
    cpu = read_estimates("cpu")
    gpu = read_estimates(source)
    expected = length(FLOOR_SEEDS) * ROTATIONS * (STRATA + 1) * length(BRANCHES) * length(probe_ids)
    @assert length(cpu) == length(gpu) == expected
    @assert length(unique(Tuple(row[1:6]) for row in cpu)) == expected
    max_delta = max_relative = 0.0
    for (x, y) in zip(cpu, gpu)
        @assert x[1:7] == y[1:7]
        for i in 8:11
            max_delta = max(max_delta, abs(parse(Float64, x[i]) - parse(Float64, y[i])))
        end
        max_relative = max(max_relative, parse(Float64, y[12]))
    end
    @assert max_delta < 1e-6 && max_relative < 1e-9
    open(joinpath(folder, "parity.csv"), "w") do io
        println(io, "backend,rows,max_delta_nm,max_relative_projection")
        println(io, join((source, expected, max_delta, max_relative), ','))
    end
end

# Full-duty matched estimates already integrate all sample times equally.
function prior_estimates(path)
    result = Dict{Tuple{Int, Int, Symbol, Int}, Float64}()
    for row in read_table(joinpath(path, "trace-cpu.csv"))
        row[2:5] == ["ordinary", "continuous", "false", "0.5"] || continue
        row[1] == "scc" && row[6] != "0.5" && continue
        key = (parse(Int, row[9]), parse(Int, row[10]), Symbol(row[1]), parse(Int, row[11]))
        @assert !haskey(result, key)
        result[key] = parse(Float64, row[13])
    end
    return result
end

function window_scores(folder, prior)
    old = prior_estimates(prior)
    estimates = read_table(joinpath(folder, "estimates-cpu.csv"))
    groups = Dict{Tuple{Int, Int, Symbol, Int}, Matrix{Float64}}()
    for row in estimates
        seed, r, k = parse.(Int, row[1:3])
        key = (seed, r, Symbol(row[5]), parse(Int, row[6]))
        values = get!(groups, key) do
            fill(NaN, 5, STRATA + 1)
        end
        values[:, k+1] = parse.(Float64, row[7:11])
    end
    @assert keys(groups) == keys(old)
    open(joinpath(folder, "windows.csv"), "w") do io
        println(io, "seed,rotation,branch,mode,sampling,pupil_nm,$TERMS_HEADER,prior_full_nm")
        for key in sort!(collect(keys(groups)))
            scores = groups[key]
            @assert all(isfinite, scores)
            for (name, cols) in ((:sampled, 2:STRATA+1), (:odd, 2:2:STRATA),
                    (:even, 3:2:STRATA+1), (:mean_opd, 1:1))
                result = vec(mean(view(scores, :, cols); dims=2))
                println(io, join((key..., name, result..., old[key]), ','))
            end
        end
    end
end

# Contributions need not be independent. The signed products with
# the total include their covariance and add to one even with cancellation.
function attribution(columns)
    pupil, modal, other, mixed, full, prior = eachcol(columns)
    rms(x) = sqrt(mean(abs2, x))
    @assert norm(modal + other + mixed - full, Inf) < 1e-7
    share(x) = dot(x, full) / dot(full, full)
    return (rms(pupil), rms(modal), rms(other), rms(mixed), rms(full),
        rms(modal - pupil), share(modal), share(other), share(mixed),
        rms(prior), rms(full - prior))
end

function summarize(folder)
    rows = read_table(joinpath(folder, "windows.csv"))
    open(joinpath(folder, "summary.csv"), "w") do io
        println(io, "branch,mode,sampling,pupil_nm,$TERMS_HEADER,modal_error_nm,modal_share,other_share,mixed_share,prior_nm,prior_delta_nm")
        for branch in BRANCHES, mode in probe_ids, sampling in ("sampled", "odd", "even", "mean_opd")
            selected = [parse.(Float64, r[6:11]) for r in rows
                if r[3:5] == [string(branch), string(mode), sampling]]
            @assert length(selected) == length(FLOOR_SEEDS) * ROTATIONS
            scores = attribution(stack(selected; dims=1))
            @assert all(isfinite, scores)
            println(io, join((branch, mode, sampling, scores...), ','))
        end
    end
end
