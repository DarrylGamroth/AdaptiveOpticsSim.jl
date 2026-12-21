read_table(path) = split.(readlines(path)[2:end], ',')

function grouped_signals(path)
    Key = Tuple{Int, Int, Symbol, Int}
    groups = Dict{Key, Array{Float64, 3}}()
    for row in read_table(path)
        seed, r, k = parse.(Int, row[1:3])
        key = (seed, r, Symbol(row[4]), parse(Int, row[5]))
        x = get!(groups, key) do
            fill(NaN, 2, length(SCALES), STRATA)
        end
        i = findfirst(==(parse(Float64, row[6])), SCALES)
        @assert isnan(x[1, i, k])
        x[:, i, k] = parse.(Float64, row[7:8])
    end
    @assert length(groups) == length(FLOOR_SEEDS) * ROTATIONS *
        length(BRANCHES) * length(probe_ids)
    @assert all(x -> all(isfinite, x), values(groups))
    return groups
end

const COMPONENTS = (:plus, :minus, :odd, :even, :linear, :odd_excess, :nonlinear,
    :step_change, :slope_change, :curvature_change)

function components_at(x, scale)
    pair = scale == 1.0 ? x.full : x.half
    terms = partition_response(pair, scale, x.linear)
    return [terms..., x.step_change, x.slope_change, x.curvature_change]
end

function score_windows(folder)
    groups = grouped_signals(joinpath(folder, "signed-cpu.csv"))
    fields = join(string.(COMPONENTS) .* "_nm", ',')
    open(joinpath(folder, "windows.csv"), "w") do io
        println(io, "seed,rotation,branch,mode,scale,sampling,", fields)
        for key in sort!(collect(keys(groups)))
            responses = map(response_terms, eachslice(groups[key]; dims=3))
            for scale in (1.0, 0.5)
                samples = stack(x -> components_at(x, scale), responses)
                for (name, ks) in ((:all, 1:STRATA), (:odd, 1:2:STRATA), (:even, 2:2:STRATA))
                    v = vec(mean(view(samples, :, ks); dims=2))
                    @assert abs(v[1] - v[5] - v[7]) < 1e-9
                    @assert abs(v[2] - v[4] + v[3]) < 1e-9
                    println(io, join((key..., scale, name, v...), ','))
                end
            end
        end
    end
end

function summarize_response(folder)
    rows = read_table(joinpath(folder, "windows.csv"))
    fields = join(string.(COMPONENTS) .* "_nm", ',')
    open(joinpath(folder, "summary.csv"), "w") do io
        println(io, "branch,mode,scale,sampling,", fields)
        for branch in BRANCHES, mode in probe_ids, scale in (1.0, 0.5),
                sampling in ("all", "odd", "even")
            key = [string(branch), string(mode), string(scale), sampling]
            data = [parse.(Float64, row[7:end]) for row in rows if row[3:6] == key]
            @assert length(data) == length(FLOOR_SEEDS) * ROTATIONS
            scores = sqrt.(vec(mean(abs2, stack(data); dims=2)))
            @assert all(isfinite, scores)
            println(io, join((key..., scores...), ','))
        end
    end
end
