# Keep the per-trial tables in scratch. Aggregate detector realizations
# within each atmospheric seed, never across seeds or across modes.
function groups(path, cols)
    data = Dict{String,Vector{Vector{Float64}}}()
    for line in Iterators.drop(eachline(path), 1)
        row = split(line, ',')
        key = join(row[cols], ',')
        numbers = [x == "missing" ? NaN : parse(Float64, x) for x in row[last(cols)+1:end]]
        push!(get!(data, key, Vector{Float64}[]), numbers)
    end
    return data
end

function summarize(scratch, folder)
    open(joinpath(folder, "windows.csv"), "w") do windows
        open(joinpath(folder, "harmonics.csv"), "w") do harmonics
            prefix = "backend,source,seed,model,kind,camera,output"
            println(windows, prefix, ",width,delay_ms,count,trials,rms_nm,relative,max_arithmetic")
            println(harmonics, prefix, ",trials,mean_static_nm,mean_sin_nm,mean_cos_nm,rms_per_peak")
            for (label, source) in (("cpu", "cu"), ("cu", "cu"), ("amd", "cu"), ("amd", "amd"))
                path(kind) = joinpath(scratch, "$kind-$label-$source.csv")
                data = groups(path("windows"), [1, 2, 4, 5, 6, 7, 8, 9])
                for key in sort!(collect(keys(data)))
                    rows = data[key]
                    e = sqrt(mean(r -> r[1]^2, rows))
                    ratio = sqrt(mean(r -> r[2]^2, rows))
                    arithmetic = maximum(last, rows)
                    row = (label, source, key, length(rows), e, isnan(ratio) ? missing : ratio, arithmetic)
                    println(windows, join(row, ','))
                end
                fits = groups(path("harmonics"), [1, 2, 4, 5, 6])
                for key in sort!(collect(keys(fits)))
                    rows = fits[key]
                    e = sqrt(mean(r -> last(r)^2, rows))
                    row = (label, source, key, length(rows), mean(rows)[1:3]..., e)
                    println(harmonics, join(row, ','))
                end
            end
        end
    end
end
