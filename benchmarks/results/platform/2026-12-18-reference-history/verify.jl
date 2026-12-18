function check_images(folder)
    rows(label) = split.(readlines(joinpath(folder, "images-$label.csv"))[2:end], ',')
    ref = rows("cpu")
    n = length(TEST) * BLOCKS * 2 * length(PREDICTORS)
    @assert length(ref) == n == length(unique(row[1:4] for row in ref))
    open(joinpath(folder, "image-parity.csv"), "w") do io
        println(io, "backend,count,max_relative_error")
        for label in ("cu", "amd")
            data = rows(label)
            @assert length(data) == n
            delta = 0.0
            for (x, y) in zip(data, ref)
                @assert x[1:4] == y[1:4]
                for k in 5:6
                    delta = max(delta, abs(parse(Float64, x[k]) / parse(Float64, y[k]) - 1))
                end
            end
            @assert delta < 1e-9
            println(io, join((label, n, delta), ','))
        end
    end
end

# A synthetic reference shifts both zero and injected estimates by exactly
# the same amount. Verify this on signed estimates before pooling RMS.
function check_nulls(folder)
    for label in ("cpu", "cu", "amd")
        path = joinpath(folder, "estimates-$label.csv")
        rows = split.(readlines(path)[2:end], ',')
        key(row) = (row[1], row[2], row[4], row[5], row[6])
        matched = Dict(key(row) => row for row in rows if row[3] == "matched")
        @assert length(rows) == length(matched) * length(REFERENCES)
        for row in rows
            ref = matched[key(row)]
            @assert row[7] == ref[7]
            for col in (8, 10)
                corrected = parse(Float64, row[col]) - parse(Float64, row[9])
                @assert abs(corrected - parse(Float64, ref[col])) < 1e-8
            end
        end
    end
end
