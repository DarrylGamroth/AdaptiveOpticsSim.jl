# Compare signal and null scores on common inputs. The relative error of
# a nearly perfect fit is ill-conditioned, so also check absolute nm.
function validate_scores(folder)
    rows(label) = split.(readlines(joinpath(folder, "recovery-$label.csv"))[2:end], ',')
    cpu = rows("cpu")
    expected = length(SKY_SEEDS) * 2 * length(RESPONSES) * (2length(LEVELS)-1) * 2
    @assert length(cpu) == expected == length(unique(row[1:6] for row in cpu))
    open(joinpath(folder, "parity.csv"), "w") do io
        println(io, "backend,rows,max_clean_change_nm,max_scaled_change,max_arithmetic")
        for backend in ("cpu", "cu", "amd")
            data = rows(backend)
            @assert length(data) == expected
            clean = scaled = arithmetic = 0.0
            for (x, y) in zip(data, cpu)
                @assert x[1:6] == y[1:6]
                err, ref = parse(Float64, x[10]), parse(Float64, y[10])
                @assert (err <= 0.005) == (ref <= 0.005)
                if x[4] == "clean"
                    clean = max(clean, abs(err - ref))
                end
                scaled = max(scaled, abs(err - ref) / max(ref, 0.1))
                arithmetic = max(arithmetic, parse(Float64, x[12]))
            end
            @assert scaled < 1e-3
            println(io, join((backend, length(data), clean, scaled, arithmetic), ','))
        end
    end
end
