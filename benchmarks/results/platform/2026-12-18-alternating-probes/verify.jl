function check_probe_images(scratch, folder)
    open(joinpath(folder, "native.csv"), "w") do io
        println(io, "arm,backend,image,flux,static_difference,drift_difference,sign_difference")
        for arm in (:low, :f, :u)
            sample(label) = deserialize(joinpath(scratch, "$label-$arm.bin"))
            cpu = sample("cpu")
            for label in ("cu", "amd")
                gpu = sample(label)
                sides = (:plus, :minus)
                image(x, side, name) = Float64.(x[side][name])
                error(f) = relative(f(gpu), f(cpu))
                raw = maximum(error(x -> image(x, s, k)) for s in sides, k in CASES)
                flux = maximum(error(x -> sum(image(x, s, k))) for s in sides, k in CASES)
                diff(k) = maximum(error(x -> image(x, s, k) - image(x, s, :base)) for s in sides)
                signed = maximum(error(x -> image(x, :plus, k) - image(x, :minus, k)) for k in CASES)
                row = (arm, label, raw, flux, diff(:fixed), diff(:drift), signed)
                println(io, join(row, ','))
                @assert max(raw, flux) < 1e-4
                @assert max(diff(:fixed), diff(:drift), signed) < 0.01
            end
        end
    end
end

function check_probe_scores(folder)
    rows(name, label) = split.(readlines(joinpath(folder, "$name-$label.csv"))[2:end], ',')
    cpu = rows("scores", "cpu")
    expected = length(SKIES) * 2 * length(ORDERS) * 7
    @assert length(cpu) == expected == length(unique(r[1:5] for r in cpu))
    open(joinpath(folder, "parity.csv"), "w") do io
        println(io, "backend,rows,max_clean_delta_nm,max_scaled_delta,max_projection_error,max_flat_error_nm")
        for label in ("cpu", "cu", "amd")
            scores = rows("scores", label)
            @assert length(scores) == expected
            clean = scaled = projection = flat = 0.0
            for (row, ref) in zip(scores, cpu)
                @assert row[1:6] == ref[1:6]
                for k in 7:12
                    a, b = parse(Float64, row[k]), parse(Float64, ref[k])
                    @assert (a <= TARGET_NM) == (b <= TARGET_NM)
                    scaled = max(scaled, abs(a - b) / max(1, abs(b)))
                end
                projection = max(projection, parse(Float64, row[14]))
                if row[4] == "fixed"
                    flat = max(flat, parse(Float64, row[15]))
                end
            end
            traces = rows("estimates", label)
            reference = rows("estimates", "cpu")
            @assert length(traces) == length(reference) == 13 * length(SKIES) * 2 * length(ORDERS)
            for (row, ref) in zip(traces, reference)
                @assert row[1:7] == ref[1:7]
                for k in 8:10
                    a, b = parse(Float64, row[k]), parse(Float64, ref[k])
                    scaled = max(scaled, abs(a - b) / max(1, abs(b)))
                    k < 10 && (clean = max(clean, abs(a - b)))
                end
            end
            println(io, join((label, expected, clean, scaled, projection, flat), ','))
            @assert clean < TARGET_NM && scaled < 1e-3 && projection < 1e-3
        end
    end
end
