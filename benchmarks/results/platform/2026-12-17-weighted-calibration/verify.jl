function check_native(scratch, folder)
    open(joinpath(folder, "native.csv"), "w") do io
        println(io, "camera,backend,image,flux,static_difference,drift_difference,max_derivative")
        for camera in (:low, :f, :u)
            sample(label) = deserialize(joinpath(scratch, "$label-$camera.bin"))
            cpu = sample("cpu")
            for label in ("cu", "amd")
                gpu = sample(label)
                image(s, k) = Float64.(s.images[k])
                delta(s, k) = image(s, k) - image(s, :base)
                diff(k) = relative(delta(gpu, k), delta(cpu, k))
                names = keys(cpu.images)
                raw = maximum(relative(image(gpu, k), image(cpu, k)) for k in names)
                flux = maximum(relative(sum(image(gpu, k)), sum(image(cpu, k))) for k in names)
                derivative = maximum(relative(Float64.(gpu.D[:, j]), Float64.(cpu.D[:, j]))
                    for j in axes(cpu.D, 2))
                row = (camera, label, raw, flux, diff(:fixed), diff(:drift), derivative)
                println(io, join(row, ','))
                @assert max(raw, flux) < 1e-4
                @assert max(diff(:fixed), diff(:drift), derivative) < 0.01
            end
        end
    end
end

function check_scores(folder)
    rows(label) = split.(readlines(joinpath(folder, "scores-$label.csv"))[2:end], ',')
    cpu = rows("cpu")
    expected = length(SEEDS) * 2 * length(PEAKS) * length(ESTIMATORS) *
        (length(STATIC_WIDTHS) + length(DRIFT_WIDTHS))
    @assert length(cpu) == expected == length(unique(row[1:6] for row in cpu))
    open(joinpath(folder, "parity.csv"), "w") do io
        println(io, "backend,rows,max_clean_delta_nm,max_scaled_delta,max_projection_error")
        for label in ("cpu", "cu", "amd")
            data = rows(label)
            @assert length(data) == expected
            clean = scaled = projection = 0.0
            for (row, ref) in zip(data, cpu)
                @assert row[1:7] == ref[1:7]
                for k in 8:11
                    a, b = parse(Float64, row[k]), parse(Float64, ref[k])
                    @assert isfinite(a) && isfinite(b)
                    @assert (a <= TARGET_NM) == (b <= TARGET_NM)
                    k == 8 && (clean = max(clean, abs(a-b)))
                    scaled = max(scaled, abs(a-b) / max(0.1, b))
                end
                projection = max(projection, parse(Float64, row[13]))
            end
            println(io, join((label, expected, clean, scaled, projection), ','))
            @assert scaled < 1e-3
        end
    end
end

function check_accumulation(folder)
    rows(label) = split.(readlines(joinpath(folder, "accumulated-$label.csv"))[2:end], ',')
    cpu = rows("cpu")
    expected = length(SEEDS) * 2 * length(PEAKS) * length(DURATIONS_S)
    @assert length(cpu) == expected == length(unique(row[1:4] for row in cpu))
    open(joinpath(folder, "accumulation-parity.csv"), "w") do io
        println(io, "backend,rows,max_rms_delta_nm,max_projection_error")
        for label in ("cpu", "cu", "amd")
            data = rows(label)
            @assert length(data) == expected
            delta = projection = 0.0
            for (row, ref) in zip(data, cpu)
                @assert row[1:4] == ref[1:4]
                a, b = parse(Float64, row[6]), parse(Float64, ref[6])
                @assert (a <= TARGET_NM) == (b <= TARGET_NM)
                delta = max(delta, abs(a-b))
                projection = max(projection, parse(Float64, row[7]))
            end
            println(io, join((label, expected, delta, projection), ','))
            @assert delta < 1e-4
        end
    end
end
