function check_predictions(scratch, folder)
    check_native(scratch, folder)
    open(joinpath(folder, "native-model.csv"), "w") do io
        println(io, "camera,backend,image,flux,max_derivative")
        for camera in (:low, :f, :u)
            sample(label) = deserialize(joinpath(scratch, "$label-model-$camera.bin"))
            cpu = sample("cpu")
            for label in ("cu", "amd")
                gpu = sample(label)
                image(s) = Float64.(s.images.base)
                raw = relative(image(gpu), image(cpu))
                flux = relative(sum(image(gpu)), sum(image(cpu)))
                derivative = maximum(relative(Float64.(gpu.D[:, j]), Float64.(cpu.D[:, j]))
                    for j in axes(cpu.D, 2))
                println(io, join((camera, label, raw, flux, derivative), ','))
                @assert max(raw, flux) < 1e-4
                @assert derivative < 0.01
            end
        end
    end
end

function check_recovery(folder; methods=METHODS)
    rows(label) = split.(readlines(joinpath(folder, "scores-$label.csv"))[2:end], ',')
    cpu = rows("cpu")
    expected = length(TEST) * 2 * length(methods) * (length(PREFIXES) + length(DRIFT_WIDTHS))
    @assert length(cpu) == expected == length(unique(row[1:5] for row in cpu))
    open(joinpath(folder, "parity.csv"), "w") do io
        println(io, "backend,rows,max_clean_delta_nm,max_scaled_delta,max_projection_error")
        for label in ("cpu", "cu", "amd")
            data = rows(label)
            @assert length(data) == expected
            clean = scaled = projection = 0.0
            for (row, ref) in zip(data, cpu)
                @assert row[1:6] == ref[1:6]
                for k in 7:11
                    a, b = parse(Float64, row[k]), parse(Float64, ref[k])
                    @assert isfinite(a) && isfinite(b)
                    @assert (a <= TARGET_NM) == (b <= TARGET_NM)
                    k == 7 && (clean = max(clean, abs(a-b)))
                    scaled = max(scaled, abs(a-b) / max(0.1, b))
                end
                projection = max(projection, parse(Float64, row[13]))
            end
            println(io, join((label, expected, clean, scaled, projection), ','))
            @assert scaled < 1e-3
        end
    end
end

# Check the large false signal by solving directly on the pixels, without
# temporal compression, Float32 projection or a detector draw.
function direct_check(scratch, caldir, folder)
    models = cameras((; low=read_image(joinpath(caldir, "low-flat.fits"))); peak=1000)
    seed = first(TEST)
    data = deserialize(joinpath(scratch, "cycle-$seed-1.bin"))
    open(joinpath(folder, "direct.csv"), "w") do io
        println(io, "camera,kind,backend,truth_nm,direct_nm,null_nm,difference_nm,float32_delta_nm,widened_delta_nm")
        for branch in (:low, :scc)
            d = data[branch]
            m = models[branch]
            flatten(x) = vec(permutedims(Float64.(x)))
            image(x) = branch == :low ? reduce(vcat, flatten.(x)) : flatten(x[1]) - flatten(x[2])
            v = variance.(d.pred, Ref(m))
            σ = sqrt.(branch == :low ? reduce(vcat, flatten.(v)) : flatten(sum(v)))
            for kind in (:fixed, :drift)
                columns, g = functional(branch, kind, 0.02)
                ref = image(d.pred)
                Y = hcat(image(d[kind]) - ref, image(d.base) - ref, image(d[kind]) - image(d.base))
                X = (d.estimated[:, columns] ./ σ) \ (Y ./ σ)
                recovered, null, difference = g' * X
                @assert isapprox(recovered - null, difference; atol=1e-9)
                for label in ("cpu", "cu", "amd")
                    result = deserialize(joinpath(scratch, "projection-$label-$seed-1-$branch.bin"))
                    function delta(block)
                        fit = window_fit([block], branch, kind, 0.02)
                        return max(abs(fit.clean - recovered), abs(last(fit.null) - null))
                    end
                    wide = delta(result.telemetry)
                    @assert wide < 1e-3
                    row = (branch, kind, label, truth(branch, kind, 0.02), recovered, null,
                        difference, delta(result.telemetry32), wide)
                    println(io, join(row, ','))
                end
            end
        end
    end
end

function check_precision(scratch, folder)
    open(joinpath(folder, "precision.csv"), "w") do io
        println(io, "backend,camera,kind,max_clean_delta_nm,max_null_delta_nm,max_noisy_delta_nm")
        for label in ("cpu", "cu", "amd"), branch in (:low, :scc), kind in (:fixed, :drift)
            clean = null = noisy = 0.0
            for seed in TEST
                data = [deserialize(joinpath(scratch, "projection-$label-$seed-$i-$branch.bin"))
                    for i in 1:BLOCKS]
                for width in (kind == :fixed ? PREFIXES : DRIFT_WIDTHS)
                    for t in width:(kind == :fixed ? width : BLOCKS)
                        time_s = (phase_offset(seed) + t * SAMPLES) * period_s
                        window = view(data, t-width+1:t)
                        fit(key) = window_fit([b[key] for b in window], branch, kind, time_s)
                        a, b = fit(:telemetry), fit(:telemetry32)
                        clean = max(clean, abs(a.clean - b.clean))
                        null = max(null, abs(last(a.null) - last(b.null)))
                        noisy = max(noisy, maximum(abs, a.noisy - b.noisy))
                    end
                end
            end
            println(io, join((label, branch, kind, clean, null, noisy), ','))
        end
    end
end
