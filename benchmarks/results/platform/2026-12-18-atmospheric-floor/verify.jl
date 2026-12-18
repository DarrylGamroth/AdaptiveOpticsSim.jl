function verify_native(scratch, folder)
    open(joinpath(folder, "native.csv"), "w") do io
        println(io, "backend,seed,tile,sample,mode,arm,image,flux,sign_difference")
        for (seed, tile, k) in ANCHORS, arm in ARMS
            sample(label) = map(x -> Float64.(x),
                deserialize(joinpath(scratch, "$label-$seed-$arm.bin")))
            cpu = sample("cpu")
            for label in ("cu", "amd")
                gpu = sample(label)
                image = maximum(s -> relative(gpu[s], cpu[s]), SIDES)
                flux = maximum(s -> relative(sum(gpu[s]), sum(cpu[s])), SIDES)
                signed = relative(gpu.plus - gpu.minus, cpu.plus - cpu.minus)
                row = (label, seed, tile, k, probe_ids[mod1(tile, 4)], arm, image, flux, signed)
                println(io, join(row, ','))
                @assert max(image, flux) < 1e-4 && signed < 0.01
            end
        end
    end
end

function verify_fits(fits, folder)
    open(joinpath(folder, "conditioning.csv"), "w") do io
        println(io, "branch,ordinary_condition,probe_condition,m1_nm,m2_nm,m29_nm,m30_nm")
        for b in (:low, :scc)
            x = fits[b]
            println(io, join((b, x.unprobed.κ, x.probed.κ, x.check...), ','))
            i = b == :low ? 1 : 3
            @assert abs(x.check[i] - (i == 1 ? 0.1 : -0.1)) < ERROR_GOAL
        end
    end
end

function verify_floor(scratch, folder)
    read_rows(dir, key, label) = split.(readlines(joinpath(dir, "$key-$label.csv"))[2:end], ',')
    trace = read_rows(folder, "trace", "cpu")
    reference = read_rows(folder, "floor", "cpu")
    expected = sum(length(timing_grid(b, p)) for b in (:low, :scc), p in (false, true))
    @assert length(reference) == expected == length(unique(r[1:9] for r in reference))
    @assert length(trace) == expected * length(FLOOR_SEEDS) * ROTATIONS * length(probe_ids)
    open(joinpath(folder, "parity.csv"), "w") do io
        println(io, "label,schedules,signed_rows,max_rms_delta_nm,max_signed_delta_nm,relative_projection")
        for label in ("cpu", "cu", "amd")
            scores = read_rows(folder, "floor", label)
            estimates = read_rows(label == "cpu" ? folder : scratch, "trace", label)
            @assert length(scores) == expected && length(trace) == length(estimates)
            delta(a, b, cols) = maximum(i -> abs(parse(Float64, a[i])-parse(Float64, b[i])), cols)
            rms = signed = 0.0
            for (a, b) in zip(scores, reference)
                @assert a[1:9] == b[1:9] && a[end] == b[end]
                rms = max(rms, delta(a, b, 10:17))
            end
            for (a, b) in zip(estimates, trace)
                @assert a[1:11] == b[1:11]
                signed = max(signed, delta(a, b, 12:16))
            end
            err = maximum(t -> t.maximum_error, projected_tracks(scratch, label))
            println(io, join((label, expected, length(trace), rms, signed, err), ','))
            @assert max(rms, signed) < 1e-6 && err < 1e-9
        end
    end
end

# Independent check on a whole rotation. Integrate pixels first, with
# explicit contiguous windows for the two reference readout schedules.
function verify_pixels(scratch, folder, fits)
    seed = first(FLOOR_SEEDS)
    slots = [deserialize(joinpath(scratch, "points-cpu-$seed-$i.bin")) for i in 1:4]
    low, scc = zeros(4), zeros(4)
    for i in 1:4
        batch = deserialize(joinpath(scratch, "images-$seed-$i.bin"))
        function exposure(arm, side, indices)
            image = view(batch[arm][side], :, indices)
            flat = fits.calibration[arm][i][side].image
            return vec(sum(Float64, image; dims=2)) ./ length(indices) .- pixels(flat)
        end
        early = [t for t in 1:80 if mod1(t, 8) <= 4]
        y = exposure(:low, :plus, early) - exposure(:low, :minus, early .+ 4)
        low .+= fits.low.probed.blocks[i]' * (y ./ 5)
        plus = exposure(:f, :plus, 1:20) - exposure(:u, :plus, 21:40)
        minus = exposure(:f, :minus, 41:60) - exposure(:u, :minus, 61:80)
        scc .+= fits.scc.probed.blocks[i]' * ((plus - minus) ./ 5)
    end
    open(joinpath(folder, "pixel-check.csv"), "w") do io
        println(io, "branch,seed,mode,pixels_first_nm,project_first_nm")
        for (branch, x, width) in ((:low, low, 4), (:scc, scc, 20))
            row = only(r for r in timing_grid(branch, true)
                if r.sampling == :continuous && r.e == width && r.d == r.h + width)
            y = timed_estimate(slots, branch, true, row, false, false)
            for i in eachindex(x)
                println(io, join((branch, seed, probe_ids[i], x[i], y[i]), ','))
            end
            @assert maximum(abs, x - y) < 1e-6
        end
    end
end

# Evaluate the effect of native rendering differences after the same
# inverse. Each seed contributes only one of the four probe directions.
function verify_native_modes(scratch, folder, fits)
    function discrepancy(label, seed, arm, side)
        image(b) = deserialize(joinpath(scratch, "$b-$seed-$arm.bin"))[side]
        return Float64.(image(label)) - image("cpu")
    end
    open(joinpath(folder, "native-modes.csv"), "w") do io
        println(io, "backend,seed,probe_mode,branch,output_mode,ordinary_delta_nm,probe_block_delta_nm")
        for (seed, tile, _) in ANCHORS, b in (:low, :scc), label in ("cu", "amd")
            i = mod1(tile, 4)
            function diff(side)
                delta(arm) = discrepancy(label, seed, arm, side)
                return b == :low ? delta(:low) : delta(:f) - delta(:u)
            end
            ordinary = only(fits[b].unprobed.blocks)' * diff(:zero)
            probe = fits[b].probed.blocks[i]' * ((diff(:plus) - diff(:minus)) ./ (2PROBE_NM))
            @assert all(isfinite, ordinary) && all(isfinite, probe)
            for j in eachindex(probe_ids)
                row = (label, seed, probe_ids[i], b, probe_ids[j], ordinary[j], probe[j])
                println(io, join(row, ','))
            end
        end
    end
end

# The ordinary fit can extrapolate far beyond the actual pupil RMS.
# Check its sign and scale on the same small, known flat injection.
function verify_ordinary(reg, caldir, fits, folder)
    fields = directions(reg, caldir, probe_ids)
    x = [0.1, 0.0, -0.1, 0.0]
    shifted = Float32.(reg.s.flat .+ reshape(fields * x, size(reg.s.flat)))
    function difference(a)
        image = frame(reg.s, camera_for(reg.s, a), shifted)
        return pixels(Float64.(image) - fits.base[a].image)
    end
    open(joinpath(folder, "ordinary-flat.csv"), "w") do io
        println(io, "branch,m1_nm,m2_nm,m29_nm,m30_nm")
        for b in (:low, :scc)
            y = b == :low ? difference(:low) : difference(:f) - difference(:u)
            result = only(fits[b].unprobed.blocks)' * y
            println(io, join((b, result...), ','))
            i = b == :low ? 1 : 3
            @assert abs(result[i] - x[i]) < ERROR_GOAL
        end
    end
end
