# Differentiate at corrected training screens only. Use the same poke
# amplitude as the archived flat response. Columns have units of image/nm.
function corrected_response(reg, fields, scratch)
    h = reg.s.recipe["poke_m"] * 1e9
    times = 1:10:40
    data = zeros(length(measurement(observation(reg.s, reg.s.flat))), size(fields, 2))
    for seed in calibration_tracks
        frames = fetch_track(scratch, seed)
        for t in times, j in axes(fields, 2)
            δ = reshape(view(fields, :, j), size(frames[t]))
            sample(x) = measurement(observation(reg.s, Float32.(frames[t] .+ x .* δ)))
            data[:, j] .+= (Float64.(sample(h)) .- sample(-h)) ./ (2h)
        end
        println("probed ", seed)
        flush(stdout)
    end
    return data ./ (length(times) * length(calibration_tracks))
end

function paired_maps(D, nlow)
    # Each camera fits both branches to reject the other two directions.
    inverse(A, rows) = permutedims(pinv(A; rtol=1e-4)[rows, :])
    return (; low=inverse(D[1:nlow, :], 1:2), scc=inverse(D[nlow+1:end, :], 3:4))
end

function calibrate_pairs(reg, caldir, scratch, folder)
    fields = directions(reg, caldir, probe_ids)
    flat = FITS(joinpath(caldir, "interaction.fits")) do file
        Float64.(read(file[1], :, 1:maximum(probe_ids))[:, collect(probe_ids)])
    end
    corrected = corrected_response(reg, fields, scratch)
    p = length(graph_output(reg.s.llowfs, :intensity))
    maps = (; flat=paired_maps(flat, p), corrected=paired_maps(corrected, p))
    open(joinpath(folder, "responses.csv"), "w") do io
        println(io, "camera,condition_flat,condition_corrected,change,flat_error,corrected_error")
        for (name, rows, owned) in ((:low, 1:p, 1:2), (:scc, p+1:size(flat, 1), 3:4))
            A, D = flat[rows, :], corrected[rows, :]
            ideal = Matrix{Float64}(I, 4, 4)[owned, :]
            residual(K, M) = relative(K' * M, ideal)
            e1 = residual(maps.flat[name], A)
            e2 = residual(maps.corrected[name], D)
            println(io, join((name, cond(A), cond(D), relative(D, A), e1, e2), ','))
            @assert max(e1, e2) < 1e-6
        end
    end
    serialize(joinpath(scratch, "maps.bin"), maps)
end
