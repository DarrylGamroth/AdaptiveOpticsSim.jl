function optical_errors(folder, scratch, label, counts)
    images(backend, n) = deserialize(joinpath(scratch, "images-$backend-$n.bin"))
    open(joinpath(folder, "images-$label.csv"), "w") do io
        println(io, "case,channel,image_error,flux_error")
        for n in counts
            ref, got = images("cpu", n), images(label, n)
            for channel in (:low, :f, :u, :difference)
                value(x) = channel === :difference ? x.f - x.u : getproperty(x, channel)
                x, y = Float64.(value(got)), Float64.(value(ref))
                e, f = relative(x, y), relative(sum(x), sum(y))
                println(io, join((n, channel, e, f), ','))
                channel === :difference || @assert max(e, f) < 1e-4
            end
        end
    end
end

function derivative_errors(folder, scratch, label, data, p, indices)
    open(joinpath(folder, "half-$label.csv"), "w") do io
        println(io, "mode,low_error,scc_error")
        for j in indices
            v = deserialize(joinpath(scratch, "half-$label-$j.bin"))
            error(rows) = relative(Float64.(v[rows]), Float64.(data[rows, j]))
            println(io, join((j, error(1:p), error(p+1:size(data, 1))), ','))
        end
    end
end

function recovery(folder, scratch, label, caldir, basis, sizes)
    samples = open(joinpath(scratch, "holdouts-$label.bin")) do io
        deserialize(io) # flat already subtracted from each observation
        [deserialize(io) for _ in Iterators.takewhile(_ -> !eof(io), Iterators.countfrom(1))]
    end
    open(joinpath(folder, "recovery-$label.csv"), "w") do io
        println(io, "total,trial,nm,modal_error,opd_error,low_error,scc_error,estimate_nm")
        for n in sizes
            maps = cal_maps(caldir, n - 28)
            low = axes(maps.low, 2)
            high = length(low)+1:n
            pupil = view(basis.opd, :, 1:n)
            for x in samples
                x.n == n || continue
                a = apply_maps(maps, x.y)
                metric(rows) = isempty(rows) ? 0.0 : relative(a[rows], x.a[rows])
                println(io, join((n, x.i, x.amplitude, relative(a, x.a),
                    relative(pupil * a, pupil * x.a), metric(low), metric(high),
                    maximum(abs, a)), ','))
            end
        end
    end
end

# Replay identical flat-subtracted intensities. One set is a weak probe,
# the other a residual measured after closing the upstream fast loop.
function map_errors(device, folder, scratch, label, caldir, sizes)
    images(n) = measurement(deserialize(joinpath(scratch, "images-cpu-$n.bin")))
    flat = images(0)
    open(joinpath(folder, "maps-$label.csv"), "w") do io
        println(io, "total,case,branch,relative_to_float64,peak_nm")
        for n in sizes
            maps = cal_maps(caldir, n - 28)
            p = size(maps.low, 1)
            for key in (1411, "screen")
                y = images(key) - flat
                for (name, A, rows) in (("low", maps.low, 1:p), ("scc", maps.high, p+1:length(y)))
                    isempty(A) && continue
                    ref = transpose(Float64.(A)) * Float64.(y[rows])
                    value = Array(transpose(device(A)) * device(y[rows]))
                    err = relative(value, ref)
                    println(io, join((n, key, name, err, maximum(abs, value)), ','))
                    @assert err < 1e-3
                end
            end
            GC.gc()
        end
    end
end

function common_challenges(folder, scratch, label, caldir, reg, basis)
    image(key) = measurement(deserialize(joinpath(scratch, "images-$label-$key.bin")))
    flat = image(0)
    open(joinpath(folder, "challenge-$label.csv"), "w") do io
        println(io, "total,modal_error,opd_error")
        for n in (28, 156, 540, 1411)
            a = challenge(reg, basis, n).a
            estimate = apply_maps(cal_maps(caldir, n-28), image(n) - flat)
            P = view(basis.opd, :, 1:n)
            println(io, join((n, relative(estimate, a), relative(P * estimate, P * a)), ','))
        end
    end
end

# Best possible linear correction of each input, with a perfectly known
# wavefront, unconstrained authority and no delay. QR avoids squaring the
# condition number. Prefixes share the same orthogonalization.
function projection_bound(folder, basis, frames, support, sizes)
    X = Float64.(reduce(hcat, (frame[support] for frame in frames))) .* 1e9
    X .-= mean(X; dims=1)
    Q = qr!(Float64.(basis.opd)).Q
    lmul!(adjoint(Q), X)
    open(joinpath(folder, "projection.csv"), "w") do io
        println(io, "total,mean_rms_nm,max_rms_nm")
        for n in sizes
            rms = sqrt.(sum(abs2, view(X, n+1:size(X, 1), :); dims=1) ./ size(X, 1))
            println(io, join((n, mean(rms), maximum(rms)), ','))
        end
    end
end

# Use the same broad draw for every prefix. Subtract the in-band linear
# model before applying the map to isolate out-of-band linear aliasing.
function aliasing(folder, scratch, caldir, basis, sizes)
    n = last(sizes)
    a = randn(Xoshiro(1234), n)
    a .*= 2.5 * sqrt(size(basis.opd, 1)) / norm(basis.opd * a)
    D = load_columns(scratch, 115712, n)
    y = D * a
    open(joinpath(folder, "aliasing.csv"), "w") do io
        println(io, "total,alias_nm,linear_residual_nm")
        for k in sizes
            maps = cal_maps(caldir, k - first(sizes))
            outside = y - view(D, :, 1:k) * view(a, 1:k)
            P = view(basis.opd, :, 1:k)
            alias = P * apply_maps(maps, outside)
            residual = basis.opd * a - P * apply_maps(maps, y)
            rms(x) = norm(x) / sqrt(length(x))
            println(io, join((k, rms(alias), rms(residual)), ','))
        end
    end
end
