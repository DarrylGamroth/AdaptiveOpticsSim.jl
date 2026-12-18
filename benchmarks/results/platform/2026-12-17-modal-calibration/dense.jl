function duration(f, sync, n)
    f()
    sync()
    times = map(1:5) do _
        t = time_ns()
        for _ in 1:n
            f()
        end
        sync()
        (time_ns() - t) / n / 1000
    end
    return median(times)
end

function compare(io, device, sync, label, response, map)
    rng = Xoshiro(503)
    A = device(map)
    # A known in-band draw with 1% white noise in the selected pixels.
    input = Float32.(response * randn(rng, size(response, 2)))
    input .+= Float32(0.01 * sqrt(mean(abs2, input))) .* randn(rng, Float32, length(input))
    ref = transpose(Float64.(map)) * Float64.(input)
    y = device(input)
    out = similar(y, size(map, 2))
    dense = duration(() -> mul!(out, transpose(A), y), sync, 12)
    error = relative(Array(out), ref)
    @assert error < 1e-3
    nnz = count(!iszero, map)
    bytes = 8nnz + 4(size(map, 2)+1)
    println(io, join((label, size(response, 2), size(map, 2), nnz / length(map),
        sizeof(map), bytes, error, dense), ','))
end

function dense_study(device, sync, folder, backend, sp, scratch, caldir, sizes)
    open(joinpath(folder, "dense-$backend.csv"), "w") do io
        println(io, "sensor,fitted,outputs,density,dense_bytes,csc_bytes,dense_error,dense_us")
        compare(io, device, sync, "measured", sp.D, Float32.(transpose(sp.target)))
        for n in sizes
            D = load_columns(scratch, 115712, n)
            maps = cal_maps(caldir, n-28)
            p = size(maps.low, 1)
            compare(io, device, sync, "low", view(D, 1:p, :), maps.low)
            n == 28 && continue
            compare(io, device, sync, "scc", view(D, p+1:size(D, 1), :), maps.high)
            println("dense ", backend, " ", n)
            flush(stdout)
            GC.gc()
        end
    end
end
