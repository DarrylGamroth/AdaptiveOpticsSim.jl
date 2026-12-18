# Right-scaled CGLS for min ‖D x − y‖² + λ² ‖x‖².
# Keep x in physical coordinates. Scale the search direction before
# applying D, and the gradient after applying Dᵀ.
function cgls!(x, D, y, λ², work, iterations)
    (; r, z, p, q, direction, scale) = work
    fill!(x, 0)
    copyto!(r, y)
    mul!(z, transpose(D), r)
    z .*= scale
    copyto!(p, z)
    γ = dot(z, z)
    for i in 1:iterations
        iszero(γ) && return x
        direction .= p .* scale
        mul!(q, D, direction)
        α = γ / (dot(q, q) + λ² * dot(direction, direction))
        x .+= α .* direction
        r .-= α .* q
        i == iterations && break
        mul!(z, transpose(D), r)
        z .= (z .- λ² .* x) .* scale
        next = dot(z, z)
        p .= z .+ (next / γ) .* p
        γ = next
    end
    return x
end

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

function compare(io, device, sync, label, response, map, projection; λ=0.0)
    rng = Xoshiro(503)
    D = device(Float32.(response))
    A = device(map)
    # A known in-band draw with 1% white noise in the selected pixels.
    input = Float32.(response * randn(rng, size(response, 2)))
    input .+= Float32(0.01 * sqrt(mean(abs2, input))) .* randn(rng, Float32, length(input))
    ref = transpose(Float64.(map)) * Float64.(input)
    y = device(input)
    x = similar(y, size(D, 2))
    out = similar(y, size(map, 2))
    scale = Float32[inv(sqrt(sum(abs2, col) + λ^2)) for col in eachcol(response)]
    work = (; r=similar(y), q=similar(y), z=similar(x), p=similar(x),
        direction=similar(x), scale=device(scale))
    dense = duration(() -> mul!(out, transpose(A), y), sync, 12)
    error = relative(Array(out), ref)
    @assert error < 1e-3
    density = count(!iszero, map) / length(map)
    nnz = count(!iszero, map)
    bytes = 8nnz + 4(size(map, 2)+1)
    for k in (1, 32)
        iterative = duration(() -> cgls!(x, D, y, Float32(λ^2), work, k), sync, 1)
        # Exclude the final projection from timing to favor the solver.
        deviation = relative(projection * Array(x), ref)
        println(io, join((label, size(D, 2), size(map, 2), density, sizeof(map),
            bytes, error, dense, k, deviation, iterative), ','))
        flush(io)
    end
end

function solver_study(device, sync, folder, backend, sp, scratch, caldir, sizes)
    open(joinpath(folder, "solver-$backend.csv"), "w") do io
        println(io, "sensor,fitted,outputs,density,dense_bytes,csc_bytes,dense_error,dense_us,iterations,solver_error,solver_us")
        P = sp.project
        @assert relative(P * sp.fit.K, sp.target) < 1e-5
        compare(io, device, sync, "measured", sp.D, Float32.(transpose(sp.target)),
            P; λ=sp.fit.λ)
        for n in sizes
            D = load_columns(scratch, 115712, n)
            maps = cal_maps(caldir, n-28)
            p = size(maps.low, 1)
            P = Matrix{Float32}(I, n, n)
            compare(io, device, sync, "low", view(D, 1:p, :), maps.low, P[1:28, :])
            n == 28 && continue
            compare(io, device, sync, "scc", view(D, p+1:size(D, 1), :), maps.high, P[29:end, :])
            println("solver ", backend, " ", n)
            flush(stdout)
            GC.gc()
        end
    end
end
