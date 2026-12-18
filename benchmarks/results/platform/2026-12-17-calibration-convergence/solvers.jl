using SparseArrays

function elapsed(run!::F, n) where {F}
    start = time_ns()
    for _ in 1:n
        run!()
    end
    return (time_ns() - start) / n / 1000
end

function timings(ops, repeats)
    times = zeros(5, length(ops))
    foreach(f -> f(), ops)
    for i in axes(times, 1)
        order = isodd(i) ? eachindex(ops) : reverse(eachindex(ops))
        for j in order
            times[i, j] = elapsed(ops[j], repeats[j])
        end
    end
    return vec(median(times; dims=1))
end

function noisy_measurement(rng, data, pixels)
    a = randn(rng, size(data.half, 2)) .* sqrt.(spectrum(data, :red))
    y = Float32.(data.half[pixels, :] * a .* 1e-9)
    y .+= 0.01f0 * sqrt(mean(abs2, y)) .* randn(rng, Float32, length(y))
    return y
end

function evaluate_solver(io, s, data, k, arm)
    (; D, K, owned, pixels, label) = arm
    # The controller stores one contiguous coefficient vector per output.
    full = zeros(Float32, length(pixels), k)
    full[:, owned] .= transpose(K)
    compact = full[:, owned]
    # Keep largest-magnitude entries containing 99.9999% of K's squared norm.
    energy = sort!(vec(abs2.(Float64.(compact))); rev=true)
    cumsum!(energy, energy)
    i = searchsortedfirst(energy, (1 - 1e-6) * last(energy))
    threshold = sqrt(energy[i] - (i == 1 ? 0.0 : energy[i-1]))
    approx = copy(compact)
    approx[abs.(approx) .< Float32(threshold)] .= 0
    sparse_map = SparseMatrixCSC{Float32,Int32}(sparse(approx))
    response_loss = norm(transpose(approx - compact) * D) / sqrt(length(owned))
    short = zeros(Float32, length(owned))
    output = zeros(Float32, k)
    rng = Xoshiro(20261217)
    for trial in 1:3
        y = noisy_measurement(rng, data, pixels)
        exact = K * y
        dense! = () -> mul!(output, transpose(full), y)
        function active!()
            mul!(short, transpose(compact), y)
            fill!(output, 0)
            copyto!(output, first(owned), short, 1, length(owned))
        end
        sparse! = () -> mul!(short, transpose(sparse_map), y)
        dense!()
        baseline = copy(output)
        active!()
        @assert isapprox(output, baseline; rtol=1e-5)
        direct_error = relative(output[owned], exact)
        sparse!()
        sparse_error = relative(short, exact)
        times = timings((dense!, active!, sparse!), (12, 12, 4))
        bytes = sizeof(sparse_map.nzval) + sizeof(sparse_map.rowval) + sizeof(sparse_map.colptr)
        println(io, join((s.name, label, k, trial, length(owned), sizeof(full),
            sizeof(compact), bytes, nnz(sparse_map)/length(compact), response_loss, direct_error,
            sparse_error, times...), ','))
    end
    flush(io)
end

function solvers(s, data, folder, sizes)
    open(joinpath(folder, "$(s.name)-solvers.csv"), "w") do io
        println(io, "instrument,branch,modes,trial,owned,full_bytes,active_bytes,sparse_bytes,density,response_loss,direct_err,sparse_err,dense_us,active_us,sparse_us")
        for k in sizes, arm in reconstructors(s, data, k)
            evaluate_solver(io, s, data, k, arm)
        end
    end
end
