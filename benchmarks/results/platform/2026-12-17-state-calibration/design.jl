# At time t the four modal coefficients are c₀ + cₛ sin(ωt) + c꜀ cos(ωt).
# The derivative D(t) acts before intensity integration. Each output image
# therefore has 12 columns, even though a camera owns only two modes.
function design_block(D, times, width, lag)
    n, modes, count = size(D)
    modes == 4 && length(times) % width == 0 || throw(DimensionMismatch())
    rows = n * (length(times) ÷ width)
    A = zeros(rows, 12)
    for (i, t) in enumerate(times)
        k = count == 1 ? 1 : count - length(times) + i - lag
        offset = n * ((i - 1) ÷ width)
        θ = 2π * frequency_hz * period_s * (t - 0.5)
        for (j, weight) in enumerate((1.0, sin(θ), cos(θ)))
            cols = 4j-3:4j
            @views A[offset+1:offset+n, cols] .+= D[:, :, k] .* (weight / width)
        end
    end
    return A
end

# A chop is a difference of two independently integrated images. The
# derivative and the harmonic phase can both change between F and U.
function design(scratch, seed, camera, policy, flat)
    other = only(filter(!=(seed), SKY_SEEDS))
    source = policy == :other ? other : seed
    lag = policy == :lagged ? LAG : 0
    function block(start, arm)
        data = deserialize(block_path(scratch, source, start, arm))
        D = policy == :flat ? reshape(flat[arm], :, 4, 1) : data.derivatives
        return design_block(D, data.times, arm == :low ? 4 : 20, lag)
    end
    return reduce(vcat, [camera == :low ? block(start, :low) :
        block(start, :f) - block(start, :u) for start in STARTS])
end

function fit_harmonics(A, owned)
    # Solve for all 12 parameters, retaining the two owned rows in each
    # group. Use an SVD to avoid squaring the condition number.
    rows = vcat(owned, owned .+ 4, owned .+ 8)
    F = svd(A; full=false)
    condition = first(F.S) / last(F.S)
    condition < 1e4 || error("unresolved harmonic fit")
    K = F.U * (F.Vt[:, rows] ./ F.S)
    residual = relative(transpose(K) * A, Matrix{Float64}(I, 12, 12)[rows, :])
    @assert residual < 1e-7
    return (; K=Float32.(K), condition, residual)
end

function fit_cameras(scratch, folder)
    flat = deserialize(joinpath(scratch, "flat.bin"))
    open(joinpath(folder, "sensitivity.csv"), "w") do io
        println(io, "seed,camera,response,relative_change,condition,inverse_error")
        for seed in SKY_SEEDS, camera in (:low, :scc)
            current = design(scratch, seed, camera, :current, flat)
            for policy in (:current, :lagged, :other, :flat)
                A = policy == :current ? current : design(scratch, seed, camera, policy, flat)
                result = fit_harmonics(A, camera == :low ? (1:2) : (3:4))
                row = (seed, camera, policy, relative(A, current),
                    result.condition, result.residual)
                println(io, join(row, ','))
                flush(io)
                serialize(joinpath(scratch, "$seed-$camera-$policy.bin"), result.K)
            end
            GC.gc()
        end
    end
end
