# Known-answer vectors from D. E. Shaw Research, Random123 tests/kat_vectors.
# https://github.com/DEShawResearch/random123/blob/main/tests/kat_vectors
function known_answers()
    z = UInt32(0)
    h = typemax(UInt32)
    @assert philox((z,z), (z,z,z,z), Val(10)) ==
        (0x6627e8d5, 0xe169c58d, 0xbc57ac4c, 0x9b00dbd8)
    @assert philox((h,h), (h,h,h,h), Val(10)) ==
        (0x408f276d, 0x41c83b0e, 0xa20bc7c6, 0x6d5451fd)
end

function check_law(::UniformFill, x)
    @assert all(t -> 0 <= t < 1, x)
    bins = zeros(Int, 64)
    for t in x
        bins[1 + floor(Int, 64t)] += 1
    end
    expected = length(x)/64
    chi2 = sum(k -> (k - expected)^2 / expected, bins)
    @assert chi2 < 140
    return 0.5, 1/12, 1/80, chi2
end
function check_law(::NormalFill, x)
    p = 0.00269979606326 # Pr(|Z| > 3)
    z = (count(t -> abs(t) > 3, x) - p*length(x)) / sqrt(length(x)*p*(1-p))
    @assert abs(z) < 6
    return 0.0, 1.0, 3.0, z
end
function check_law(op::PhotonFill, x)
    @assert all(t -> t >= 0 && isinteger(t), x)
    rate = Float64(op.rate)
    if rate < 30
        # Check a point mass in addition to the moments.
        k = floor(Int, rate)
        p = exp(-rate) * prod(rate/i for i in 1:k)
        z = (count(==(k), x) - p*length(x)) / sqrt(length(x)*p*(1-p))
        @assert abs(z) < 6
        return rate, rate, rate + 3rate^2, z
    end
    # AOS rounds a normal variate at high rates. Include the rounding variance.
    variance = rate + 1/12
    return rate, variance, 3variance^2, NaN
end

function statistics!(io, changes, name, op, seed)
    n = 262_147 # also exercise a partially occupied workgroup
    engine, prepared_seed = strategy(name, seed)
    p = prepare(DeviceArray{Float32}(undef,n), engine, op, prepared_seed)
    a, b = verify!(p)
    if CHECK_CONVERSION && name in (:scaled, :splitmix32)
        reference = prepare(DeviceArray{Float32}(undef,n), SplitMix(), op, seed)
        x1, x2 = recorded_pair(reference)
        changed = count(a .!= x1) + count(b .!= x2)
        println(changes, join((TARGET, name, label(op), seed, 2n, changed), ','))
        if name === :scaled
            @assert changed == 0
        end
    end
    if op isa UniformFill && TARGET != "cpu"
        expected = similar(a)
        fill_frame!(expected, engine, op, prepared_seed, UInt64[0])
        @assert expected == a
    end
    other, other_seed = strategy(name, seed + UInt64(1))
    adjacent = prepare(DeviceArray{Float32}(undef,n), other, op, other_seed)
    reset!(adjacent)
    replay!(adjacent)
    check_statistics(io, name, op, seed, a, b, Array(adjacent.output))
end

function check_statistics(io, name, op, seed, a, b, adjacent_frame)
    n = length(a)
    x = Float64.(a)
    μ, v, m4, extra = check_law(op, x)
    mean_z = (mean(x) - μ)/sqrt(v/n)
    var_z = (var(x) - v)/sqrt((m4-v^2)/n)
    lag1 = cor(view(x,1:n-1), view(x,2:n))
    lag4 = cor(view(x,1:n-4), view(x,5:n))
    next = cor(x, Float64.(b))
    neighbor = cor(x, Float64.(adjacent_frame))
    println(io, join((TARGET, name, label(op), seed, n, mean(x), var(x),
        mean_z, var_z, lag1, lag4, next, neighbor, extra), ','))
    flush(io)
    @assert max(abs(mean_z), abs(var_z)) < 6
    @assert max(abs(lag1), abs(lag4), abs(next), abs(neighbor)) < 6/sqrt(n)
end

function validate(directory, names)
    known_answers()
    changes = CHECK_CONVERSION ? open(joinpath(directory, TARGET * "-changes.csv"), "w") : devnull
    println(changes, "backend,engine,operation,seed,n,changed")
    open(joinpath(directory, TARGET * "-statistics.csv"), "w") do io
        println(io, "backend,engine,operation,seed,n,mean,variance,mean_z,variance_z,lag1,lag4,next_frame,next_seed,law_stat")
        for op in OPERATIONS, name in candidates(names, op), seed in (UInt64(0), SEED)
            statistics!(io, changes, name, op, seed)
        end
    end
    CHECK_CONVERSION && close(changes)
    println("statistical and replay checks passed")
    flush(stdout)
end
