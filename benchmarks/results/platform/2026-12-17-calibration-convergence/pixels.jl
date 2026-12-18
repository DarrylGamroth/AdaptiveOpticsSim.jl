# A common input mask lets all owned rows share a single gather. Compare
# its end-to-end cost with the same output rows over the original pixels.
function pixel_test(io, s, data, k, arm)
    (; D, K, owned, pixels, label) = arm
    dense = Matrix{Float32}(transpose(K))
    energy = vec(sum(abs2, Float64.(dense); dims=2))
    order = sortperm(energy; rev=true)
    totals = cumsum(energy[order])
    n = searchsortedfirst(totals, (1 - 1e-6) * last(totals))
    indices = sort!(Int32.(order[1:n]))
    packed = dense[indices, :]
    delta = copy(dense)
    delta[indices, :] .= 0
    response_loss = norm(transpose(delta) * D) / sqrt(length(owned))
    kept = zeros(Float32, n)
    output = zeros(Float32, length(owned))
    rng = Xoshiro(20261217)
    for trial in 1:3
        y = noisy_measurement(rng, data, pixels)
        dense! = () -> mul!(output, transpose(dense), y)
        compressed! = () -> mul!(output, transpose(packed), kept)
        function gather!()
            @inbounds for i in eachindex(indices)
                kept[i] = y[indices[i]]
            end
            compressed!()
        end
        gather!()
        @assert kept == y[indices]
        error = relative(output, K * y)
        times = timings((dense!, gather!, compressed!), (16, 16, 16))
        bytes = sizeof(packed) + sizeof(indices) + sizeof(kept)
        println(io, join((s.name, label, k, trial, length(y), n, sizeof(dense), bytes,
            response_loss, error, times...), ','))
    end
end

function pixels(sp, sb, cal, cb, dir)
    open(joinpath(dir, "pixels.csv"), "w") do io
        println(io, "instrument,branch,modes,trial,original,kept,original_bytes,bytes,response_loss,error,dense_us,gather_and_dense_us,packed_us")
        for (s, data, sizes) in ((sp, sb, (116, 120)), (cal, cb, (8, 12)))
            for k in sizes, arm in reconstructors(s, data, k)
                pixel_test(io, s, data, k, arm)
            end
        end
    end
end
