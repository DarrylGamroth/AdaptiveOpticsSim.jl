using TOML

# Select a prefix on the physical basis, keeping all nuisance columns in
# each fit. Only owned rows survive into the runtime matrix.
function truncated_fit(D, owned; rtol=1e-4)
    0 < rtol < 1 || throw(ArgumentError("invalid singular value cutoff"))
    # A tall, real response with an explicit relative cutoff permits a
    # Float64 Gram decomposition. Never invert the unfiltered Gram matrix.
    G = Symmetric(transpose(D) * D)
    values, vectors = eigen(G)
    peak = last(values)
    keep = values .> peak * rtol^2
    any(keep) || throw(ArgumentError("zero response"))
    V = vectors[:, keep]
    left = V[owned, :] ./ transpose(values[keep])
    map = (left * transpose(V)) * transpose(D)
    projection = V[owned, :] * transpose(V)
    recovery = map * D
    numerical = relative(recovery, projection)
    @assert numerical < 1e-5
    for (i, j) in enumerate(owned)
        recovery[i, j] -= 1
    end
    return (; map, retained=count(keep), condition=sqrt(peak / first(values[keep])),
        error=norm(recovery) / sqrt(length(owned)), numerical,
        gain=norm(map), singular=reverse(sqrt.(max.(0, values))))
end

function load_columns(scratch, rows, k)
    data = Matrix{Float32}(undef, rows, k)
    open(joinpath(scratch, "columns.bin")) do io
        read!(io, data)
    end
    return data
end

function make_fit(data, nlow, low_order, k, out)
    dest = mkpath(joinpath(out, string(k - low_order)))
    n = size(data, 1)
    for (name, rows, owned) in (("low", 1:nlow, 1:low_order),
            ("scc", nlow+1:n, low_order+1:k))
        isempty(owned) && continue
        D = Float64.(view(data, rows, 1:k))
        result = truncated_fit(D, owned)
        println("fit ", name, " ", k, " ", result.retained, " ", result.condition,
            " ", result.error, " ", result.numerical, " ", result.gain)
        flush(stdout)
        # Pixel-major storage for contiguous inner products.
        write_image(joinpath(dest, "$name-map.fits"), permutedims(Float32.(result.map)))
        write_image(joinpath(dest, "$name-singular.fits"), result.singular)
        open(joinpath(dest, "$name.toml"), "w") do io
            TOML.print(io, Dict("rank"=>result.retained, "condition"=>result.condition,
                "owned_error"=>result.error, "gain"=>result.gain,
                "projection_error"=>result.numerical, "columns"=>k,
                "owned"=>[first(owned), last(owned)]))
        end
    end
end

function cal_maps(out, n)
    path = joinpath(out, string(n))
    low = read_image(joinpath(path, "low-map.fits"))
    high = n == 0 ? zeros(Float32, 0, 0) : read_image(joinpath(path, "scc-map.fits"))
    return (; low, high)
end

function apply_maps(maps, y)
    p = size(maps.low, 1)
    low = transpose(maps.low) * view(y, 1:p)
    isempty(maps.high) && return low
    return vcat(low, transpose(maps.high) * view(y, p+1:length(y)))
end
