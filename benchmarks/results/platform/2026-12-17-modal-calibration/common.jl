using LinearAlgebra, Statistics, Random, FITSIO, Serialization
relative(x, ref) = norm(x - ref) / norm(ref)
function read_image(path)
    FITS(path) do f
        read(f[1])
    end
end
function write_image(path, x)
    FITS(path, "w") do f
        write(f, x)
    end
    @assert read_image(path) == x
    return path
end

# Fit on the entire response, then select the owned outputs. The ridge
# filter is σ/(σ² + λ²), including the zero singular value limit.
function ridge(D, index)
    U, s, V = svd(D; full=false)
    λ = s[index]
    λ > 0 || throw(ArgumentError("regularization scale must be positive"))
    K = (V .* transpose(s ./ (s.^2 .+ λ^2))) * transpose(U)
    return (; K, λ, s)
end

function split_basis(low, high, hidden)
    M = hcat(low, high, hidden)
    n = size(low, 2) + size(high, 2)
    rank(M) == size(M, 2) || throw(ArgumentError("overlapping command spaces"))
    A = pinv(M)
    return (; synthesis=M[:, 1:n], analysis=A[1:n, :],
        hidden, reject=A[n+1:end, :])
end

function pack_half(map, scale)
    scaled = Float16.(map .* scale)
    all(isfinite, scaled) || throw(ArgumentError("map exceeds transport range"))
    return copy(reinterpret(UInt16, scaled))
end
function unpack_half(data::Matrix{UInt16}, scale)
    return Float32.(reinterpret(Float16, data)) .* inv(scale)
end
