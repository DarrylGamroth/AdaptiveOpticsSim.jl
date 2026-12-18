# Treat the next mirror modes as nuisance signals in each camera. Apply
# the symmetric inverse square root of their covariance in the thin SVD
# basis. A common scalar cancels in least squares. No pixel-square matrix.
function whitened_fit(D, tail, sigma, owned, rtol)
    F = svd(tail; full=false)
    weights = sigma ./ hypot.(F.S, sigma) .- 1
    whiten(X) = X + F.U * (weights .* (transpose(F.U) * X))
    fit = fit_branch(whiten(D), owned, rtol)
    K = Matrix(transpose(whiten(Matrix(transpose(fit.K)))))
    return merge(fit, (; K))
end

function nuisance_fit(s, data, k)
    # Reserve the last 32 measured modes for evaluation only.
    train = 160
    @assert k < train
    freq = repeat(2 .* vec(sqrt.(sum(abs2, Float64.(data.freq[1:div(train, 2), :]); dims=2))); inner=2)
    stdev = freq .^ (-11/6)
    return map(branches(s, data, k)) do (label, pixels, owned)
        interaction = Float64.(data.full[pixels, 1:train]) .* 1e-9
        D = interaction[:, 1:k]
        interaction .*= transpose(stdev)
        sigma = 0.01 * norm(interaction) / sqrt(length(pixels))
        fit = whitened_fit(D, interaction[:, k+1:end], sigma, owned, s.recipe["tsvd_rtol"])
        return (; label, pixels, owned, D, fit...)
    end
end

# Diagnostic only. Is the original split assigning modes to the less
# informative camera? Keep both optical arms live for residual checks.
function low_only(s, data, k)
    n = length(graph_output(s.llowfs, :intensity))
    pixels = 1:n
    owned = 1:k
    D = Float64.(data.full[pixels, owned]) .* 1e-9
    fit = fit_branch(D, owned, s.recipe["tsvd_rtol"])
    return ((; label=:llowfs, pixels, owned, D, fit...),)
end
