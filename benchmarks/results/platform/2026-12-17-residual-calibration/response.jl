# Model x = D a + e + detector noise. The prior has zero mean and
# independent modal powers. Treat e as an independent nuisance, retaining
# the measured pixel correlations but removing the known modal signal.
function response_map(D, tracks)
    X = Float64.(reduce(hcat, [t.clean for t in tracks]))
    A = reduce(hcat, [t.truth for t in tracks])
    σ = vec(sqrt.(mean(abs2, A; dims=2)))
    E = X - D * A
    center = vec(mean(E; dims=2))
    E .-= center
    scale = inv.(sqrt.(mean(t.variance for t in tracks)))
    # In detector standard deviations the covariance is I + H Hᵀ.
    # Apply its inverse to the modal columns using a small Cholesky solve.
    H = hcat(D .* σ', E ./ sqrt(size(E, 2))) .* scale
    n = length(σ)
    rhs = Matrix{Float64}(I, size(H, 2), n) .* σ'
    W = H * (cholesky(Symmetric(H' * H) + I) \ rhs)
    return (; map=Float32.(W .* scale), center=Float32.(center), bias=zeros(Float32, n))
end

function fit_response(caldir, dest, training, low_order, high_order)
    mkpath(dest)
    p = size(first(training).low.clean, 1)
    n = low_order + high_order
    response = FITS(joinpath(caldir, "interaction.fits")) do file
        read(file[1], :, 1:n)
    end
    for (branch, rows, cols) in ((:low, 1:p, 1:low_order),
            (:scc, p+1:size(response, 1), low_order+1:n))
        D = Float64.(view(response, rows, cols))
        fit = response_map(D, [getproperty(t, branch) for t in training])
        save_map(joinpath(dest, string(branch)), fit)
        println("fit response ", branch, " ", size(fit.map))
        flush(stdout)
    end
end
