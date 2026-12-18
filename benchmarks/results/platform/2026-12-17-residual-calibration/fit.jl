# The white-noise penalty E‖K ε‖² = tr(K Σ Kᵀ) uses marginal variances
# estimated from training images only. Solve in the sample space, then
# store the affine pixel-to-mode map in physical units.
function training_system(tracks)
    X = Float64.(reduce(hcat, [t.clean for t in tracks]))
    Y = reduce(hcat, [t.truth for t in tracks])
    μ = vec(mean(X; dims=2))
    b = vec(mean(Y; dims=2))
    scale = inv.(sqrt.(mean(t.variance for t in tracks)))
    all(isfinite, scale) || throw(ArgumentError("invalid detector covariance"))
    Z = (X .- μ) .* scale
    return (; μ, b, scale, Z, gram=Symmetric(Z' * Z), centered=Y .- b)
end

function weights(system, penalty)
    penalty > 0 || throw(ArgumentError("expected positive ridge"))
    n = size(system.Z, 2)
    return cholesky(system.gram + (n * penalty) * I) \ transpose(system.centered)
end

function regularized_map(system, penalty)
    W = (system.Z * weights(system, penalty)) .* system.scale
    return (; map=Float32.(W), center=Float32.(system.μ), bias=Float32.(system.b))
end

function choose_penalty(io, branch, tracks, candidates)
    errors = zeros(length(candidates))
    for held in eachindex(tracks)
        training = [t for t in tracks if t.seed != tracks[held].seed]
        system = training_system(training)
        test = tracks[held]
        cross = ((test.noisy .- system.μ) .* system.scale)' * system.Z
        for (i, λ) in enumerate(candidates)
            prediction = transpose(cross * weights(system, λ)) .+ system.b
            error = relative(prediction, test.truth)
            println(io, join((branch, test.seed, λ, error), ','))
            errors[i] += error^2
        end
    end
    return candidates[argmin(errors)]
end

function predict(device, fit, measurements)
    centered = measurements .- fit.center
    return Array(transpose(device(fit.map)) * device(centered)) .+ fit.bias
end

function save_map(path, fit)
    write_image(path * "-map.fits", fit.map)
    write_image(path * "-center.fits", fit.center)
    write_image(path * "-bias.fits", fit.bias)
end

function load_map(path)
    return (; map=read_image(path * "-map.fits"), center=read_image(path * "-center.fits"),
        bias=read_image(path * "-bias.fits"))
end

function train(folder, dest, training; candidates=10.0 .^ (-3:5))
    mkpath(dest)
    open(joinpath(folder, "folds.csv"), "w") do io
        println(io, "branch,held_seed,penalty,relative_error")
        for branch in (:low, :scc)
            tracks = [getproperty(t, branch) for t in training]
            λ = choose_penalty(io, branch, tracks, candidates)
            fit = regularized_map(training_system(tracks), λ)
            save_map(joinpath(dest, string(branch)), fit)
            println("fit ", branch, " ", λ, " ", size(fit.map))
            flush(stdout)
        end
    end
end
