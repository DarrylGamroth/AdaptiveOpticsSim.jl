const PREDICTORS = (:mean, :current, :history, :commands)
const PENALTIES = (0.01, 0.1, 1.0, 10.0, 100.0)

# Average fast-loop records on the actual arm clock. No column uses a
# measurement or physical command later than the last contributing sample.
function features(history, arm)
    r, c = Float64.(history.r), Float64.(history.c)
    n = BLOCKS * SAMPLES
    size(r, 2) == size(c, 2) == LEAD + n || throw(DimensionMismatch())
    times = arm == :low ? (4:4:n) : arm == :f ? (20:40:n) : (40:40:n)
    width = arm == :low ? 4 : 20
    function integrate(x, lag)
        return stack(times) do stop
            last = LEAD + stop - lag
            vec(mean(view(x, :, last-width+1:last); dims=2))
        end
    end
    command = integrate(c, 0)
    return (integrate(r, 0), integrate(r, 4), integrate(r, 8),
        command, command - integrate(c, 8))
end

# Each feature group has unit mean squared distance from its training
# centroid. Center and scale again within every leave-one-sky-out fold.
function image_weights(groups, train, test, penalties)
    n = length(train)
    prior = fill(1 / n, n, length(test))
    isempty(groups) && return (prior,)
    K = zeros(n, n)
    cross = zero(prior)
    for X in groups
        center = mean(view(X, :, train); dims=2)
        A = X[:, train] .- center
        B = X[:, test] .- center
        power = sum(abs2, A) / n
        iszero(power) && continue
        K .+= (A' * A) ./ power
        cross .+= (A' * B) ./ power
    end
    # The predicted image is a linear combination of the training images.
    # The weights sum to one because the detector mean is unpenalized.
    return map(penalties) do penalty
        coefficients = cholesky(Symmetric(K + length(groups) * penalty * I)) \ cross
        prior .+ coefficients .- mean(coefficients; dims=1)
    end
end

function fit_images(groups, gram, ntest)
    n = size(gram, 1)
    nsky = n ÷ length(TRAIN)
    all_train, test = 1:n, n+1:n+ntest
    if isempty(groups)
        return (; weights=only(image_weights(groups, all_train, test, ())), penalty=0.0)
    end
    errors = zeros(length(PENALTIES))
    for held in Iterators.partition(all_train, nsky)
        train = setdiff(all_train, held)
        for (k, W) in enumerate(image_weights(groups, train, held, PENALTIES))
            # ‖Y_train W - Y_held‖² from the training-only image Gram matrix.
            errors[k] += dot(W, gram[train, train] * W) - 2dot(W, gram[train, held]) +
                tr(gram[held, held])
        end
    end
    penalty = PENALTIES[argmin(errors)]
    weights = only(image_weights(groups, all_train, test, (penalty,)))
    return (; weights, penalty)
end

function predict_arm(device, scratch, arm, io)
    load_track(seed) = deserialize(joinpath(scratch, "history-$seed.bin"))
    x = [features(load_track(seed), arm) for seed in (TRAIN..., TEST...)]
    groups = ntuple(j -> reduce(hcat, [track[j] for track in x]), 5)
    images = reduce(vcat, [deserialize(joinpath(scratch, "training-$seed.bin"))[arm]
        for seed in TRAIN])
    Y = Float64.(reduce(hcat, vec.(images)))
    gram = Y' * Y
    count = size(first(x)[1], 2)
    @assert size(Y, 2) == count * length(TRAIN)
    library = device(Y)
    predictions = map(PREDICTORS, (0, 1, 3, 5)) do method, k
        weights, penalty = fit_images(groups[1:k], gram, length(TEST) * count)
        prediction = Array(library * device(weights))
        error = relative(prediction, Y * weights)
        @assert error < 1e-10
        negative = sum(<(0), prediction)
        println(io, join((arm, method, penalty, negative, error), ','))
        # Only physical absolute intensities reach the detector model.
        return [reshape(max.(column, 0.0), size(first(images))) for column in eachcol(prediction)]
    end
    return NamedTuple{PREDICTORS}(predictions)
end

function predict_images(device, label, scratch, folder)
    path = joinpath(scratch, "training-$(last(TRAIN)).bin")
    timedwait(() -> isfile(path), 3600; pollint=2) == :ok || error("missing $path")
    open(joinpath(folder, "models-$label.csv"), "w") do io
        println(io, "arm,method,penalty,negative_pixels,relative_arithmetic")
        return NamedTuple{(:low, :f, :u)}(map((:low, :f, :u)) do arm
            predict_arm(device, scratch, arm, io)
        end)
    end
end
