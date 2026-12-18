relative(a, b) = norm(a - b) / norm(b)

# Interaction matrices below map nm of calibrated pupil RMS to intensity.
# Every branch fits all candidate modes before publishing its own rows.
function branches(s, data, k)
    if s.name == "spiders"
        return ((:scc, axes(data.full, 1), 1:k),)
    end
    n = length(graph_output(s.llowfs, :intensity))
    k == 4 && return ((:llowfs, 1:n, 1:4),)
    return ((:llowfs, 1:n, 1:4), (:scc, n+1:length(data.flat), 5:k))
end

function spectrum(data, law)
    f = repeat(2 .* vec(sqrt.(sum(abs2, Float64.(data.freq); dims=2))); inner=2)
    power = if law == :red
        f .^ (-11/3)
    elseif law == :white
        ones(length(f))
    elseif law == :prototype
        Float64.(eachindex(f) .<= 8)
    else
        error("unknown spectrum")
    end
    return power ./ sum(power)
end

const counts = (8, 12, 16, 24, 32, 48, 64, 80, 96, 112, 128, 144, 160)
const laws = (:prototype, :red, :white)
const noises = (0.0, 0.01, 0.1)

function fit_branch(D, owned, rtol)
    decomp = svd(D; full=false)
    r = count(>(first(decomp.S) * rtol), decomp.S)
    inverse = decomp.V[owned, 1:r] ./ transpose(decomp.S[1:r])
    return (; K=inverse * transpose(view(decomp.U, :, 1:r)),
        rank=r, condition=first(decomp.S)/last(decomp.S))
end

function reconstructors(s, data, k)
    return map(branches(s, data, k)) do (label, pixels, owned)
        D = Float64.(data.full[pixels, 1:k]) .* 1e-9
        result = fit_branch(D, owned, s.recipe["tsvd_rtol"])
        return (; label, pixels, owned, D, result...)
    end
end

function assess(s, data, k, diagnostics, arms)
    m = size(data.full, 2)
    # G maps coefficients to piston-removed pupil samples in RMS units.
    G = Float64.(data.pupil) ./ sqrt(size(data.pupil, 1))
    gram = transpose(G) * G
    residual = Matrix{Float64}(I, m, m)
    noise = zeros(m)
    eligible = true
    for arm in arms
        (; label, pixels, owned, D, K, rank, condition) = arm
        H = Float64.(data.half[pixels, :]) .* 1e-9
        derivative = relative(D, view(H, :, 1:k))
        recovery = K * D
        for (i, j) in enumerate(owned)
            recovery[i, j] -= 1
        end
        recovery_error = norm(recovery) / sqrt(length(owned))
        eligible &= rank == k && derivative <= s.recipe["derivative_tolerance"] &&
            recovery_error <= s.recipe["reconstruction_tolerance"]
        residual[owned, :] .-= K * H
        # Independent noise on each sensor. A white unit-noise pixel vector
        # adds tr(G'G K K') to pupil variance, restricted to published rows.
        gain = sum(gram[owned, owned] .* (K * transpose(K)))
        noise .+= gain .* vec(sum(abs2, H; dims=1)) ./ length(pixels)
        println(diagnostics, join((s.name, label, k, length(pixels), length(owned),
            rank, condition, derivative, recovery_error, sqrt(gain),
            count(iszero, D)/length(D), count(iszero, K)/length(K)), ','))
    end
    variance = vec(sum(residual .* (gram * residual); dims=1))
    return (; variance, noise, eligible)
end

function sweep(reg, data, folder; sizes=counts, fit=reconstructors)
    s = reg.s
    open(joinpath(folder, "$(s.name)-mixtures.csv"), "w") do mixtures
        println(mixtures, "instrument,modes,sample,coefficient_error,pupil_ratio")
        sweep_fits(reg, data, folder, sizes, mixtures, fit)
    end
end

function sweep_fits(reg, data, folder, sizes, mixtures, fit)
    s = reg.s
    open(joinpath(folder, "$(s.name)-rank.csv"), "w") do diagnostics
        println(diagnostics, "instrument,branch,modes,pixels,owned,rank,condition,derivative,recovery,noise_nm_per_unit,zero_D,zero_active_K")
        open(joinpath(folder, "$(s.name)-sweep.csv"), "w") do io
            println(io, "instrument,modes,law,noise_fraction,residual_rms,noise_rms,eligible")
            for k in sizes
                arms = fit(s, data, k)
                r = assess(s, data, k, diagnostics, arms)
                check_mixtures(mixtures, reg, data, k, arms)
                for law in laws, level in noises
                    weights = spectrum(data, law)
                    disturbance = dot(r.variance, weights)
                    rms_noise = level * sqrt(dot(r.noise, weights))
                    rms = hypot(sqrt(disturbance), rms_noise)
                    println(io, join((s.name, k, law, level, rms, rms_noise, r.eligible), ','))
                end
                flush(io)
                flush(diagnostics)
            end
        end
    end
end

function correction(arms, y, k)
    a = zeros(Float64, k)
    for arm in arms
        a[arm.owned] .= arm.K * y[arm.pixels]
    end
    return a
end

function physical(reg, data, a)
    command = reg.completion * (data.commands[:, 1:length(a)] * Float32.(1e-9 .* a))
    limit = reg.s.name == "cal2" ? 1f-6 : 0.5f0
    @assert maximum(abs, command) <= limit
    return command
end

function pupil_rms(reg, command)
    s = reg.s
    opd = (s.response.surface(command) .- s.flat)[reg.support]
    return std(Float64.(opd); corrected=false) * 1e9
end

# Three finite held-out patterns from the optical calibration campaign.
function check_mixtures(io, reg, data, k, arms)
    s = reg.s
    amplitude = s.recipe["poke_m"] * 1e9 / (4sqrt(k))
    for (index, pattern) in enumerate((ones(k), (-1.0).^(1:k), cos.(1:k)))
        input = amplitude .* pattern
        command = physical(reg, data, input)
        measured = observe(reg, command) - data.flat
        estimate = correction(arms, measured, k)
        remaining = physical(reg, data, input - estimate)
        ratio = pupil_rms(reg, remaining) / pupil_rms(reg, command)
        println(io, join((s.name, k, index, relative(estimate, input), ratio), ','))
    end
    flush(io)
end
