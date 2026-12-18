# Recover the physical pupil basis from the exact stored command columns.
# This avoids any rotation of nearly degenerate roughness eigenvectors.
function pupil_basis(reg, caldir, n)
    commands = read_image(joinpath(caldir, "commands.fits"))[:, 1:n]
    P = Matrix{Float64}(undef, count(reg.support), n)
    for j in axes(commands, 2)
        opd = reg.s.response.surface(commands[:, j] .* 1f-8) - reg.s.flat
        pupil = Float64.(opd[reg.support]) .* 1e8
        P[:, j] .= pupil .- mean(pupil)
    end
    @assert maximum(abs, vec(mean(abs2, P; dims=1)) .- 1) < 1e-4
    return (; commands, P, factor=qr(P))
end

function wavefronts(frames, support)
    pupil = Float64.(reduce(hcat, [f[support] for f in frames])) .* 1e9
    return pupil .- mean(pupil; dims=1)
end

function temporal_targets(coefficients, order)
    steps = size(coefficients, 2)
    steps % 40 == 0 || throw(ArgumentError("expected complete chop cycles"))
    0 < order < size(coefficients, 1) || throw(ArgumentError("invalid authority"))
    average(rows, t, n) = vec(mean(view(coefficients, rows, t-n+1:t); dims=2))
    low = stack(average(1:order, t, 4) for t in 4:4:steps)
    # Both states contribute to every estimate, including the reused
    # exposure in a rolling pair. Use its full 20 ms support for truth.
    high = order+1:size(coefficients, 1)
    scc = stack(average(high, t, 40) for t in 40:20:steps)
    return (; low, scc)
end

function sample_track(scratch, label, seed, support, basis, models, order)
    frames = deserialize(joinpath(scratch, "frames-$seed.bin"))
    images = deserialize(joinpath(scratch, "images-$label-$seed.bin"))
    data = measurements(images, models, 10_000 + seed)
    targets = temporal_targets(basis.factor \ wavefronts(frames, support), order)
    function sample(d, truth)
        @assert size(d.clean) == size(d.noisy)
        @assert size(d.clean, 2) == size(truth, 2)
        return (; d..., truth, seed)
    end
    return (; low=sample(data.low, targets.low), scc=sample(data.scc, targets.scc))
end
