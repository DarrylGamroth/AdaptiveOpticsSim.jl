# Invert the four flat columns jointly. The per-mode blocks below are
# contributions to one solution, not separate estimates of the four modes.
function inverse_blocks(designs, variances)
    scale = inv.(sqrt.(reduce(vcat, variances)))
    all(isfinite, scale) || error("invalid flat weights")
    A = reduce(vcat, designs)
    factor = qr(scale .* A)
    κ = cond(factor.R)
    κ < 1e5 || error("unobservable probe subspace")
    P = (scale .* Matrix(factor.Q)) / transpose(factor.R)
    @assert norm(transpose(P) * A - I) < 1e-10
    m = size(first(designs), 1)
    blocks = [P[(i-1)*m+1:i*m, :] for i in eachindex(designs)]
    return (; blocks, κ)
end

function build_fit(base, calibration, branch, model)
    arms = branch == :low ? (:low,) : (:f, :u)
    combine(f) = branch == :low ? f(:low) : f(:f) - f(:u)
    jac(x) = Float64.(x.J)
    noise(x) = pixels(variance(x.image, model))
    # Fix relative weights at the nominal detector exposure for the
    # entire sweep. No random CAL2 draws enter the optical error floor.
    J = combine(a -> jac(base[a]))
    unprobed = inverse_blocks([J], [sum(a -> noise(base[a]), arms)])
    secant(x, f) = (f(x.plus) - f(x.minus)) / (2PROBE_NM)
    matrices = [combine(a -> secant(calibration[a][i], jac)) for i in 1:4]
    vars = [sum(a -> sum(noise, calibration[a][i]), arms) / (2PROBE_NM)^2 for i in 1:4]
    probed = inverse_blocks(matrices, vars)
    change(x) = pixels(Float64.(x.fixed) - x.image)
    check = sum(transpose(probed.blocks[i]) *
        combine(a -> secant(calibration[a][i], change)) for i in 1:4)
    return (; unprobed, probed, check)
end

function floor_fits(scratch, caldir)
    base = wait_for(joinpath(scratch, "base.bin"))
    calibration = deserialize(joinpath(scratch, "calibration.bin"))
    models = cameras((; low=read_image(joinpath(caldir, "low-flat.fits"))); peak=1000)
    fit(b) = build_fit(base, calibration, b, models[b])
    return (; base, calibration, low=fit(:low), scc=fit(:scc))
end

# Exposure averaging, chopping and projection are linear for this
# noise-free static fit. Project once per 0.5 ms sample, then vary timing.
function project_slot(device, fits, data, tile)
    i = mod1(tile, length(probe_ids))
    function project_arm(arm)
        fit = arm == :low ? fits.low : fits.scc
        function project(side)
            flat = side == :zero ? fits.base[arm] : fits.calibration[arm][i][side]
            P = side == :zero ? only(fit.unprobed.blocks) : fit.probed.blocks[i]
            Y = Float64.(data[arm][side]) .- pixels(Float64.(flat.image))
            coefficients, err = estimates(device, P, Y)
            @assert err < 1e-9
            return (; coefficients, err)
        end
        NamedTuple{SIDES}(map(project, SIDES))
    end
    return NamedTuple{ARMS}(map(project_arm, ARMS))
end

function floor_projection(device, label, reg, scratch, caldir; on_batch=identity)
    fits = floor_fits(scratch, caldir)
    maps = label == "cu" ? probe_maps(reg, caldir).maps : nothing
    for seed in FLOOR_SEEDS
        frames = label == "cu" ? fetch_track(scratch, seed) : nothing
        for tile in 1:NTILES
            path = joinpath(scratch, "images-$seed-$tile.bin")
            outfile = joinpath(scratch, "points-$label-$seed-$tile.bin")
            isfile(outfile) && continue
            if label == "cu" && !isfile(path)
                batch = render_slot(reg.s, frames, maps, tile)
                save_anchors(batch, seed, tile, scratch)
                publish(path, batch)
            else
                batch = wait_for(path)
            end
            points = project_slot(device, fits, batch, tile)
            publish(outfile, points)
            println("projected ", seed, " ", tile)
            flush(stdout)
            on_batch(path)
            GC.gc()
        end
    end
end
