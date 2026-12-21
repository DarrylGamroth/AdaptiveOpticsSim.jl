include("../2026-12-20-injection/setup.jl")
include("../2026-12-20-injection/camera.jl")
include("../2026-12-20-injection/sweep.jl")

function learn(readout, skies)
    # Average the midpoints of independent push-pull measurements.
    pairs = [(readout(p, j, -10), readout(p, j, 10)) for p in skies, j in 1:4]
    offset = mean((a + b) / 2 for (a, b) in pairs)
    response = stack(mean((b - a) / 20 for (a, b) in col) for col in eachcol(pairs))
    return (; offset, response)
end

# Previous-to-current ratio for a 5 Hz sine ending at phase π/4.
const drift_ratio = sinpi(0.25 - 2 * 5 * 0.0005) / sinpi(0.25)
function estimates(model, previous, current, kind)
    centered = if kind == :reversal
        (current - previous) / 2
    elseif kind == :drift
        r = drift_ratio
        (current - model.offset + r * (previous - model.offset)) / (1 + r^2)
    else
        (current + previous) / 2 - model.offset
    end
    return (; centered, gain=centered ./ diag(model.response),
        full=model.response \ centered)
end

function evaluate(io, cams, phot, fields, support, seed, kind, j, h, sky, commands)
    truth = zeros(4)
    truth[j] = h
    surface(x) = reshape(fields * x, size(sky))
    input = sky + surface(truth)
    for (method, x) in pairs(commands)
        image = image_at(cams.science, input - surface(x))
        rms = 1e9 * std(surface(x)[support]; corrected=false)
        cross = norm(x[setdiff(1:4, j:j)])
        for (band, ids) in zip(BANDS, phot.bins)
            row = (seed, kind, probe_ids[j], h, method, x[j], x[j] - h, cross, rms,
                sum(image), first(band), last(band) + 1, mean(view(image, ids)) / phot.peak)
            println(io, join(row, ','))
        end
    end
    flush(io)
end

function experiment(root, caldir, folder)
    mkpath(folder)
    reg = upstream(root)
    ctrl = controller(root)
    fields = directions(reg, caldir, probe_ids)
    function track(seed)
        frames = fast_track(root, reg, ctrl, B.HostComputeDevice(),
            StreamGraphExecution(), seed, 2, folder)
        return map(x -> Float64.(x), frames)
    end
    cams = cameras_for_sweep(root, reg)
    flat = Float64.(reg.s.flat)
    phot = photometry(cams, flat)
    ref = sense(cams, flat)
    fit = calibrate(cams, flat, fields)
    function readout(p, j, h)
        injected = p + reshape(h .* fields[:, j], size(p))
        return recover(fit, sense(cams, injected), ref)
    end
    model = learn(readout, [last(track(seed)) for seed in 111:112])
    @assert cond(model.response) < 10
    open(joinpath(folder, "response.csv"), "w") do io
        println(io, "mode,offset_nm,m1,m2,m29,m30")
        for j in 1:4
            println(io, join((probe_ids[j], model.offset[j], model.response[j, :]...), ','))
        end
    end
    open(joinpath(folder, "science.csv"), "w") do io
        println(io, "seed,signal,mode,nm,method,estimate_nm,error_nm,cross_nm,rms_nm,flux,inner,outer,contrast")
        for seed in 113:116
            p, q = track(seed)
            before = readout(p, 3, 0)
            null = readout(q, 3, 0)
            for j in 3:4
                earlier = Dict(h => readout(p, j, h) for h in (-10, 10))
                for h in (-10, 0, 10)
                    current = iszero(h) ? null : readout(q, j, h)
                    truth = zeros(4)
                    truth[j] = h
                    for kind in (:static, :reversal, :drift)
                        previous = if iszero(h)
                            before
                        elseif kind == :drift
                            readout(p, j, drift_ratio * h)
                        else
                            earlier[kind == :reversal ? -h : h]
                        end
                        candidate = estimates(model, previous, current, kind)
                        commands = (; uncorrected=zeros(4), flat=current,
                            paired=current - null, perfect=truth, candidate...)
                        evaluate(io, cams, phot, fields, reg.support, seed,
                            kind, j, h, q, commands)
                    end
                end
            end
        end
    end
    @assert sense(cams, flat) == ref
    @assert maximum(image_at(cams.clear, flat)) == phot.peak
end

abspath(PROGRAM_FILE) == (@__FILE__) && experiment(ARGS...)
