# Detector-plane contrast uses a reference through the same optics, with
# a known input tilt. Report an annulus safely inside the square detector.
function contrast_scale(s)
    N = size(s.flat, 1)
    tilt = Float32[(i - (N+1)/2) * 10 * 1.55e-6 / N for i in 1:N, j in 1:N]
    psf = frame(s, s.unfringed, tilt)
    peak, index = findmax(psf)
    center = (size(psf) .+ 1) ./ 2
    radius(i) = hypot((Tuple(i) .- center)...)
    scale = radius(index) / 10
    @assert 8 < scale < 11
    region = findall(i -> 4 <= radius(i)/scale <= 9, CartesianIndices(psf))
    println("contrast ", (peak, index, scale, length(region)))
    return (; peak, region)
end

function integrate!(a, map, error; gain=0.05, limit=0.2)
    estimate = transpose(map) * error
    a .-= gain .* estimate
    hits = count(x -> abs(x) > limit, a)
    # Diagnostic saturation only. The existing receiver would disarm.
    clamp!(a, -limit, limit)
    return maximum(abs, estimate), hits
end

function replay(reg, basis, frames, caldir, n, flat, scale, path)
    s = reg.s
    enabled = n >= 0
    maps = cal_maps(caldir, max(0, n))
    order = size(maps.low, 2)
    a = zeros(Float32, order + max(n, 0))
    surface = zero(s.flat)
    low = zero(flat.low)
    f, u = zero(flat.f), zero(flat.u)
    open(path, "w") do io
        println(io, "step,rms_nm,contrast,low_peak_nm,scc_peak_nm,low_clips,scc_clips,command_nm")
        for (t, residual) in enumerate(frames)
            # The previous command is held over a complete four-frame period.
            opd = residual + surface
            low .+= frame(s, s.llowfs, opd)
            fringed = iseven(div(t-1, 20))
            arm, image = fringed ? (s.scc, f) : (s.unfringed, u)
            (t-1) % 20 == 0 && fill!(image, 0)
            current = frame(s, arm, opd)
            image .+= current
            contrast = fringed ? NaN : mean(Float64, view(current, scale.region)) / scale.peak
            rms = std(Float64.(opd[reg.support]); corrected=false) * 1e9
            l, h, lc, hc = NaN, NaN, 0, 0
            if t % 4 == 0 && enabled
                l, lc = integrate!(view(a, 1:order), maps.low, pixels(low ./ 4 - flat.low))
                fill!(low, 0)
                if n > 0 && t >= 40 && t % 20 == 0
                    error = pixels((f - u) ./ 20 - (flat.f - flat.u))
                    h, hc = integrate!(view(a, order+1:length(a)), maps.high, error)
                end
                surface = incident(reg, basis, a) - s.flat
            end
            println(io, join((t, rms, contrast, l, h, lc, hc, norm(a)), ','))
            t % 20 == 0 && flush(io)
        end
    end
end

function replay_cases(reg, basis, frames, caldir, sizes, folder, backend)
    flat = observation(reg.s, reg.s.flat)
    scale = contrast_scale(reg.s)
    for n in sizes
        path = joinpath(folder, "replay-$backend-$n.csv")
        replay(reg, basis, frames, caldir, n, flat, scale, path)
        println("replay ", backend, " ", n, " ", length(frames))
        flush(stdout)
    end
end
