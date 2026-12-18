# Compare actual CAL2 estimation with a lower bound from perfect knowledge
# of the incident pupil. Each QR projection is unrestricted in amplitude.
function projection_bound(reg, data, inputs, sizes, folder)
    Y = hcat((Float64.(frame[reg.support]) .* 1e9 for frame in inputs)...)
    Y .-= mean(Y; dims=1)
    open(joinpath(folder, "cal2-projection.csv"), "w") do io
        println(io, "modes,screen,best_pupil_nm")
        for k in sizes
            G = Float64.(data.pupil[:, 1:k])
            G .-= mean(G; dims=1)
            residual = Y - G * (qr(G) \ Y)
            for (i, column) in enumerate(eachcol(residual))
                println(io, join((k, i, norm(column) / sqrt(length(column))), ','))
            end
        end
    end
end

function extended(sr, sb, cr, cb, sp_inputs, cal_inputs, folder)
    # Continue the same turbulence realization beyond the selection screens.
    # Check deterministic replay before discarding the original prefix.
    function later(reg, original)
        frames = screens(reg; samples=32)
        @assert frames[1:8] == original
        return frames[9:end]
    end
    cal = later(cr, cal_inputs)
    sizes = (4, 8, 12, 14, 16)
    projection_bound(cr, cb, cal, sizes, folder)
    replay(cr, cb, cal, sizes, folder)
    replay(cr, cb, cal, (12,), mkpath(joinpath(folder, "llowfs")); fit=low_only)
    replay(sr, sb, later(sr, sp_inputs), (8, 96, 112, 120, 122, 128, 156), folder)
end
