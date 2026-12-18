# Independent of the camera used for calibration. Controls that have very
# different spatial support are probed at equal measured pupil RMS.
function holdouts(reg, basis, scratch, label, sizes; draws=4)
    s = reg.s
    flat = measurement(observation(s, s.flat))
    open(joinpath(scratch, "holdouts-$label.bin"), "w") do io
        serialize(io, flat)
        for n in sizes
            for i in 1:draws
                amplitude = isodd(i) ? 0.625 : 2.5
                x = challenge(reg, basis, n; amplitude, seed=20261218+i)
                images = observation(s, x.field)
                serialize(io, (; n, i, amplitude, a=x.a, y=measurement(images)-flat))
            end
            println("sample ", label, " ", n)
            flush(io)
            flush(stdout)
        end
    end
end

function half_checks(reg, basis, scratch, label, indices)
    s = reg.s
    h = Float32(s.recipe["poke_m"] * 1e9 / 2)
    for j in indices
        field = s.response.surface(basis.commands[:, j] .* 1f-9) - s.flat
        y = probe(s, field, h)
        serialize(joinpath(scratch, "half-$label-$j.bin"), y)
        println("sample half ", label, " ", j)
        flush(stdout)
    end
end

function corrected_reference(reg, frames, scratch, label)
    y = observation(reg.s, first(frames))
    serialize(joinpath(scratch, "images-$label-screen.bin"), y)
    println("image ", label, " screen ", map(sum, y))
end
