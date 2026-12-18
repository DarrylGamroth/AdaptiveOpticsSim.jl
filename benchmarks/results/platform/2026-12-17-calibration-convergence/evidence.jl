function evidence(reg, data, folder)
    s = reg.s
    open(joinpath(folder, "$(s.name)-archive.csv"), "w") do io
        println(io, "quantity,error")
        function compare(name, matrix)
            reference = archived(s, name)
            error = relative(matrix[:, 1:8], reference)
            println(io, name, ",", error)
            @assert error < 0.05
        end
        compare("command-projection", data.commands)
        compare("pupil-modes", data.pupil)
        for (arm, pixels, _) in branches(s, data, 8)
            compare("$arm-interaction-matrix", data.full[pixels, :])
            compare("$arm-half-interaction-matrix", data.half[pixels, :])
        end
    end
    open(joinpath(folder, "$(s.name)-basis.csv"), "w") do io
        println(io, "first_mode,cycles_x,cycles_y,peak_poke_command")
        for (i, freq) in enumerate(eachrow(data.freq))
            peak = maximum(abs, data.physical[:, 2i-1:2i]) * s.recipe["poke_m"]
            println(io, join((2i-1, 2freq[1], 2freq[2], peak), ','))
        end
    end
end
