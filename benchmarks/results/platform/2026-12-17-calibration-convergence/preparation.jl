# Offline fitting from measured responses, excluding acquisition and file I/O.
function time_fits(sp, sb, cal, cb, folder)
    open(joinpath(folder, "preparation.csv"), "w") do io
        println(io, "instrument,modes,trial,fit_ms")
        for (s, data, sizes) in ((sp, sb, (8, 112, 116, 120, 122)), (cal, cb, (8, 12)))
            for k in sizes
                reconstructors(s, data, k)
                for trial in 1:5
                    elapsed = @elapsed arms = reconstructors(s, data, k)
                    @assert all(a -> a.rank == k, arms)
                    println(io, join((s.name, k, trial, 1000elapsed), ','))
                end
            end
        end
    end
end
