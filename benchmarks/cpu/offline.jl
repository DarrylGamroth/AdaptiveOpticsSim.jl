include("cameras.jl")
check_lanes()
open(ARGS[1], "w") do io
    println(io, header)
    offline(io, ARGS[2], 1)
    if cores > 1
        GC.gc(true)
        offline(io, ARGS[2], cores)
    end
end
