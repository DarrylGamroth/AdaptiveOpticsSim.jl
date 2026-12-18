include("common.jl")
include("spiders.jl")
include("parity.jl")
include("measured_loop.jl")
using SHA
source, config, out, results, scratch = ARGS
isempty(readdir(mkpath(out))) || error("Use an empty bundle directory")
sp = measured_bundle(source, config, abspath(out))
serialize(joinpath(scratch, "sp.bin"), sp)
verify_bundle(Array, out, sp, "cpu")
measured_loop(sp, source, results)
open(joinpath(results, "spiders-inputs.sha256"), "w") do io
    for (sub, files) in (("SCC", ("valid-modes-to-actus", "valid-actus-to-modes",
            "invalid-modes-to-actus", "scc-modes-to-actus", "fourier-modes-to-actus",
            "differential-response-images-spotmasked", "mask-overall", "scc-image-to-actus",
            "default-gains")), ("LOWFS", ("lowfs-modes-to-actus", "default-gains",
            "image-mask", "image-to-modes", "differential-response-images")))
        for file in files
            path = joinpath(sub, file * ".fits")
            println(io, bytes2hex(open(sha256, joinpath(source, path))), "  ", path)
        end
    end
end
