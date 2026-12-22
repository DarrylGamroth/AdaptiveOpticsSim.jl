include("common.jl")
@assert backend == "cuda"
for side in sides
    GC.gc(true)
    CUDA.reclaim()
    println("Preparing ", side)
    flush(stdout)
    report = on_grid(side) do
        C.calibrate_system(application, bundle(side); target, execution,
            observer=(_, _, _, system, _) -> check_grid(system, side))
    end
    println(side, " rank ", report["retained_rank"], " / ", report["mode_count"])
    flush(stdout)
end
