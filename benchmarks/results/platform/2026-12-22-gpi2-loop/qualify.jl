include("common.jl")

# Apply the instrument's normal static and moving-atmosphere acceptance gates.
function qualify(side, training)
    path = joinpath(work, "validation-$backend-$side-$training.yaml")
    report = on_grid(side) do
        C.validate_system(application, bundle(training), path; target, execution, steps=48,
            observer=(_, _, _, system, _; kwargs...) -> check_grid(system, side))
    end
    @assert report["passed"] && report["production"]["dark_rejection_and_recovery_checked"]
    println("validated ", (backend, side, training), " residual ratio ",
        report["production"]["trailing_mean_residual_ratio"])
    flush(stdout)
    return nothing
end

for side in sides
    for training in unique((side, first(sides)))
        GC.gc(true)
        backend == "cuda" && CUDA.reclaim()
        qualify(side, training)
    end
end

if backend == "cuda"
    include("feedback.jl")
end
