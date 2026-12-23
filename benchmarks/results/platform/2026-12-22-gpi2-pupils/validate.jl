isdefined(Main, :Calibration) || include("common.jl")

function validate(n; directory=work)
    recipe = recipe_for(n)
    path = joinpath(directory, "validation-cpu-$n-$n.yaml")
    receipt = Calibration.read_bundle(bundle(n)).report
    @assert receipt["recipe"] == recipe
    function inspect(_, _, _, system, _; kwargs...)
        check_grid(system, n)
    end
    report = C.validate(Val(:pyramid), application, recipe, bundle(n), path;
        target, execution, steps=48, observer=inspect)
    @assert report["passed"] && report["production"]["dark_rejection_and_recovery_checked"]
    @assert report["prescription_identity"] == receipt["source_prescription_identity"]
    println("validated ", n, " ", report["production"]["trailing_mean_residual_ratio"])
    flush(stdout)
end

if abspath(PROGRAM_FILE) == @__FILE__
    for n in sizes
        GC.gc()
        validate(n)
    end
end
