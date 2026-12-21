# Run amd then cpu with shared, initially empty scratch.
include("setup.jl")
include("training.jl")
include("regularize.jl")
include("comparison.jl")

if backend == "amd"
    test_tracks!(reg, root, target, execution, scratch, folder)
end
observe_test(reg, caldir, scratch, backend)
if backend == "amd"
    training_tracks!(reg, root, target, execution, scratch, folder)
    prepare_priors(reg, caldir, scratch, folder)
end
project_cases(device, backend, caldir, scratch)
if backend == "cpu"
    verify_projections(folder, scratch)
    verify_native(folder, scratch)
    recovery_scores(folder, scratch)
    summarize_scores(folder)
    compare_skies(folder)
end
