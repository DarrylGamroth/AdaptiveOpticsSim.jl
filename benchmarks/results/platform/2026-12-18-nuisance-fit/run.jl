# Run amd then cpu in a fresh shared scratch directory.
first(ARGS) in ("amd", "cpu") || error("expected amd or cpu")
include("../2026-12-18-modal-leakage/setup.jl")
include("../2026-12-18-modal-leakage/split.jl")
include("../2026-12-18-modal-leakage/acquire.jl")
const TEST_SKIES = (93, 94, 95, 96)
include("acquire.jl")
include("calibration.jl")
include("fit.jl")
include("recovery.jl")
include("verify.jl")

if backend == "amd"
    test_tracks!(reg, root, target, execution, scratch, folder)
end
observe_test(reg, caldir, scratch, backend)
if backend == "amd"
    rank_archive(caldir, scratch, folder)
end
render_challenge(reg, caldir, scratch, backend)
if backend == "amd"
    prepare_fits(reg, caldir, scratch, folder)
end
project_cases(device, backend, caldir, scratch)
if backend == "cpu"
    verify_projections(folder, scratch)
    verify_native(folder, scratch)
    verify_challenge(folder, scratch)
    recovery_scores(folder, scratch)
    summarize_scores(folder)
end
