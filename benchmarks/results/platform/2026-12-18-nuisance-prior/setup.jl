first(ARGS) in ("amd", "cpu") || error("expected amd or cpu")
include("../2026-12-18-modal-leakage/setup.jl")
include("../2026-12-18-modal-leakage/split.jl")
include("../2026-12-18-modal-leakage/acquire.jl")
const TRAIN_SKIES = 97:104
const TEST_SKIES = 105:108
include("../2026-12-18-nuisance-fit/acquire.jl")
include("../2026-12-18-nuisance-fit/calibration.jl")
include("../2026-12-18-nuisance-fit/fit.jl")
include("../2026-12-18-nuisance-fit/recovery.jl")
include("../2026-12-18-nuisance-fit/verify.jl")
