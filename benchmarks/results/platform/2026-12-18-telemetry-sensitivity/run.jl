# See README.md for the execution order and dependencies.
const backend, root, scratch, caldir, folder = ARGS
using LinearAlgebra, Serialization
BLAS.set_num_threads(1)
if backend == "cu"
    import CUDA
    CUDA.allowscalar(false)
    device = CUDA.CuArray
elseif backend == "amd"
    import AMDGPU
    AMDGPU.allowscalar(false)
    device = AMDGPU.ROCArray
elseif backend == "cpu"
    import FFTW
    FFTW.set_num_threads(1)
    device = Array
else
    error("expected cu, cpu or amd")
end
include("../2026-12-17-modal-calibration/optical.jl")
include("../2026-12-17-calibration-convergence/measure.jl")
include("../2026-12-17-modal-calibration/upstream.jl")
include("../2026-12-17-residual-calibration/tracks.jl")
include("../2026-12-17-residual-calibration/targets.jl")
include("../2026-12-17-state-calibration/common.jl")
include("../2026-12-17-weighted-calibration/acquire.jl")
include("../2026-12-17-weighted-calibration/projection.jl")
include("../2026-12-17-weighted-calibration/estimation.jl")
include("../2026-12-17-weighted-calibration/verify.jl")
include("telemetry.jl")
include("pupil.jl")
include("optics.jl")
include("reconstruct.jl")
include("score.jl")
include("verify.jl")

function run_study(device, backend, root, scratch, caldir, folder)
    mkpath(scratch)
    mkpath(folder)
    target = B.compute_device(device(zeros(Float32, 1)))
    execution = backend == "cpu" ? StreamGraphExecution() : CapturedGraphExecution()
    reg = instrument(root, target, execution)
    if backend == "cu"
        collect_residuals(reg, root, target, execution, scratch, folder)
        estimate_tracks(reg, root, scratch, folder)
        flat_probes(reg, caldir, scratch)
        serialize(joinpath(scratch, "nominal.bin"), observation(reg.s, reg.s.flat))
        observe_test(reg, caldir, scratch)
    else
        test_anchors(reg, caldir, scratch, backend)
    end
    project_tracks(device, backend, caldir, scratch, folder)
    score_tracks(backend, scratch, folder)
    if backend == "amd"
        check_predictions(scratch, folder)
        check_recovery(folder)
        direct_check(scratch, caldir, folder)
        check_precision(scratch, folder)
    end
end

run_study(device, backend, abspath(root), scratch, caldir, folder)
