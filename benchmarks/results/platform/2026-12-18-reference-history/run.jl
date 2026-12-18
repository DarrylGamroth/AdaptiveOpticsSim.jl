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

include("collect.jl")
include("acquire.jl")
include("predict.jl")
include("recovery.jl")
include("../2026-12-18-telemetry-sensitivity/score.jl")
include("../2026-12-18-telemetry-sensitivity/verify.jl")
include("verify.jl")

function run_history(device, backend, root, scratch, caldir, folder)
    mkpath(scratch)
    mkpath(folder)
    target = B.compute_device(device(zeros(Float32, 1)))
    execution = backend == "cpu" ? StreamGraphExecution() : CapturedGraphExecution()
    reg = instrument(root, target, execution)
    if backend == "cu"
        record_tracks(reg, root, target, execution, scratch, folder)
        acquire_training(reg, scratch)
        acquire_test(reg, caldir, scratch)
    else
        native_samples(reg, caldir, scratch, backend)
    end
    reconstruct_images(device, backend, caldir, scratch, folder)
    if backend == "amd"
        check_native(scratch, folder)
        check_recovery(folder; methods=REFERENCES)
        check_images(folder)
        check_nulls(folder)
    end
end

run_history(device, backend, abspath(root), scratch, caldir, folder)
