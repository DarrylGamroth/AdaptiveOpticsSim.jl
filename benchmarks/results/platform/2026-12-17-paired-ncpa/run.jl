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
include("../2026-12-17-modal-calibration/common.jl")
include("../2026-12-17-modal-calibration/optical.jl")
include("../2026-12-17-calibration-convergence/measure.jl")
include("../2026-12-17-modal-calibration/upstream.jl")
include("../2026-12-17-residual-calibration/tracks.jl")
include("../2026-12-17-residual-calibration/exposures.jl")
include("../2026-12-17-residual-calibration/detector.jl")
include("../2026-12-17-residual-calibration/targets.jl")
include("input.jl")
include("injection_check.jl")
include("acquire.jl")
include("calibrate.jl")
include("roundtrip.jl")
include("frozen.jl")
include("recovery.jl")
include("parity.jl")
include("summarize.jl")

function run_pairs(device, backend, root, scratch, caldir, folder)
    mkpath(scratch)
    mkpath(folder)
    target = B.compute_device(device(zeros(Float32, 1)))
    execution = backend == "cpu" ? StreamGraphExecution() : CapturedGraphExecution()
    reg = instrument(root, target, execution)
    if backend == "cu"
        make_tracks(root, reg, scratch, folder, target, execution)
        calibrate_pairs(reg, caldir, scratch, folder)
    end
    if backend == "cpu"
        check_injection(reg, caldir, scratch, folder)
    end
    paired_tracks(reg, caldir, scratch, backend)
    fft_probes(folder, device, backend)
    if backend == "cu"
        frozen_control(reg, caldir, scratch, folder)
    end
    score_tracks(device, backend, "cu", caldir, scratch, scratch)
    if backend == "amd"
        score_tracks(device, backend, "amd", caldir, scratch, scratch)
        compare_anchors(scratch, folder)
        compare_native(scratch, folder)
        summarize(scratch, folder)
    end
end

run_pairs(device, backend, root, scratch, caldir, folder)
