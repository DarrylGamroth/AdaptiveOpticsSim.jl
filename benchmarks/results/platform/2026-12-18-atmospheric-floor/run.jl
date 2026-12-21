# See METHODS.md for the execution order and dependencies.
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

include("../2026-12-18-alternating-probes/protocol.jl")
include("../2026-12-18-alternating-probes/acquire.jl")
include("observe.jl")
include("projection.jl")
include("timing.jl")
include("score.jl")
include("verify.jl")
include("pupil.jl")

function run_floor(device, label, root, scratch, caldir, folder)
    mkpath(scratch)
    mkpath(folder)
    target = B.compute_device(device(zeros(Float32, 1)))
    execution = label == "cpu" ? StreamGraphExecution() : CapturedGraphExecution()
    reg = instrument(root, target, execution)
    if label == "cu"
        floor_tracks(reg, root, target, execution, scratch, folder)
        floor_calibration(reg, caldir, scratch, folder)
    else
        native_floor(reg, caldir, scratch, label)
    end
    floor_projection(device, label, reg, scratch, caldir)
    evaluate_floor(scratch, folder, label)
    if label == "cu"
        pupil_means(reg, caldir, scratch, folder)
        verify_ordinary(reg, caldir, floor_fits(scratch, caldir), folder)
    end
    if label == "amd"
        fits = floor_fits(scratch, caldir)
        verify_pixels(scratch, folder, fits)
        verify_fits(fits, folder)
        verify_native(scratch, folder)
        verify_native_modes(scratch, folder, fits)
        verify_floor(scratch, folder)
    end
end

run_floor(device, backend, abspath(root), scratch, caldir, folder)
