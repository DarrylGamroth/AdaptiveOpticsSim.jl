# See README.md for the execution order and dependencies.
const backend, root, scratch, caldir, dest, folder = ARGS
using LinearAlgebra, Serialization
BLAS.set_num_threads(4)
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
    FFTW.set_num_threads(4)
    device = Array
else
    error("expected cu, cpu or amd")
end
include("../2026-12-17-modal-calibration/common.jl")
include("../2026-12-17-modal-calibration/optical.jl")
include("../2026-12-17-calibration-convergence/measure.jl")
include("../2026-12-17-modal-calibration/upstream.jl")
include("../2026-12-17-modal-calibration/basis.jl")
include("../2026-12-17-modal-calibration/replay.jl")
include("tracks.jl")
include("exposures.jl")
include("detector.jl")
include("targets.jl")
include("fit.jl")
include("evaluate.jl")
include("response.jl")
include("experiment.jl")
include("feedback.jl")

function run_study(device, backend, root, scratch, caldir, dest, folder)
    mkpath(scratch)
    mkpath(folder)
    target = B.compute_device(device(zeros(Float32, 1)))
    execution = backend == "cpu" ? StreamGraphExecution() : CapturedGraphExecution()
    reg = instrument(root, target, execution)
    if backend == "cu"
        generate_tracks(root, reg, controller(root), target, execution, folder, scratch,
            (validation_seeds..., training_seeds...))
        acquire_tracks(reg, scratch, backend, (training_seeds..., validation_seeds...))
        fit_tracks(reg, scratch, caldir, dest, folder)
    else
        acquire_tracks(reg, scratch, backend, validation_seeds)
    end
    evaluate_tracks(reg, device, backend, scratch, caldir, dest, folder)
    if backend == "cu"
        for subdir in ("", "response")
            feedback(reg, joinpath(folder, subdir), scratch, caldir, joinpath(dest, subdir),
                backend, validation_seeds)
        end
    elseif backend == "cpu"
        anchors(scratch, folder, "cu", validation_seeds)
    else
        anchors(scratch, folder, "amd", validation_seeds)
    end
end

run_study(device, backend, root, scratch, caldir, dest, folder)
