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
include("common.jl")
include("atmosphere.jl")
include("validate.jl")

function run_experiment(device, backend, root, scratch, caldir, folder)
    mkpath(scratch)
    mkpath(folder)
    target = B.compute_device(device(zeros(Float32, 1)))
    execution = backend == "cpu" ? StreamGraphExecution() : CapturedGraphExecution()
    reg = instrument(root, target, execution)
    if backend == "cu"
        sky_tracks(reg, root, target, execution, scratch, folder)
        state_changes(reg, scratch, folder)
        record_blocks(reg, caldir, scratch)
        flat_probes(reg, caldir, scratch)
        flat = deserialize(joinpath(scratch, "nominal.bin"))
        radiometry(flat, caldir, folder)
        verify_detector(flat, folder)
        build_samples(scratch, folder)
        fit_cameras(scratch, folder)
        detector_budget(scratch, folder)
    else
        native_inputs(reg, caldir, scratch, backend)
    end
    recover(device, backend, scratch, folder)
    if backend == "amd"
        native_parity(scratch, folder)
        validate_scores(folder)
    end
end

run_experiment(device, backend, abspath(root), scratch, caldir, folder)
