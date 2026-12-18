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
include("acquire.jl")
include("projection.jl")
include("estimation.jl")
include("forecast.jl")
include("accumulation.jl")
include("verify.jl")

function run_comparison(device, backend, root, scratch, caldir, folder)
    mkpath(scratch)
    mkpath(folder)
    target = B.compute_device(device(zeros(Float32, 1)))
    execution = backend == "cpu" ? StreamGraphExecution() : CapturedGraphExecution()
    reg = instrument(root, target, execution)
    if backend == "cu"
        collect_skies(reg, root, target, execution, scratch, folder)
        observe_cycles(reg, caldir, scratch)
    else
        observe_anchors(reg, caldir, scratch, backend)
    end
    for seed in SEEDS
        process_seed(device, backend, seed, caldir, scratch)
    end
    evaluate_windows(backend, scratch, folder)
    static_forecast(backend, scratch, folder)
    accumulate_static(device, backend, caldir, scratch, folder)
    if backend == "amd"
        check_native(scratch, folder)
        check_scores(folder)
        check_accumulation(folder)
    end
end

run_comparison(device, backend, abspath(root), scratch, caldir, folder)
