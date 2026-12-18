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

include("../2026-12-18-alternating-probes/protocol.jl")
include("../2026-12-18-alternating-probes/acquire.jl")
include("../2026-12-18-atmospheric-floor/observe.jl")
include("../2026-12-18-atmospheric-floor/projection.jl")

mkpath(scratch)
mkpath(folder)
target = B.compute_device(device(zeros(Float32, 1)))
execution = backend == "cpu" ? StreamGraphExecution() : CapturedGraphExecution()
reg = instrument(abspath(root), target, execution)
