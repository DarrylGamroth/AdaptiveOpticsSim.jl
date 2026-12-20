import CUDA
import AdaptiveOpticsSim
CUDA.functional() || error("CUDA hardware is required for matrix-free tomography")
CUDA.allowscalar(false)
include("../iterative_tomography.jl")
IterativeTomographyTests.exercise(CUDA.CuArray, AdaptiveOpticsSim.Calibration.GPUArrayBuildBackend(
    AdaptiveOpticsSim.Backends.CUDABackendTag))
