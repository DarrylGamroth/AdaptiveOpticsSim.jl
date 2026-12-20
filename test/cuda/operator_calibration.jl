import CUDA
import AdaptiveOpticsSim
CUDA.functional() || error("CUDA hardware is required for operator calibration")
CUDA.allowscalar(false)
include("../operator_calibration.jl")
OperatorCalibrationTests.exercise(CUDA.CuArray, AdaptiveOpticsSim.Backends.CUDABackend())
