# With CUDA 6.6, use a Proper build that supports the CUDA 6.6 cuFFT plan type.
# Run with julia --project=<CUDA/Proper environment> test/cuda_external_pupil.jl
using Test, AdaptiveOpticsSim, Proper, CUDA
using AdaptiveOpticsSim.AlgorithmGraphs
import AdaptiveOpticsSim.Backends

CUDA.allowscalar(false)
include("external_pupil_optics_fixture.jl")
test_external_pupil_optics(Backends.compute_device(CUDA.zeros(Float64,1)))
