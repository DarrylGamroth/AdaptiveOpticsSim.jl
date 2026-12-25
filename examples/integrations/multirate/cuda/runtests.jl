using CUDA
using AdaptiveOpticsSim.AlgorithmGraphs
using AdaptiveOpticsSim.Backends
using FFTW, LinearAlgebra, Test
include("../Multirate.jl")
using .Multirate

CUDA.functional() || error("this selector requires a local CUDA device")
CUDA.allowscalar(false)
BLAS.set_num_threads(1)
FFTW.set_num_threads(1)
const M = Multirate
const TARGET = compute_device(CuArray(zeros(Float32, 1)))
const STOP = ModelTimestamp(10_000_000)
@show VERSION CUDA.device() TARGET

include("../accelerator_tests.jl")

caller_stream() = CUDA.stream()
ready_event() = CUDA.CuEvent(CUDA.EVENT_DISABLE_TIMING)
record_ready!(event) = CUDA.record(event)
wait_ready!(event, stream) = CUDA.wait(event, stream)

include("../device_tests.jl")
include("../placement_tests.jl")
