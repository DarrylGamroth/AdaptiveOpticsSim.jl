using AMDGPU
using AdaptiveOpticsSim.AlgorithmGraphs
using AdaptiveOpticsSim.Backends
using FFTW, LinearAlgebra, Test
include("../Multirate.jl")
using .Multirate

AMDGPU.functional() || error("this selector requires a local AMDGPU device")
AMDGPU.allowscalar(false)
BLAS.set_num_threads(1)
FFTW.set_num_threads(1)
const M = Multirate
const TARGET = compute_device(ROCArray(zeros(Float32, 1)))
const STOP = ModelTimestamp(10_000_000)
@show VERSION AMDGPU.device() TARGET

include("../accelerator_tests.jl")

caller_stream() = AMDGPU.stream()
ready_event() = AMDGPU.HIP.HIPEvent(caller_stream(); do_record=false)
record_ready!(event) = AMDGPU.HIP.record(event)
wait_ready!(event, stream) =
    AMDGPU.HIP.hipStreamWaitEvent(stream, event, AMDGPU.HIP.hipEventWaitDefault)

include("../device_tests.jl")
include("../placement_tests.jl")
