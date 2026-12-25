# Run in a fresh process only. Specialize the graph completion seam for this
# process to inject a failed status *after* the real device work completes.
using AMDGPU, AdaptiveOpticsSim, AdaptiveOpticsSim.AlgorithmGraphs, AdaptiveOpticsSim.Backends
using FFTW, LinearAlgebra, Test
include("../Multirate.jl")
using .Multirate

AMDGPU.functional() || error("a local AMDGPU device is required")
AMDGPU.allowscalar(false)
BLAS.set_num_threads(1)
FFTW.set_num_threads(1)
const TARGET = compute_device(ROCArray(zeros(Float32, 1)))
const STOP = ModelTimestamp(10_000_000)
const failed_stream = Ref{Union{Nothing,AMDGPU.HIPStream}}(nothing)
const completion_errors = Ref(0)
const DeviceContext = Base.get_extension(AdaptiveOpticsSim,
    :AdaptiveOpticsSimAMDGPUExt).AMDGPUPreparedDeviceExecutionContext

function AlgorithmGraphs._synchronize_graph!(
        ::AlgorithmGraphs._PreparedCapturedGraphExecution, context::DeviceContext)
    AMDGPU.synchronize(context.stream; blocking=true)
    if context.stream == failed_stream[]
        completion_errors[] += 1
        error("injected completion error")
    end
    return nothing
end

caller_stream() = AMDGPU.stream()
include("../device_recovery.jl")
