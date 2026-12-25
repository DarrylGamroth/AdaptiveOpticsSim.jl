# Run in a fresh process only. Specialize the graph completion seam for this
# process to inject a failed status *after* the real device work completes.
using CUDA, AdaptiveOpticsSim, AdaptiveOpticsSim.AlgorithmGraphs, AdaptiveOpticsSim.Backends
using FFTW, LinearAlgebra, Test
include("../Multirate.jl")
using .Multirate

CUDA.functional() || error("a local CUDA device is required")
CUDA.allowscalar(false)
BLAS.set_num_threads(1)
FFTW.set_num_threads(1)
const TARGET = compute_device(CuArray(zeros(Float32, 1)))
const STOP = ModelTimestamp(10_000_000)
const failed_stream = Ref{Union{Nothing,CUDA.CuStream}}(nothing)
const completion_errors = Ref(0)
const DeviceContext = Base.get_extension(AdaptiveOpticsSim,
    :AdaptiveOpticsSimCUDAExt).CUDAPreparedDeviceExecutionContext

function AlgorithmGraphs._synchronize_graph!(
        ::AlgorithmGraphs._PreparedCapturedGraphExecution, context::DeviceContext)
    CUDA.synchronize(context.stream)
    if context.stream == failed_stream[]
        completion_errors[] += 1
        error("injected completion error")
    end
    return nothing
end

caller_stream() = CUDA.stream()
include("../device_recovery.jl")
