module AdaptiveOpticsSimFilterGraphsExt

import AdaptiveOpticsSim
import FilterGraphs as FG
import FilterGraphAlgorithms
const FGA = FilterGraphAlgorithms
using FilterGraphAlgorithms: @algorithm
import KernelAbstractions: get_backend
using KernelAbstractions: @atomicreplace, @kernel

const AOG = AdaptiveOpticsSim.AlgorithmGraphs
const B = AdaptiveOpticsSim.Backends
const O = AdaptiveOpticsSim.Optics
proper_extension() = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimProperExt)

@enum OpticalFailure::UInt8 InvalidOpticalInput=1

function optical_capture_support(device)
    for (extension, backend, device_type) in (
        (:AdaptiveOpticsSimCUDAExt, :CUDA, :CuDevice),
        (:AdaptiveOpticsSimAMDGPUExt, :AMDGPU, :HIPDevice),
    )
        ext = Base.get_extension(AdaptiveOpticsSim, extension)
        ext === nothing && continue
        device isa getproperty(getproperty(ext, backend), device_type) && return FGA.SupportsCapture()
    end
    return FGA.NoCapture()
end

@kernel function check_optical_status!(status, validation, invalid)
    if any(!iszero, validation)
        @inbounds @atomicreplace status[1] Int32(0) => invalid
    end
end

include("filtergraphs/optical_train.jl")
include("filtergraphs/pixel_integration.jl")
include("filtergraphs/llowfs.jl")
include("filtergraphs/shack_hartmann.jl")
include("filtergraphs/emccd.jl")
include("filtergraphs/cmos.jl")
include("filtergraphs/detector_frame_layout.jl")
include("filtergraphs/camera_nodes.jl")
include("filtergraphs/shack_hartmann_camera.jl")
if isdefined(FG, :prepare_cpu_loan_node)
    include("filtergraphs/cpu_loans.jl")
end

end
