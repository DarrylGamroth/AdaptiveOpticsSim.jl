# Load AMDGPU before the shared harness so the backend extension is available.
import AMDGPU
include("amdgpu/compiler_regressions.jl")
include("runtests_gpu_target_common.jl")
run_gpu_backend_target(AdaptiveOpticsSim.Backends.AMDGPUBackendTag)
include("gpu_hil_command_adoption.jl")
run_gpu_hil_command_adoption(AMDGPU.ROCArray, AMDGPU.stream, AMDGPU.HIP.isdone)

include("amdgpu/fresnel_fft.jl")
include("amdgpu/pyramid_fft.jl")
