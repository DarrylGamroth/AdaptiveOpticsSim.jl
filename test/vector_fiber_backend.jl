# Run with one selector and its backend environment.
# Example: julia --project=test/cuda test/vector_fiber_backend.jl cuda
using Test
using TOML

const selected_backend = only(ARGS)
if selected_backend == "cuda"
    import CUDA
    CUDA.functional() || error("CUDA test requires an available device")
    CUDA.allowscalar(false)
    const to_device = CUDA.CuArray
elseif selected_backend == "amdgpu"
    import AMDGPU
    AMDGPU.functional() || error("AMDGPU test requires an available device")
    AMDGPU.allowscalar(false)
    const to_device = AMDGPU.ROCArray
elseif selected_backend == "cpu"
    const to_device = identity
else
    error("expected cuda, amdgpu, or cpu")
end

using AdaptiveOpticsSim: InvalidConfiguration
using AdaptiveOpticsSim.Optics
include("vector_fiber_reference.jl")

@testset "Jones and fiber kernels ($selected_backend)" begin
    check_vortex_centers(to_device)
    for T in (Float32, Float64)
        check_vector_reference(T, to_device)
        check_fiber_reference(T, to_device)
    end
end
