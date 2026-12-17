# Run from the package root with the matching GPU test environment.
if only(ARGS) == "cu"
    import CUDA
elseif only(ARGS) == "amd"
    import AMDGPU
else
    error("Expected cu or amd")
end
include(joinpath(pwd(), "test", "runtests_gpu_target_common.jl"))
B = only(ARGS) == "cu" ? Backends.CUDABackendTag : Backends.AMDGPUBackendTag
require_backend_target!(B)
include(joinpath(pwd(), "test", only(ARGS) == "cu" ?
    "cuda/modulation_batch_policy.jl" : "amdgpu/pyramid_fft.jl"))
@testset "Pyramid replay and geometry" begin
    storage = Backends.gpu_backend_array_type(B)
    check_opd_composition(storage)
    check_edge_modulation(backend_selector(B), grouped_allocation_stats(B))
    run_optional_sodium_layer_profile_wfs(B, storage)
    check_pyramid_reuse(storage)
    run_optional_pyramid_fractional_shift_checks(B, storage)
    run_pyramid_fft_checks(storage)
    run_captured_wfs_replay_smoke(B)
    test_grouped_sources(backend_selector(B), grouped_allocation_stats(B))
end
