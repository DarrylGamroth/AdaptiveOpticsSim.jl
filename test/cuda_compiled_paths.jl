# Optional CUDA selector. CPU execution is a numerical oracle only.
include("proper/compiled_paths_helpers.jl")
using CUDA
import AdaptiveOpticsSim.Backends
CUDA.allowscalar(false)
BLAS.set_num_threads(1)
Backends.set_fft_provider_threads!(1)
const COMPILED_TARGET=Backends.AcceleratorComputeDevice(Backends.CUDABackend(),0)
const COMPILED_ARRAY=CuArray
const COMPILED_SYNCHRONIZE=CUDA.synchronize
include("proper/compiled_paths_gpu.jl")

@testset "Compiled edge storage eligibility" begin
    field=CUDA.zeros(ComplexF32,512,512)
    target=COMPILED_TARGET
    ext=Base.get_extension(AdaptiveOpticsSim,:AdaptiveOpticsSimCUDAExt)
    coefficients=Backends._prepare_mul_coefficients(field)
    @test AdaptiveOpticsSim.Optics._prepare_compiled_paths_mul_coefficients(
        CUDA.zeros(ComplexF32,8,8),coefficients) === coefficients
    if ext._compiled_paths_device_qualified(field)
        check_compiled_edge_storage(field, target)
        @test hasproperty(AdaptiveOpticsSim.Optics._prepare_compiled_paths_mul_coefficients(field,coefficients),:algorithm)
        CUDA.math_mode!(CUDA.PEDANTIC_MATH)
        try
            @test AdaptiveOpticsSim.Optics._prepare_compiled_paths_mul_coefficients(field,coefficients) === coefficients
        finally
            CUDA.math_mode!(CUDA.DEFAULT_MATH)
        end
    end
end

include("proper/compiled_paths_cuda_multiplication.jl")

include("proper/compiled_paths_resampling_batch.jl")
check_compiled_image_resampling_batch(CuArray,COMPILED_TARGET;captured=true)

include("proper/compiled_paths_branch_batch.jl")
check_compiled_branch_batch(CuArray,COMPILED_TARGET;captured=true)

check_compiled_input_groups(CuArray,COMPILED_TARGET;captured=true)

include("cuda_external_sample.jl")
