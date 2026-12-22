# Keep optional backend loading ahead of the shared harness, which loads
# AdaptiveOpticsSim and its CUDA extension.
import CUDA
include("runtests_gpu_target_common.jl")
run_gpu_backend_target(AdaptiveOpticsSim.Backends.CUDABackendTag)
include("calibration_measurement.jl")
test_calibration_measurement(CUDABackend())
withenv("ADAPTIVEOPTICS_TEST_SNAPSHOT_CUDA" => "true") do
    include("testsets/output_snapshot.jl")
end
include("cuda/captured_storage.jl")
include("cuda/prepared_context.jl")
include("cuda/prepared_wait.jl")
include("cuda/optical_quantities.jl")
include("cuda/optical_train.jl")
include("cuda/fft_tuning.jl")
include("cuda/graph_fft.jl")
include("cuda/plane_fft.jl")
include("cuda/pyramid_fft.jl")
include("cuda/sensor_fft.jl")
include("cuda/geometric_slopes.jl")
include("cuda/kernel_completion.jl")
include("cuda/centering_precision.jl")

include("cuda/hil_boundary.jl")
include("gpu_hil_command_adoption.jl")
run_gpu_hil_command_adoption(CUDA.CuArray, CUDA.stream, CUDA.isdone)

include("cuda/operator_calibration.jl")
include("cuda/iterative_tomography.jl")

include("grid_response.jl")
GridResponseTests.exercise(CUDA.CuArray)

include("matrix_free_lift.jl")
MatrixFreeLiFTTests.exercise(CUDA.CuArray, AdaptiveOpticsSim.Backends.CUDABackend())

include("bounded_optics.jl")
BoundedOpticsTests.exercise(CUDA.CuArray, AdaptiveOpticsSim.Backends.CUDABackend())

include("review_regressions.jl")
SimulatorReviewTests.exercise(CUDA.CuArray, CUDABackend())
SimulatorReviewTests.temporal_capture(CUDA.CuArray, CUDABackend())
