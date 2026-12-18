# Optional Proper target. Keep the core-only construction check before loading Proper.
using AdaptiveOpticsSim.AlgorithmGraphs
using Test
include("../external_pupil_contract.jl")
@testset "Proper is optional" begin
    @test_throws AlgorithmGraphError proper_optical_train_node_factory()(:missing,
        (resolution=8, diameter_m=0.01, wavelength_um=1.55, steps=()), (;))
end
include("../test_proper_optical_train.jl")
include("runtime_opd.jl")
include("prepared_train.jl")
check_prepared_train(Array,AdaptiveOpticsSim.Backends.HostComputeDevice())
include("external_pupil.jl")
include("external_pupil_chopping.jl")
include("../external_pupil_layout.jl")
test_external_pupil_layout(AdaptiveOpticsSim.Backends.HostComputeDevice(), StreamGraphExecution())
include("shared_prefix.jl")
include("camera_graph.jl")
include("camera_pixels.jl")
check_camera_pixels(Array)
include("external_pupil_warmup.jl")
include("external_pupil_precision.jl")
include("compiled_paths.jl")

include("field_response.jl")
test_proper_response(Array)
include("differential.jl")
