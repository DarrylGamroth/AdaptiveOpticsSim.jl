# Run in an environment with this checkout, Proper, FilterGraphAlgorithms and FilterGraphs.
# Select cpu (default), cuda, or amdgpu as the first argument.
using AdaptiveOpticsSim, Proper, FilterGraphs, FilterGraphAlgorithms, LinearAlgebra, Test
using AdaptiveOpticsSim.AlgorithmGraphs
const B = AdaptiveOpticsSim.Backends
const O = AdaptiveOpticsSim.Optics

BLAS.set_num_threads(1)
B.set_fft_provider_threads!(1)

function llowfs_definition(target)
    shape = (8, 8)
    pitch = (0.0005, 0.0005)
    center = (5.0, 5.0)
    schema = "test.optical-cell-flux/1"
    steps = (
        (; op="add_opd", name="mirror", input="dm_opd", size=shape,
            axes=(1,2), sampling_m=pitch, center_pixel=center,
            schema="test.dm-opd/1", outside_opd_m=0.0),
        (; op="lens", focal_length_m=0.1),
        (; op="propagate", distance_m=0.07),
    )
    config = (; resolution=8, pupil_resolution=8, diameter_m=0.004, wavelength_um=1.4,
        output_schema=schema, steps)
    train = proper_optical_train_node_factory(T=Float32)(:optics, config, (;))
    pixels = pixel_integration_node(:pixels; T=Float32, input_shape=shape, output_shape=(5,6),
        input_sampling_m=pitch, output_sampling_m=(0.0008, 0.0007), input_center_pixel=center,
        output_center_pixel=(3.0, 3.5), input_schema=schema, output_schema="test.pixel-flux/1")
    buffer(value) = fill!(B.allocate_device_array(target, Float32, shape...), value)
    return algorithm_graph((train, pixels);
        inputs=(graph_input(:pupil_opd, :optics=>:pupil_opd, buffer(0)),
            graph_input(:pupil_amplitude, :optics=>:pupil_amplitude, buffer(1)),
            graph_input(:dm_opd, :optics=>:dm_opd, buffer(0))),
        links=(link(:optics=>:output, :pixels=>:input),),
        outputs=(graph_output(:intensity, :pixels=>:output),))
end

selection = get(ARGS, 1, "cpu")
if selection == "cuda"
    using CUDA
    @test CUDA.functional()
    CUDA.allowscalar(false)
    target = B.AcceleratorComputeDevice(B.CUDABackend(), 0)
elseif selection == "amdgpu"
    using AMDGPU
    @test AMDGPU.functional()
    AMDGPU.allowscalar(false)
    target = B.AcceleratorComputeDevice(B.AMDGPUBackend(), AMDGPU.device_id(AMDGPU.device()))
else
    @assert selection == "cpu"
    target = B.HostComputeDevice()
end
policy = selection == "cpu" ? StreamGraphExecution() : CapturedGraphExecution()

@testset "Standalone optical train and pixel integration" begin
    definition = llowfs_definition(target)
    reference = prepare_algorithm_graph(definition; target, execution=policy)
    recipe = O.llowfs_filter_graph(definition)
    checked = FilterGraphs.prepare_graph(recipe.document; algorithms=recipe.algorithms)
    graph = if selection == "cuda"
        FilterGraphs.prepare_captured_graph(checked, CUDA.device())
    elseif selection == "amdgpu"
        FilterGraphs.prepare_captured_graph(checked, AMDGPU.device())
    else
        checked
    end
    intensity = zeros(Float32, 5, 6)
    for sequence in 1:2
        inputs = (pupil_opd=zeros(Float32, 8, 8), pupil_amplitude=ones(Float32, 8, 8),
            dm_opd=Float32[sequence * 1e-8 * sin(i + j) for i in 1:8, j in 1:8])
        for (name, input) in pairs(inputs)
            AlgorithmGraphs.copyto_graph_input!(reference, name, input)
        end
        step_graph!(reference)
        expected = Array(graph_output(reference, :intensity))
        metadata = map(inputs) do _
            FilterGraphAlgorithms.SampleMetadata(sequence;
                timestamp_nanoseconds=(sequence - 1) * 1000,
                exposure_duration_nanoseconds=1000, terminal=true)
        end
        fill!(intensity, NaN32)
        @test FilterGraphs.process!((; intensity), graph, inputs, metadata) == (; intensity=true)
        @test intensity ≈ expected rtol=2f-6
    end
end
