# Run with AdaptiveOpticsSim, Proper, FilterGraphAlgorithms, and FilterGraphs. Pass cuda or amdgpu to exercise captured execution.
using AdaptiveOpticsSim, Proper, FilterGraphAlgorithms, FilterGraphs, Test
const A = AdaptiveOpticsSim.AlgorithmGraphs
const B = AdaptiveOpticsSim.Backends
const O = AdaptiveOpticsSim.Optics

@testset "GPI2 modal calibration admission" begin
    node = A.modal_opd_expansion_node(:tiptilt; pupil_rows=2, pupil_columns=3, mode_count=2,
        coefficients_schema="test.tiptilt/1", opd_schema="test.opd/1",
        basis_schema="test.basis/1", pupil_support_schema="test.pupil-support/1")
    basis = cat(fill(1f0, 2, 3), fill(2f0, 2, 3); dims=3)
    support = fill(true, 2, 3)
    function definition(basis, support)
        return A.algorithm_graph((node,);
            inputs=(A.graph_input(:tiptilt, :tiptilt=>:coefficients, zeros(Float32, 2)),),
            outputs=(A.graph_output(:opd, :tiptilt=>:opd),),
            parameters=(A.sparse_parameter(:tiptilt=>:pupil_support, support),
                A.sparse_parameter(:tiptilt=>:basis, basis)))
    end
    recipe = O.gpi2_plant_filter_graph(definition(basis, support))
    parameters = only(recipe.document.nodes).config.parameters
    @test keys(parameters) == (:basis, :pupil_support)
    @test parameters.basis == basis && parameters.basis !== basis
    @test_throws A.AlgorithmGraphError O.gpi2_plant_filter_graph(definition(Float64.(basis), support))
    @test_throws A.AlgorithmGraphError O.gpi2_plant_filter_graph(definition(basis, fill(true, 3, 2)))
    graph = FilterGraphs.prepare_graph(recipe.document; algorithms=recipe.algorithms)
    opd = zeros(Float32, 2, 3)
    @test FilterGraphs.process!((; opd), graph, (; tiptilt=Float32[3, 4])) == (; opd=true)
    @test opd == fill(11f0, 2, 3)
end

const selection = get(ARGS, 1, "cpu")
if selection == "cuda"
    using CUDA
    CUDA.allowscalar(false)
elseif selection == "amdgpu"
    using AMDGPU
    AMDGPU.allowscalar(false)
elseif selection != "cpu"
    error("expected cpu, cuda, or amdgpu")
end

@testset "GPI2 FilterGraphs HIL publication" begin
    target, execution = if selection == "cuda"
        @test CUDA.functional()
        B.AcceleratorComputeDevice(B.CUDABackend(), 0), A.CapturedGraphExecution()
    elseif selection == "amdgpu"
        @test AMDGPU.functional()
        device_id = AMDGPU.device_id(AMDGPU.device())
        B.AcceleratorComputeDevice(B.AMDGPUBackend(), device_id), A.CapturedGraphExecution()
    else
        B.HostComputeDevice(), A.StreamGraphExecution()
    end
    rate_schema = "test.photon-rate/1"
    detector_schema = "test.detector-electrons/1"
    pyramid = A.pyramid_rate_node(:optics; T=Float32, resolution=8, telescope_diameter_m=1.22,
        pupil_samples=4, modulation=2, modulation_points=4, n_pix_separation=2, n_pix_edge=1,
        source_wavelength_m=0.55e-6, source_photon_irradiance_m2_s=1e6,
        opd_schema="test.pupil-opd/1", photon_rate_schema=rate_schema)
    detector = A.emccd_detector_acquisition_node(:camera; rows=12, columns=12,
        normalized_pupil_sampling=0.25, wavelength_m=0.55e-6, exposure_duration_s=0.0005,
        quantum_efficiency=0.9, rng_seed=2, gain=5, readout_noise=true, readout_noise_e=2,
        excess_noise_factor=sqrt(2), clock_induced_charge_e_per_pixel_frame=0.01,
        photon_rate_schema=rate_schema, frame_schema=detector_schema)
    layout = A.builtin_graph_node_types().detector_frame_layout_f32(:layout,
        (; input_size=(12,12), output_size=(14,12), origin=(0,0), scale=1, bias=0,
            output_element_type="uint16", input_schema=detector_schema,
            output_schema="test.raw-frame/1", range=(0,16383), rounding="nearest_even"), (;))
    opd = fill!(B.allocate_device_array(target, Float32, 8, 8), 0)
    definition = A.algorithm_graph((pyramid, detector, layout);
        inputs=(A.graph_input(:opd, :optics=>:opd, opd),),
        links=(A.link(:optics=>:photon_rate, :camera=>:photon_rate),
            A.link(:camera=>:frame, :layout=>:detector_frame)),
        outputs=(A.graph_output(:photon_rate, :optics=>:photon_rate),
            A.graph_output(:frame, :layout=>:frame)))
    graph = A.prepare_algorithm_graph(definition; target, execution)
    reference = A.prepare_graph_hil_boundary(graph; command_input=(:opd,), frame_output=:frame)
    plant = O.prepare_filtergraphs_gpi2_hil(definition; target, command_input=(:opd,))
    if selection != "cpu" && pkgversion(FilterGraphs) >= v"0.11"
        @test keys(plant.published_outputs) == (:frame,)
    end
    timestamps = (A.ModelTimestamp(500_000), A.ModelTimestamp(1_000_000))
    driver = A.prepare_boundary_model_time_driver(timestamps)
    reference_driver = A.prepare_boundary_model_time_driver(timestamps)

    for _ in 1:2
        for timestamp in timestamps
            sample = A.step_hil_frame_at!(plant, driver)
            @test sample == A.step_hil_frame_at!(reference, reference_driver)
            @test sample.timestamp == timestamp
            @test A.graph_output(plant, :frame) === A.hil_frame_buffer(plant)
            @test A.hil_frame_buffer(plant) == A.hil_frame_buffer(reference)
            rate = A.graph_output(plant, :photon_rate)
            @test rate isa Array{Float32,2}
            @test rate == Array(A.graph_output(graph, :photon_rate))
            @test A.graph_output(plant, :photon_rate) === rate
            @test_throws A.AlgorithmGraphError A.step_hil_frame_at!(plant, driver)
            A.hil_command_buffer(plant).opd[4, 4] = 1f-8
            A.hil_command_buffer(reference).opd[4, 4] = 1f-8
            A.adopt_hil_command!(plant, sample.sequence)
            A.adopt_hil_command!(reference, sample.sequence)
        end
        A.reset_hil_boundary!(plant, driver)
        A.reset_hil_boundary!(reference, reference_driver)
        @test all(iszero, A.hil_frame_buffer(plant))
    end
end
