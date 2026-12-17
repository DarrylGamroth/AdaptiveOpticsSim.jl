using Test, AdaptiveOpticsSim, Proper
using AdaptiveOpticsSim.AlgorithmGraphs
import AdaptiveOpticsSim.Backends

function camera_pixel_graph(amplitude, observed; scale=nothing)
    T = eltype(amplitude)
    n = size(amplitude, 1)
    steps = isnothing(scale) ? ((op="multiply", amplitude=1.0),) :
        ((op="propagate", distance_m=0.02), (op="multiply", amplitude=scale))
    config = (; resolution=n, diameter_m=0.016, wavelength_um=1.55, steps)
    optics = proper_optical_train_node_factory(; T)(:train, config, (;))
    pixels = pixel_integration_node(:detector; input_shape=(n, n), output_shape=(3, 4),
        input_sampling_m=(1.0, 1.0), output_sampling_m=isnothing(scale) ? (2.0, 1.5) : (2.0, 2.0),
        input_center_pixel=(8.5, 8.5), output_center_pixel=(2.0, 2.5),
        input_schema="org.adaptiveopticssim.optical-intensity/1",
        output_schema="test.detector-flux/1", T)
    outputs = (graph_output(:flux, :detector => :output),)
    observed && (outputs = (outputs..., graph_output(:raw, :train => :output)))
    definition = algorithm_graph((optics, pixels);
        inputs=(graph_input(:opd, :train => :pupil_opd, zero(amplitude)),
            graph_input(:amplitude, :train => :pupil_amplitude, amplitude)),
        links=(link(:train => :output, :detector => :input),), outputs)
    execution = amplitude isa Array ? StreamGraphExecution() : CapturedGraphExecution()
    return prepare_algorithm_graph(definition; target=Backends.compute_device(amplitude), execution)
end

function check_camera_pixels(Storage)
    @testset "Optical intensity and rectangular pixels on $Storage ($T)" for T in (Float32, Float64)
        amplitude = T[i + 2j for i in 1:16, j in 1:16]
        graph = camera_pixel_graph(Storage(amplitude), false)
        observed = camera_pixel_graph(Storage(amplitude), true)
        if Storage !== Array
            @test captured_graph_node_count(graph) == 2
            @test AlgorithmGraphs.prepared_graph_node(graph, :detector).validation.checked_on_write
            @test !AlgorithmGraphs.prepared_graph_node(observed, :detector).validation.checked_on_write
        end
        step_graph!(observed)
        raw = copy(Array(graph_output(observed, :raw)))
        @test raw == abs2.(amplitude)
        expected = copy(Array(graph_output(observed, :flux)))
        # The central six rows and columns are integrated without flux loss.
        @test sum(expected) == sum(raw[6:11, 6:11])
        step_graph!(graph)
        @test Array(graph_output(graph, :flux)) == expected
        # A finite amplitude can overflow on squaring. The corner contributes
        # no light to the detector, but must invalidate this same submission.
        for bad in (floatmax(T), T(NaN))
            invalid = copy(amplitude)
            invalid[1, 1] = bad
            AlgorithmGraphs.copyto_graph_input!(graph, :amplitude, invalid)
            @test_throws "pixel integration requires" step_graph!(graph)
            @test graph_failed(graph)
            @test graph_step_sequence(graph) == 1
            reset_graph!(graph)
            @test all(iszero, Array(graph_output(graph, :flux)))
            AlgorithmGraphs.copyto_graph_input!(graph, :amplitude, amplitude)
            step_graph!(graph)
            @test Array(graph_output(graph, :flux)) == expected
        end
    end

    @testset "Separate validation flags for two camera paths on $Storage" begin
        a = camera_pixel_graph(Storage(ones(Float32, 16, 16)), false; scale=1.0)
        b = camera_pixel_graph(Storage(ones(Float32, 16, 16)), false; scale=0.125)
        observation = (output=:flux, sampling_node=:detector)
        plant = prepare_external_pupil((; a, b); input_names=(opd=:opd, amplitude=:amplitude),
            observations=(a=observation, b=observation),
            exposure_durations=(a=ModelDuration(2), b=ModelDuration(2)))
        joint = AlgorithmGraphs.optical_execution_graph(plant, :a)
        @test joint !== a
        @test joint === AlgorithmGraphs.optical_execution_graph(plant, :b)
        if Storage !== Array
            @test captured_graph_node_count(joint) == 3
            pixels = Base.tail(values(joint.nodes))
            @test all(node -> node.owner.validation.checked_on_write, pixels)
            @test first(pixels).owner.validation.device !== last(pixels).owner.validation.device
        end
        step_graph!(joint)
        for (index, original) in enumerate((a, b))
            step_graph!(original)
            @test Array(graph_output(joint, Symbol(:path_, index))) ≈
                Array(graph_output(original, :flux)) rtol=3f-5
        end
        # Only the first branch overflows on squaring. Finishing the second
        # branch must not clear that failure or report it on the wrong path.
        bright = fill(2f0 * sqrt(floatmax(Float32)), 16, 16)
        for port in (:path_1_pupil_amplitude, :path_2_pupil_amplitude)
            AlgorithmGraphs.copyto_graph_input!(joint, port, bright)
        end
        @test_throws "pixel integration requires" step_graph!(joint)
        if Storage !== Array
            @test only(Array(first(pixels).owner.validation.device)) == 1
            @test only(Array(last(pixels).owner.validation.device)) == 0
        end
        reset_graph!(joint)
        @test !graph_failed(joint)
    end
end
