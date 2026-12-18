module DifferentialIntensityTests

using AdaptiveOpticsSim, Proper, Test
using AdaptiveOpticsSim.AlgorithmGraphs
import AdaptiveOpticsSim.AlgorithmGraphs as AG

function train(opd, amplitude, integrate)
    T = eltype(opd)
    config = (resolution=16, pupil_resolution=8, diameter_m=0.008, wavelength_um=1.55,
        steps=((op="propagate", distance_m=0.15),))
    optics = proper_optical_train_node_factory(; T)(:optics, config, (;))
    inputs = (graph_input(:opd, :optics => :pupil_opd, opd),
        graph_input(:amplitude, :optics => :pupil_amplitude, amplitude))
    if !integrate
        return algorithm_graph((optics,); inputs,
            outputs=(graph_output(:image, :optics => :output),))
    end
    pixels = pixel_integration_node(:pixels; T, input_shape=(16, 16), output_shape=(8, 8),
        input_sampling_m=(1.0, 1.0), output_sampling_m=(2.0, 2.0),
        input_center_pixel=(8.5, 8.5), output_center_pixel=(4.5, 4.5),
        input_schema="org.adaptiveopticssim.optical-intensity/1", output_schema="test.flux/1")
    return algorithm_graph((optics, pixels); inputs,
        links=(link(:optics => :output, :pixels => :input),),
        outputs=(graph_output(:image, :pixels => :output),))
end

function absolute(opd, amplitude, integrate)
    graph = prepare_algorithm_graph(train(Float64.(opd), Float64.(amplitude), integrate);
        target=AdaptiveOpticsSim.Backends.HostComputeDevice())
    step_graph!(graph)
    return copy(graph_output(graph, :image))
end

@testset "Signed intensity $T, integrated=$integrate" for T in (Float32, Float64), integrate in (false, true)
    opd = T[2e-8 * sin(i + 2j) for i in 1:8, j in 1:8]
    amplitude = T[0.6 + 0.03i for i in 1:8, j in 1:8]
    definition = train(opd, amplitude, integrate)
    @test_throws ArgumentError AG.prepare_differential_intensity(train(amplitude, amplitude, integrate))
    owner = AG.prepare_differential_intensity(definition)
    @test size(owner) == (integrate ? (8, 8) : (16, 16))
    output = zeros(T, size(owner))
    delta = zero(opd)
    base = absolute(opd, amplitude, integrate)
    for step in (1e-12, -1e-12, 1e-10, -1e-10, 3e-7, -3e-7)
        delta[4, 5] = T(step)
        expected = absolute(Float64.(opd) .+ delta, amplitude, integrate) - base
        @test AG.differential_intensity!(output, owner, delta) === output
        @test isapprox(output, expected; rtol=T === Float32 ? 5e-5 : 1e-11, atol=1e-13)
    end
    if integrate
        nonoptical = algorithm_graph((last(definition.nodes),);
            inputs=(graph_input(:input, :pixels => :input, zeros(T, 16, 16)),),
            outputs=definition.outputs)
        @test_throws AlgorithmGraphError AG.prepare_differential_intensity(nonoptical)
    end
    saved = copy(output)
    fill!(amplitude, 0)
    @test AG.differential_intensity!(output, owner, delta) == saved
    fresh = AG.prepare_differential_intensity(definition)
    @test iszero(AG.differential_intensity!(output, fresh, delta))
    @test iszero(AG.differential_intensity!(output, owner, zero(delta)))
    @test_throws DimensionMismatch AG.differential_intensity!(output, owner, zeros(T, 1, 1))
    @test_throws DimensionMismatch AG.differential_intensity!(zeros(T, 1, 1), owner, delta)
    if integrate
        @test_throws ArgumentError AG.differential_intensity!(delta, owner, delta)
    end
    delta[end] = T(NaN)
    @test_throws ArgumentError AG.differential_intensity!(output, owner, delta)
    @test iszero(output)
    amplitude[end] = -one(T)
    @test_throws ArgumentError AG.prepare_differential_intensity(definition)
end

end
