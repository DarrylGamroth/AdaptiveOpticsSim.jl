# Run in the AMDGPU test environment. Match the captured Pyramid smoke fixture.
import AMDGPU
using AdaptiveOpticsSim, AdaptiveOpticsSim.AlgorithmGraphs
using AdaptiveOpticsSim.Backends, AdaptiveOpticsSim.WavefrontSensors
using Test
function refresh_trial(io, graph)
    stats = AMDGPU.memory_stats()
    @assert AMDGPU.EAGER_GC[]
    step_graph!(graph)
    reference = Array(graph_output(graph, Val(:rate)))
    println(io, "step,forced,refreshed,host_bytes,device_calls")
    for i in 1:12
        expire = i in (1, 7)
        if expire
            Base.@atomic stats.last_updated = 0.0
        end
        stamp = stats.last_updated
        before = AMDGPU.alloc_stats.alloc_count
        bytes = @allocated step_graph!(graph)
        calls = AMDGPU.alloc_stats.alloc_count - before
        refresh = stats.last_updated != stamp
        println(io, join((i, expire, refresh, bytes, calls), ','))
        @test !expire || refresh
        @test iszero(calls)
        @test refresh || iszero(bytes)
    end
    @test Array(graph_output(graph, Val(:rate))) == reference
    @test AMDGPU.EAGER_GC[]
end

function run_trial(io)
    opd = AMDGPU.ROCArray(zeros(Float32, 8, 8))
    node = pyramid_rate_node(:pwfs; resolution=8, telescope_diameter_m=1.22,
        pupil_samples=4, modulation=2, modulation_points=4,
        modulation_propagation_strategy=WavefrontSensors.PyramidPupilTiltStrategy(),
        n_pix_separation=2, n_pix_edge=1, source_wavelength_m=0.55e-6,
        source_photon_irradiance_m2_s=1.0, opd_schema="test.graph.captured-pupil-opd.f32/1",
        photon_rate_schema="test.graph.captured-pwfs-rate.f32/1")
    definition = algorithm_graph((node,);
        inputs=(graph_input(:opd, :pwfs => :opd, opd),),
        outputs=(graph_output(:rate, :pwfs => :photon_rate),))
    graph = prepare_algorithm_graph(definition; target=Backends.compute_device(opd),
        execution=CapturedGraphExecution())
    @test captured_graph_node_count(graph) == 1
    copyto!(opd, Float32[(i + 2j) * 1f-8 for i in 1:8, j in 1:8])
    Backends.synchronize_backend!(Backends.execution_style(opd))
    refresh_trial(io, graph)
end

open(run_trial, only(ARGS), "w")
