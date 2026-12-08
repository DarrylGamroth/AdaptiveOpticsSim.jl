function snapshot_test_graph(target; execution=AdaptiveOpticsSim.AlgorithmGraphs.StreamGraphExecution())
    graphs = AdaptiveOpticsSim.AlgorithmGraphs
    backends = AdaptiveOpticsSim.Backends
    first = backends.allocate_device_array(target, Float32, 8, 8)
    second = backends.allocate_device_array(target, Float32, 8, 8)
    fill!(first, 1.0f0)
    fill!(second, 2.0f0)
    schema = "test.snapshot.opd.f32/1"
    definition = graphs.algorithm_graph((graphs.pupil_opd_composition_node(:pupil;
        resolution=8, uncompensated_opd_schema=schema, surface_opd_schema=schema,
        pupil_opd_schema=schema),);
        name=:snapshot_test,
        inputs=(graphs.graph_input(:first, :pupil => :uncompensated_opd, first),
            graphs.graph_input(:second, :pupil => :surface_opd, second)),
        outputs=(graphs.graph_output(:opd, :pupil => :pupil_opd),))
    return graphs.prepare_algorithm_graph(definition; target, execution)
end

function snapshot_wait!(snapshot)
    graphs = AdaptiveOpticsSim.AlgorithmGraphs
    deadline = time_ns() + 5_000_000_000
    while !graphs.poll_graph_output_snapshot!(snapshot)
        time_ns() < deadline || error("snapshot completion timed out")
        yield()
    end
    return nothing
end

function snapshot_cycle!(snapshot)
    graphs = AdaptiveOpticsSim.AlgorithmGraphs
    graphs.try_snapshot_graph_output!(snapshot) || error("snapshot is occupied")
    snapshot_wait!(snapshot)
    graphs.release_graph_output_snapshot!(snapshot)
    return nothing
end
