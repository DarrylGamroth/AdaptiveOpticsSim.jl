# Round each surface addition in the declared order. Reassociation of
# (large - large) + 1 would lose the unit residual in either precision.
function check_opd_composition(Storage)
    AG = AdaptiveOpticsSim.AlgorithmGraphs
    for T in (Float32, Float64)
        node(name) = pupil_opd_composition_node(name; resolution=2, T,
            uncompensated_opd_schema="opd", surface_opd_schema="opd", pupil_opd_schema="opd")
        large = T(2)^(precision(T) + 1)
        sky = Storage(T[large 1; 3 4])
        a = Storage(T[-large -1; 2 -2])
        b = Storage(T[1 1; -1 1])
        c = Storage(zeros(T, 2, 2))
        inputs = (graph_input(:sky, :a => :uncompensated_opd, sky),
            graph_input(:a, :a => :surface_opd, a), graph_input(:b, :b => :surface_opd, b),
            graph_input(:c, :c => :surface_opd, c))
        links = (link(:a => :pupil_opd, :b => :uncompensated_opd),
            link(:b => :pupil_opd, :c => :uncompensated_opd))
        outputs = (graph_output(:result, :c => :pupil_opd),)
        nodes = (node(:c), node(:a), node(:b))
        target = Backends.compute_device(sky)
        execution = Storage === Array ? StreamGraphExecution() : CapturedGraphExecution()
        build(d) = prepare_algorithm_graph(d; target, execution)
        g = build(algorithm_graph(nodes; inputs, links, outputs))
        for name in (:a, :b)
            @test AG.prepared_graph_node(g, name) isa AG._DeferredOPDSum
        end
        if Storage === Array
            report = AG.graph_execution_report(g)
            @test all(e -> e.deferred && e.bytes == 4sizeof(T) && iszero(e.copied_bytes),
                report.edges)
        end
        if Storage !== Array
            @test captured_graph_node_count(g) == 3
        end
        result = graph_output(g, Val(:result))
        fill!(result, T(NaN))
        Backends.synchronize_backend!(Backends.execution_style(sky))
        step_graph!(g)
        @test Array(result) == T[1 1; 4 3]
        fill!(c, T(2))
        Backends.synchronize_backend!(Backends.execution_style(sky))
        step_graph!(g)
        @test Array(result) == T[3 3; 6 5]
        reset_graph!(g)
        @test all(iszero, Array(result))
        step_graph!(g)
        @test Array(result) == T[3 3; 6 5]
        @test opd_replay_bytes(g) == 0

        # Every observer needs a real, independently addressable plane.
        observed = build(algorithm_graph(nodes; inputs, links,
            outputs=(outputs..., graph_output(:partial, :a => :pupil_opd))))
        step_graph!(observed)
        @test Array(graph_output(observed, :partial)) == T[0 0; 5 2]
        @test Array(graph_output(observed, :result)) == Array(result)
        Storage === Array || continue
        ordered = (node(:a), node(:b), node(:c))
        grouped = prepare_algorithm_graph(algorithm_graph(ordered; inputs, links, outputs);
            target, execution=GroupedStreamGraphExecution((:a,), (:b,), (:c,)))
        @test AG.prepared_graph_node(grouped, :a) isa AG._PupilOPDCompositionOwner
        step_graph!(grouped)
        @test graph_output(grouped, :result) == result

        # A lazy edge must still validate both endpoint schemas.
        wrong = pupil_opd_composition_node(:b; resolution=2, T,
            uncompensated_opd_schema="other", surface_opd_schema="opd", pupil_opd_schema="opd")
        @test_throws AlgorithmGraphError build(algorithm_graph((node(:a), wrong, node(:c));
            inputs, links, outputs))

        for delayed in (false, true)
            edge = :a => :pupil_opd
            sink = :d => :uncompensated_opd
            extra = graph_input(:d, :d => :surface_opd, c)
            fan = build(algorithm_graph((nodes..., node(:d)); inputs=(inputs..., extra),
                outputs=(outputs..., graph_output(:tap, :d => :pupil_opd)),
                links=delayed ? links : (links..., link(edge, sink)),
                delayed_links=delayed ? (delayed_link(edge, sink, zero(c)),) : ()))
            step_graph!(fan)
            @test graph_output(fan, :tap) == (delayed ? c : T[2 2; 7 4])
            step_graph!(fan)
            @test graph_output(fan, :tap) == T[2 2; 7 4]
        end
    end
end

function opd_replay_bytes(g)
    step_graph!(g)
    return @allocated step_graph!(g)
end
