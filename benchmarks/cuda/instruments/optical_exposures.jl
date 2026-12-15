# Full five-midpoint exposure, including both chopper phases.
# Run with the same environment as clocked_exposures.jl, passing cuda SIMULATIONS.
module Clocked
include("clocked_exposures.jl")
end
include("optical_execution.jl")

# Substitute only the captured executable. The variants run serially with
# the same device inputs, products, validation flags and detector states.
function recapture(graph, kind, compare)
    return B._with_prepared_device_execution_context(graph.context) do
        @assert isempty(graph.delayed_links)
        operation = last(trials(identity, graph, graph.target, kind, compare))
        operation()
        CUDA.synchronize()
        captured = B._capture_prepared_device_graph(operation, graph.context)
        execution = AG._PreparedCapturedGraphExecution(captured, captured_graph_node_count(graph))
        prepared = typeof(graph)(graph.name, graph.target, graph.context, graph.nodes,
            execution, graph.delayed_links, graph.inputs, graph.outputs, graph.state)
        (; prepared, operation)
    end
end

function substitute(run, branches)
    p = run.science.plant
    graphs = merge(p.graphs, (; llowfs=branches.llowfs, scc=branches.fringed))
    scc = p.observations.scc
    chopping = merge(scc.chopping, (; unfringed=branches.unfringed))
    observations = merge(p.observations, (; scc=merge(scc, (; chopping))))
    plant = PreparedExternalPupil(graphs, p.exposures, p.pupil_opd, p.pupil_amplitude,
        observations, p.input_names, p.propagation, p.exposure_execution, p.state)
    @test plant.frames !== nothing
    return merge(run, (; science=merge(run.science, (; plant))))
end

function checked_substitution(base, branches, commands, expected)
    run = substitute(base, branches)
    result = Clocked.check_pair!(run, commands)
    @test result.pupils == expected.pupils && result.mirrors == expected.mirrors
    @test result == Clocked.check_pair!(run, commands)
    for (frame, ref) in zip(result.frames, expected.frames)
        Clocked.compare(frame, ref; image_rtol=1e-4, flux_rtol=2e-5)
    end
    return run
end

function optical_exposures(root; llowfs=phase_comparison, scc=batch_comparison,
        labels=("production", "planes", "batch", "both"))
    BLAS.set_num_threads(1)
    B.set_fft_provider_threads!(1)
    target = B.compute_device(CUDA.zeros(Float32, 1))
    base = Clocked.clocked_plant(root, target, 5, :midpoint)
    branches = Clocked.branch_graphs(base.science.plant)
    commands = Clocked.probe_commands(base.science)
    expected = Clocked.check_pair!(base, commands)
    # The callbacks retain the new phase arrays, FFT plans and batch scratch.
    owners = (; ll=recapture(branches.llowfs, Val(:llowfs), llowfs),
        f=recapture(branches.fringed, Val(:scc), scc), u=recapture(branches.unfringed, Val(:scc), scc))
    GC.@preserve owners begin
        low_order = (; llowfs=owners.ll.prepared)
        science = (; fringed=owners.f.prepared, unfringed=owners.u.prepared)
        variants = map((low_order, science, merge(low_order, science))) do replacement
            checked_substitution(base, merge(branches, replacement), commands, expected)
        end
        Clocked.benchmark!((base, variants...), commands[2]; labels)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    @testset "Optical exposure variants" begin
        optical_exposures(joinpath(abspath(Clocked.SIMULATIONS), "spiders"))
    end
end
