# Use a fresh process. The production native graph is captured before the
# candidate method is installed for the second, otherwise identical graph.
include("candidates.jl")
include(joinpath(pkgdir(AdaptiveOpticsSim), "benchmarks", "profile_aos_gpu_plant.jl"))

function plant_fixture()
    command, coordinates = _pdm_command(), _actuator_coordinates()
    opd = zeros(Float32, _PUPIL_RESOLUTION, _PUPIL_RESOLUTION)
    cpu = prepare_algorithm_graph(_plant_definition(command, opd, coordinates; name=:cpu))
    input = DeviceArray(command)
    definition = _plant_definition(input, DeviceArray(opd), DeviceArray(coordinates); name=:gpu)
    return (; cpu, definition, target=compute_device(input))
end

function install_candidate()
    path = joinpath(pkgdir(AdaptiveOpticsSim), "src/wfs/shack_hartmann/stages.jl")
    source = read(path, String)
    production = only(eachmatch(r"@inline function _enqueue_shack_hartmann_rate!\(.*?\nend"s, source)).match
    tail = r"    launch_kernel_async!\(style, sh_sample_spot_stack_kernel!,.*?(?=    return output)"s
    @assert count(tail, production) == 1
    candidate = replace(production, tail => """    launch_kernel_async!(style, Main.sample_to_mosaic!, output.values,
        workspace.sampled_spot_cube, workspace.intensity_stack,
        optics.front_end.layout.valid_mask, workspace.sampling_ratio,
        n_sub, pad, n_out; ndrange=(n_sub, n_sub, n_out, n_out))
""")
    Base.include_string(W, candidate, "review-only-sh-mosaic.jl")
end

function compare_plant(cpu, original, candidate)
    graphs = (original, candidate)
    foreach(graph -> _replay!(graph, 32), graphs)
    _complete_step!(cpu)
    nodes = map(graph -> native_nodes(graph.execution.captured), graphs)
    @test nodes[2] + 1 == nodes[1]
    for frame in 1:3
        if frame == 2
            command = reverse(_pdm_command())
            for graph in (cpu, graphs...)
                AdaptiveOpticsSim.AlgorithmGraphs.copyto_graph_input!(graph, :pdm_command, command)
            end
        elseif frame == 3
            foreach(reset_graph!, (cpu, graphs...))
        end
        foreach(_complete_step!, (cpu, graphs...))
        for name in (:surface_opd, :pupil_opd, :photon_rate, :frame)
            @test isequal(Array(graph_output(original, name)), Array(graph_output(candidate, name)))
        end
        _assert_reference_frame!(Array(graph_output(cpu, :frame)), candidate, "candidate")
    end
    allocations = map(graph -> (@allocated _complete_step!(graph)), graphs)
    @test allocations == (0, 0)
    times = paired_timings(_complete_step!, graphs, 61, 16)
    println((; gpu=backend_name, nodes, allocations, times...))
end

fixture = plant_fixture()
original = prepare_algorithm_graph(fixture.definition; fixture.target, execution=CapturedGraphExecution())
install_candidate()
candidate = prepare_algorithm_graph(fixture.definition; fixture.target, execution=CapturedGraphExecution())
@testset "Whole-plant sampled-spot and mosaic write" compare_plant(fixture.cpu, original, candidate)
