# Separate diagnostic replay of a held image. Keep timers out of the optical loop.
include("common.jl")
const FG = FilterGraphs

function timed_nodes!(times, control)
    (; graph, inputs, outputs) = control
    @assert isnothing(graph.pixel_prefix)
    FG._clear_available!(graph.node_output_available)
    FG._clear_rejection!(graph.rejection)
    timers = ntuple(length(graph.nodes)) do i
        function measure!(args...)
            start = time_ns()
            result = FilterGraphAlgorithms._process_admitted!(args...)
            times[i] = (time_ns() - start) * 1e-6
            return result
        end
    end
    result, deferred = FG._process_nodes!(graph.nodes, graph.node_outputs, graph.input_routes,
        graph.node_output_available, graph.node_output_metadata, graph.node_inflight, inputs,
        graph.default_input_metadata, graph.node_outputs, graph.node_output_available,
        graph.node_output_metadata, false, graph.rejection, 1, timers)
    @assert isnothing(result) && !deferred
    FG._publish_cpu_outputs!(outputs, graph, graph.node_outputs)
    return nothing
end

function profile_nodes(io, graph, calibration)
    control = C.pyramid_controller_buffers(graph)
    raw = control.inputs.raw
    artifact = PipeWireAORTC.Artifacts.FITSArtifact(joinpath(calibration, "artifacts",
        "flat-frame.fits"); axes=(2, 1))
    copyto!(raw, PipeWireAORTC.Artifacts.read_fits_data(artifact, eltype(raw), size(raw)))
    FG.replace_properties!(graph, "closed-loop-correction:closed" => true)
    times = zeros(length(graph.nodes))
    FG.reset!(graph)
    C.pyramid_pixels!(control)
    reference = map(copy, control.outputs)
    FG.reset!(graph)
    foreach(x -> fill!(x, zero(eltype(x))), values(control.outputs))
    timed_nodes!(times, control)
    @assert control.outputs == reference
    samples = map(1:100) do _
        timed_nodes!(times, control)
        copy(times)
    end
    println(io, "node,median_ms")
    for (i, node) in enumerate(graph.nodes)
        println(io, node.name, ',', median(getindex.(samples, i)))
    end
end

let path = bundle(first(sides))
    graph = Calibration.prepare_bundle_graph(path)
    try
        open(io -> profile_nodes(io, graph, path), joinpath(work, "nodes.csv"), "w")
    finally
        FilterGraphPipeWire.close_execution(graph)
    end
end
