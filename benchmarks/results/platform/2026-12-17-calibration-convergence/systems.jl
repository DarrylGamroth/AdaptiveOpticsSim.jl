using AdaptiveOpticsSim, AdaptiveOpticsSim.AlgorithmGraphs
using PipeWireAORTC, AdaptiveOpticsSimPipeWireHIL, Proper, YAML, FITSIO
using LinearAlgebra, Statistics, Random
import AdaptiveOpticsCalibration as AC
import AdaptiveOpticsSim.Backends as B
import CUDA
CUDA.allowscalar(false)
BLAS.set_num_threads(1)
const IC = PipeWireAORTC.InstrumentConfiguration
length(ARGS) == 2 || error("Expected the simulations checkout and an empty output directory")
const root, results = ARGS
const target = B.compute_device(CUDA.zeros(Float32, 1))

function camera(file, branch)
    println("Preparing ", branch, " ", file)
    flush(stdout)
    graph = IC.prepare_system(file; settings=Dict(), simulation_graph=branch,
        target, execution=CapturedGraphExecution()).graph
    @assert captured_graph_node_count(graph) == length(graph.nodes)
    println("Camera ", branch, " ", size(graph_output(graph, :intensity)))
    flush(stdout)
    return graph
end

function systems(name)
    directory = joinpath(root, name)
    recipe = YAML.load_file(joinpath(directory, "calibration/optical.yaml"))
    optical = joinpath(directory, recipe["optical_simulation"])
    upstream = joinpath(root, name == "cal2" ? "gpi2" : name, recipe["upstream_simulation"])
    source = IC.load_simulation(upstream)
    settings = IC.settings(source, Dict())
    graph = get(get(recipe, "mirror_response", Dict()), "graph", "calibration")
    response = IC.prepare_mirror_response(source, settings, recipe["mirror"];
        target=B.HostComputeDevice(), simulation_graph=graph)
    count = length(graph_input(response.mirror_graph, :command))
    flat = copy(response.surface(zeros(Float32, count)))
    println(name, " ", count, " ", size(flat), " ", extrema(flat))
    flush(stdout)
    scc = camera(optical, "scc")
    unfringed = camera(optical, "scc_unfringed")
    llowfs = name == "cal2" ? camera(optical, "llowfs") : nothing
    return (; name, recipe, source, settings, response, count, flat, scc, unfringed, llowfs)
end
