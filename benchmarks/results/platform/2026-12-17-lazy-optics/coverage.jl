# Resolve nodes through the RTC exactly as a simulation client would.
using AdaptiveOpticsSim, PipeWireAORTC, AdaptiveOpticsSimPipeWireHIL, Proper, YAML, FITSIO
using SHA
const IC = PipeWireAORTC.InstrumentConfiguration
function inspect(io, root, instrument, config)
    directory = joinpath(root, instrument)
    spec = YAML.load_file(joinpath(directory, "simulation", config))
    plant = spec["plant"]
    path = joinpath(directory, plant["definition"])
    declaration = IC.load_simulation(path)
    settings = IC.settings(declaration, plant["settings"])
    graphs = YAML.load_file(path)["graphs"]
    for graph in sort(collect(keys(graphs)))
        doc = IC.graph_document(declaration, settings; simulation_graph=graph)
        nodes = doc["nodes"]
        file = joinpath(directory, graphs[graph])
        digest = bytes2hex(sha256(read(file)))
        for node in nodes
            conf = get(node, "config", Dict())
            details = join(["$k=$(conf[k])" for k in
                ("resolution", "pupil_resolution", "pupil_samples", "input_quantity",
                    "diffraction_padding", "modulation_points", "output_quantity")
                if haskey(conf, k)], " ")
            println(io, join((instrument, config, graph, node["name"], node["type"],
                details, digest), ','))
        end
        flush(io)
    end
end
open(ARGS[2], "w") do io
    println(io, "instrument,configuration,graph,node,type,settings,graph_sha256")
    for instrument in ("revolt-classic", "revolt-copper", "gpi2", "cal2", "spiders")
        inspect(io, ARGS[1], instrument, "configuration.yaml")
    end
    for variant in ("proper", "fitted", "dual")
        inspect(io, ARGS[1], "spiders", "configuration-$variant.yaml")
    end
end
