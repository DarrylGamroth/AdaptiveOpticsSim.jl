using AdaptiveOpticsSim, AdaptiveOpticsSim.AlgorithmGraphs
using PipeWireAORTC, AdaptiveOpticsSimPipeWireHIL, Proper, YAML
import AdaptiveOpticsSim.Backends as B
const IC = PipeWireAORTC.InstrumentConfiguration

function prepare_camera(path, name, target, execution)
    g = IC.prepare_system(path; settings=Dict(), simulation_graph=name,
        target, execution).graph
    check_capture(execution, g)
    println("prepared ", name, " ", size(graph_output(g, :intensity)))
    flush(stdout)
    return g
end
check_capture(::StreamGraphExecution, g) = nothing
check_capture(::CapturedGraphExecution, g) =
    @assert captured_graph_node_count(g) == length(g.nodes)

function instrument(root, target, execution)
    name = "cal2"
    recipe = YAML.load_file(joinpath(root, name, "calibration/optical.yaml"))
    path = joinpath(root, name, recipe["optical_simulation"])
    upstream = joinpath(root, "gpi2", recipe["upstream_simulation"])
    source = IC.load_simulation(upstream)
    settings = IC.settings(source, Dict())
    response = IC.prepare_mirror_response(source, settings, recipe["mirror"];
        target=B.HostComputeDevice(), simulation_graph="calibration")
    count = length(graph_input(response.mirror_graph, :command))
    flat = copy(response.surface(zeros(Float32, count)))
    camera(branch) = prepare_camera(path, branch, target, execution)
    scc = camera("scc")
    unfringed = camera("scc_unfringed")
    llowfs = camera("llowfs")
    s = (; name, recipe, source, settings, response, count, flat, scc, unfringed, llowfs)
    return register(s)
end

function observation(s, opd)
    low = frame(s, s.llowfs, opd)
    f = frame(s, s.scc, opd)
    u = frame(s, s.unfringed, opd)
    return (; low, f, u)
end
pixels(x) = vec(permutedims(x))
measurement(x) = vcat(pixels(x.low), pixels(x.f - x.u))

function challenge(reg, basis, n; amplitude=2.5, seed=1234)
    a = randn(Xoshiro(seed), n)
    rms = norm(view(basis.opd, :, 1:n) * a) / sqrt(size(basis.opd, 1))
    a .*= amplitude / rms
    return (; a, field=incident(reg, basis, a))
end

function reference_cases(reg, basis, scratch, label)
    s = reg.s
    for n in (0, 28, 156, 540, size(basis.opd, 2))
        field = iszero(n) ? s.flat : challenge(reg, basis, n).field
        images = observation(s, field)
        serialize(joinpath(scratch, "images-$label-$n.bin"), images)
        println("image ", label, " ", n, " ", map(sum, images))
        flush(stdout)
    end
end
