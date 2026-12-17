using AdaptiveOpticsSim: Backends, WavefrontSensors
using AdaptiveOpticsSim.AlgorithmGraphs
using FFTW, LinearAlgebra, Serialization
import FITSIO, PipeWireAORTC, Proper, YAML, Profile

function configure(root)
    plant = YAML.load_file(joinpath(root, "simulation", "configuration.yaml"))["plant"]
    path = joinpath(root, plant["definition"])
    return PipeWireAORTC.InstrumentConfiguration.prepare_system(path;
        settings=plant["settings"], simulation_graph=get(plant, "graph", "production"),
        target=Backends.compute_device(zeros(Float32, 1)), execution=StreamGraphExecution()).graph
end

function timed!(io, label, graph)
    for i in 1:12
        t = time_ns()
        bytes = @allocated step_graph!(graph)
        elapsed = time_ns() - t
        println(io, label, ',', i, ',', elapsed, ',', bytes)
    end
end

function trial(io, label, graph, dir, mode)
    plan = only(node.owner.prepared for node in values(graph.nodes)
        if node.owner isa AlgorithmGraphs._PyramidRateOwner)
    ws = plan.workspace
    products = merge(graph.outputs, (; native=ws.intensity, field=ws.pupil_field))
    initial = nothing
    for i in 1:4
        step_graph!(graph)
        i == 1 && (initial = map(copy, products))
        path = joinpath(dir, "$label-$i.bin")
        if mode == "before"
            serialize(path, products)
        else
            expected = deserialize(path)
            @assert keys(expected) == keys(products)
            for name in keys(products)
                x, y = products[name], expected[name]
                @assert isapprox(x, y; rtol=5e-6) name
                if name in (:field, :native) || x != y
                    println(label, " ", i, " ", name, " ", norm(x - y) / norm(y))
                end
            end
            flux = abs(sum(Float64, products.native) / sum(Float64, expected.native) - 1)
            println(label, " ", i, " flux ", flux)
            @assert flux < 5e-6
        end
    end
    reset_graph!(graph)
    step_graph!(graph)
    @assert products == initial
    timed!(devnull, label, graph)
    GC.gc()
    timed!(io, label, graph)
    flush(io)
    check_sensor(plan)
    if mode == "compact" && !iszero(@allocated step_graph!(graph))
        Profile.Allocs.clear()
        Profile.Allocs.@profile sample_rate=1.0 step_graph!(graph)
        for a in Profile.Allocs.fetch().allocs
            frames = filter(f -> occursin("AdaptiveOpticsSim", string(f.file)), a.stacktrace)
            println(a.size, " bytes ", first(frames, 3))
        end
    end
    println("Verified ", label)
    flush(stdout)
end

function check_sensor(plan)
    native!() = WavefrontSensors._pyramid_native_rate!(plan.front_end, plan.input,
        Backends.launch_kernel!, Backends.execute_fft_plan!)
    native!()
    bytes = @allocated native!()
    println("Pyramid host bytes ", bytes)
    @assert iszero(bytes)
end

FFTW.set_num_threads(1)
BLAS.set_num_threads(1)
Backends.set_fft_provider_threads!(1)
dir, mode, roots... = ARGS
open(joinpath(dir, "$mode.csv"), "w") do io
    println(io, "graph,frame,ns,host_bytes")
    for root in roots
        println("Configuring ", root)
        flush(stdout)
        built = @timed configure(root)
        @show built.time built.compile_time built.bytes
        result = @timed trial(io, basename(root), built.value, dir, mode)
        @show result.time result.compile_time
    end
end
