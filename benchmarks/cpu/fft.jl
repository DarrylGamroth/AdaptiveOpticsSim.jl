include("cameras.jl")
using AdaptiveOpticsSimPipeWireHIL, PipeWireAORTC, FITSIO, Random
import AdaptiveOpticsSim.Backends
include("../../test/instruments/screens.jl")
const IC = PipeWireAORTC.InstrumentConfiguration

function transforms(io, T, n)
    input = randn(Xoshiro(n), Complex{T}, n, n)
    ref = fft(ComplexF64.(input))
    for policy in (:estimate, :measure), pad in (0, 24)
        setup = @elapsed begin
            storage = similar(input, n+pad, n)
            field = pad == 0 ? storage : view(storage, 1:n, :)
            flags = policy == :estimate ? FFTW.ESTIMATE : FFTW.MEASURE
            plan = plan_fft!(field; flags, num_threads=cores)
            output = pad == 0 ? storage : similar(input)
        end
        @assert FFTW.get_num_threads() == 1
        # Common input staging included. Charge both extra copies
        # to padded transforms, including for the Float64 comparison.
        function run!()
            copyto!(output, input)
            pad == 0 || copyto!(field, output)
            mul!(field, plan, field)
            pad == 0 && return field
            return copyto!(output, field)
        end
        label = "$(T)_$(n)_$(policy)_$(pad)"
        println(stderr, label, " ", first(split(FFTW.sprint_plan(plan), '\n')))
        @test norm(run!() - ref) / norm(ref) < 100eps(T)
        measure(run!, io, label, 1, cores, 1, setup, sizeof(input)+sizeof(output)+(pad == 0 ? 0 : sizeof(storage));
            trials=17)
    end
end

function instrument(io, folder, path, name, key, products)
    setup = @elapsed begin
        d = IC.load_simulation(joinpath(root, path))
        configured = IC.settings(d, NamedTuple())
        document = IC.graph_document(d, configured; simulation_graph=name)
        model = (; declaration=d, configured, document)
        g = FFTW.set_num_threads(cores) do
            graph = IC.prepare_system(model; target=B.HostComputeDevice(),
                execution=StreamGraphExecution()).graph
            plan_train!(AlgorithmGraphs.prepared_graph_node(graph, key))
            graph
        end
    end
    @test FFTW.get_num_threads() == 1
    file = joinpath(folder, name)
    if cores == 1 && !isfile(file)
        serialize(file, hasproperty(g.nodes, :atmosphere) ? instrument_screens(g) : ())
    end
    screens = deserialize(file)
    function restore!()
        reset_graph!(g)
        isempty(screens) || stage_screens!(g, screens)
    end
    function check(i)
        w = trains._scalar_train(AlgorithmGraphs.prepared_graph_node(g, key)).workspace
        field = copy(w.wavefront.field)
        images = map(k -> copy(graph_output(g, k)), products)
        file_i = file * "-$i"
        cores == 1 && !isfile(file_i) && serialize(file_i, (field, images))
        f, refs = deserialize(file_i)
        @test norm(field-f) / norm(f) < 5e-4
        for (a, ref) in zip(images, refs)
            @test norm(a-ref) / norm(ref) < 5e-4
            @test isapprox(sum(Float64, a), sum(Float64, ref); rtol=5e-5)
        end
    end
    restore!()
    step_graph!(g)
    check(1)
    measure(() -> step_graph!(g), io, name, 1, cores, 1, setup, Base.summarysize(g))
    check(9)
    restore!()
    step_graph!(g)
    check(1)
end

open(ARGS[1], "w") do io
    println(io, header)
    if !("cold" in ARGS)
        for T in (Float32, Float64), n in (480, 1024)
            transforms(io, T, n)
        end
    end
    instrument(io, ARGS[2], "spiders/simulation/definition-proper.yaml",
        "llowfs", :llowfs, (:intensity,))
    instrument(io, ARGS[2], "gpi2/generated/simulation.yaml",
        "optical-reference", :science_relay, (:science_relay_intensity, :photon_rate))
end
