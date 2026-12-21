using AdaptiveOpticsSim, AdaptiveOpticsSim.Optics, AdaptiveOpticsSim.AlgorithmGraphs
using FFTW, Test, LinearAlgebra, Statistics, TOML
import AdaptiveOpticsSim.Backends
include(joinpath(pwd(), "test", "optical_train_graph.jl"))
FFTW.set_num_threads(1)
BLAS.set_num_threads(1)

function sample(run, label, n)
    for k in -3:20
        t = @elapsed run()
        k < 0 || println("$label,$n,$k,", 1000t)
    end
    bytes = @allocated run()
    println(stderr, "warm_bytes,$label,$n,$bytes")
end

function replay(prepare, label, n)
    load(name) = read!(joinpath(ARGS[1], name * string(n)), Matrix{ComplexF64}(undef, n, n))
    field = train_graph_field(load("input"))
    setup = @timed prepare(() -> FresnelPropagation(field; distance_m=45.0))
    println(stderr, "setup,$label,$n,", 1000setup.time, ",", setup.bytes)
    drift = setup.value
    out = ElectricField(field, drift)
    sample(() -> Optics.propagate!(out, field, drift), "AOS-$label", n)
    actual = field_values(out)
    for name in ("HCIPy", "SPECULA")
        reference = load(name)
        err = norm(actual - reference) / norm(reference)
        println(stderr, "error,$name,$n,$err")
        @test err < 2e-12
        @test abs2.(actual) ≈ abs2.(reference) rtol=4e-12
    end
    @test norm(actual) ≈ norm(field_values(field)) rtol=2e-12
    n == 128 && return
    graph = prepare() do
        p = train_graph_optics(field)
        native = train_graph_definition(field, test_train_plans(p)...)
        prepare_algorithm_graph(native; target=Backends.compute_device(field.values))
    end
    sample(() -> step_graph!(graph), "graph-$label", n)
    _, science, sensor = explicit_train_graph!(train_graph_optics(field))
    @test graph_output(graph, Val(:science)) ≈ science rtol=2e-12
    @test graph_output(graph, Val(:sensor)) ≈ sensor rtol=4e-12
end

function main(label)
    label in ("default", "measured") || error("expected default or measured")
    prepare = label == "measured" ? Backends.with_measured_ffts : (f -> f())
    field = train_graph_field(zeros(ComplexF64, 17, 17))
    prepare(() -> FresnelPropagation(field; distance_m=45.0))
    for n in (128, 480, 512, 1024)
        GC.gc()
        replay(prepare, label, n)
    end
end
main(ARGS[2])
