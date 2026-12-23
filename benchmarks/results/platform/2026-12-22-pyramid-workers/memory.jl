# Linux process footprint on a different pupil and an uneven number of points.
using AdaptiveOpticsSim
using AdaptiveOpticsSim.AlgorithmGraphs
using AdaptiveOpticsSim.WavefrontSensors

function rss_kib()
    line = only(filter(s -> startswith(s, "VmRSS:"), readlines("/proc/self/status")))
    return parse(Int, split(line)[2])
end

function build(workers, n)
    opd = Float32[1e-7 * sinpi((i + 3j) / n) for i in 1:n, j in 1:n]
    node = pyramid_rate_node(:sensor; resolution=n, telescope_diameter_m=6,
        pupil_samples=n ÷ 4, modulation=2, modulation_points=15, diffraction_padding=4,
        source_wavelength_m=800e-9, source_photon_irradiance_m2_s=1,
        opd_schema="test.opd/1", photon_rate_schema="test.rate/1")
    graph = algorithm_graph((node,);
        inputs=(graph_input(:opd, :sensor => :opd, opd),),
        outputs=(graph_output(:rate, :sensor => :photon_rate),))
    return WavefrontSensors.with_pyramid_workers(workers) do
        prepare_algorithm_graph(graph)
    end
end

function exercise(workers, n, steps)
    graph = build(workers, n)
    stage = AlgorithmGraphs.prepared_graph_node(graph, Val(:sensor)).prepared
    helpers = isnothing(stage.workers) ? () : stage.workers.helpers
    @assert length(helpers) == workers - 1
    step_graph!(graph)
    reference = copy(graph_output(graph, Val(:rate)))
    @assert maximum(reference) > 0
    GC.gc()
    start = rss_kib()
    bytes = @allocated for _ in 1:steps
        step_graph!(graph)
    end
    @assert reference == graph_output(graph, Val(:rate))
    GC.gc()
    finish = rss_kib()
    refs = WeakRef[WeakRef(h.job.workspace.intensity) for h in helpers]
    push!(refs, WeakRef(stage.workspace.intensity))
    return (; start, finish, bytes, refs, reference)
end

function run(workers)
    AdaptiveOpticsSim.Backends.set_fft_provider_threads!(1)
    exercise(workers, 128, 3)
    GC.gc()
    trial = exercise(workers, 256, 64)
    GC.gc()
    GC.gc()
    alive = count(r -> !isnothing(r.value), trial.refs)
    @assert trial.bytes == 0 && alive == 0
    @assert trial.reference == exercise(1, 256, 1).reference
    println(join((workers, trial.start, trial.finish, trial.bytes, alive), ','))
end

run(parse(Int, only(ARGS)))
