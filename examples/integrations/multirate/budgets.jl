# Run one process at a time on four distinct physical cores. See README.md.
include("ranked.jl")
using AdaptiveOpticsSim.AlgorithmGraphs: GraphCPUBudget, tune_graph_cpu, with_graph_budget

const GRAPH_BYTES = 128 * 1024^2
const BASELINES = (GraphCPUBudget(), GraphCPUBudget(workers=2), GraphCPUBudget(workers=4))
const OPTICAL = (BASELINES..., GraphCPUBudget(fftw_threads=2),
    GraphCPUBudget(fftw_threads=4), GraphCPUBudget(workers=2, fftw_threads=2))
const MIRRORS = (BASELINES..., GraphCPUBudget(blas_threads=2),
    GraphCPUBudget(blas_threads=4), GraphCPUBudget(workers=2, blas_threads=2))

# Two independent mirrors with sampled dense influences. The products are
# large enough to exercise the BLAS matrix-vector path in the real adapter.
function mirror_workload()
    n, m = 128, 256
    indices = (:left, :right)
    xy = Float32[(i == 1 ? (j - 1) % 16 : (j - 1) ÷ 16) / 16 - 0.47
        for i in 1:2, j in 1:m]
    modes = Float32[exp(-1800 * (((i - 1) % n / n - 0.5 - xy[1, j])^2 +
        ((i - 1) ÷ n / n - 0.5 - xy[2, j])^2)) for i in 1:n^2, j in 1:m]
    command = Float32[1e-7 * sin(j) for j in 1:m]
    function factory()
        nodes = map(indices) do name
            deformable_mirror_surface_node(name; resolution=n, actuator_count=m,
                telescope_diameter_m=1, pdm_command_schema="command.m",
                surface_opd_schema="opd.m", actuator_coordinates_schema="coordinates.m",
                influence_functions_schema="influence.m-per-m")
        end
        parameters = map(indices) do name
            (sparse_parameter(name => :actuator_coordinates, xy),
                sparse_parameter(name => :influence_functions, modes))
        end
        return algorithm_graph(nodes;
            inputs=(graph_input(:left, :left => :pdm_command, copy(command)),
                graph_input(:right, :right => :pdm_command, -command)),
            parameters=(parameters[1]..., parameters[2]...),
            outputs=map(name -> graph_output(name, name => :surface_opd), indices))
    end
    graph = prepare_algorithm_graph(factory())
    step_graph!(graph)
    truth = map(copy, graph.outputs)
    for i in (1, 64, 517, 3720, 8040, 8773, 13929, n^2)
        ref = sum(j -> Float64(modes[i, j]) * command[j], 1:m)
        @assert isapprox(truth.left[i], ref; atol=1e-13)
    end
    @assert maximum(abs, truth.left) > 1e-8 && truth.right == -truth.left
    return factory, truth
end

published_outputs(graph) = graph.outputs

function matches(outputs, expected, b)
    if b.fftw_threads == b.blas_threads == 1
        return outputs == expected
    end
    return all(map(outputs, expected) do actual, reference
        all(isfinite, actual) && isapprox(actual, reference; rtol=64eps(Float32))
    end)
end

function sample_frame!(graph, expected, b, published=published_outputs)
    foreach(output -> fill!(output, NaN32), values(published(graph)))
    sequence = graph_step_sequence(graph)
    data = @timed step_graph!(graph)
    @assert graph_step_sequence(graph) == sequence + 1
    @assert matches(published(graph), expected, b)
    return data.time * 1e3, data.bytes, data.gctime * 1e3
end

function baseline(factory, workers)
    d = factory()
    profile = AlgorithmGraphs.profile_graph_costs(factory, d; workers)
    return prepare_algorithm_graph(d;
        execution=ThreadedGraphExecution(workers; scheduling=:ranked, profile))
end

# Run in the single-threaded reference environment between policy blocks.
function with_four_ffts(f)
    @assert FFTW.get_num_threads() == BLAS.get_num_threads() == 1
    try
        budget!(4, 1)
        return f()
    finally
        budget!(1, 1)
    end
end

function compare_budgets(io, report, name, factory, expected, candidates,
        published=published_outputs)
    definition = factory()
    verify = (graph, b) -> matches(published(graph), expected, b)
    tune() = tune_graph_cpu(factory, definition, candidates; verify, max_cores=4,
        max_graph_bytes=GRAPH_BYTES, samples=41)
    tune() # compilation and provider startup
    search = @timed tune()
    choice = search.value
    # Charge profile and live preparation to the controls. Time the live
    # selected owner separately from the search for amortization estimates.
    baseline(factory, 2)
    baseline(factory, 4)
    two = @timed baseline(factory, 2)
    four = @timed baseline(factory, 4)
    live() = with_graph_budget(choice) do
        prepare_algorithm_graph(factory(); execution=choice)
    end
    live()
    chosen = @timed live()
    for m in choice.measurements
        b = m.budget
        println(report, join((name, b.workers, b.fftw_threads, b.blas_threads,
            Int(m.median_ns), Int(m.p95_ns), m.graph_bytes, Int(b == choice.budget),
            search.time * 1e3, search.bytes, two.time * 1e3, four.time * 1e3,
            chosen.time * 1e3), ','))
    end
    flush(report)
    # In the two-rate case the best pure control in the pilot was four
    # FFTW threads. Pair it with the selected policy on new owners too.
    rates = name === :proper256
    fft4 = rates ? with_four_ffts(() -> prepare_algorithm_graph(factory())) : nothing
    labels = (:ranked2, :ranked4, :selected, :fftw4)
    function block(graph, budget, round, position, label)
        for frame in 1:5
            data = sample_frame!(graph, expected, budget, published)
            iszero(round) || println(io,
                join((name, round, position, frame, label, data...), ','))
        end
    end
    function trial(i, round, position)
        if i == 3
            return with_graph_budget(choice) do
                block(chosen.value, choice.budget, round, position, labels[i])
            end
        elseif i == 4
            return with_four_ffts() do
                block(fft4, GraphCPUBudget(fftw_threads=4), round, position, labels[i])
            end
        end
        graph = i == 1 ? two.value : four.value
        return block(graph, BASELINES[i + 1], round, position, labels[i])
    end
    # Every order occurs equally often. Retain the first frame after
    # each policy switch separately from the other four in its block.
    orders = if rates
        repeat([(i, j, k, l) for i in 1:4 for j in 1:4 for k in 1:4 for l in 1:4
            if allunique((i, j, k, l))], 2)
    else
        [ntuple(p -> mod1(r + (isodd(r) ? p - 1 : 1 - p), 3), 3) for r in 1:42]
    end
    for i in first(orders)
        trial(i, 0, i)
    end
    GC.gc(true)
    for (round, order) in enumerate(orders)
        for (position, i) in enumerate(order)
            trial(i, round, position)
        end
    end
    flush(io)
end

function benchmark_budgets(io, report; rates=false)
    Threads.nthreads(:default) == 4 || error("run with --threads=4,0")
    Backends.configure_fftw_threading!(:native)
    fft, blas = FFTW.get_num_threads(), BLAS.get_num_threads()
    try
        budget!(1, 1)
        println(io, "case,round,position,frame,policy,ms,bytes,gc_ms")
        println(report, "case,workers,fft,blas,median_ns,p95_ns,graph_bytes,selected,search_ms,search_bytes,ranked2_setup_ms,ranked4_setup_ms,live_ms")
        if rates
            factory, truth = Multirate.rate_workload(256, :proper)
            compare_budgets(io, report, :proper256, factory, truth, OPTICAL,
                Multirate.rate_products)
        else
            for n in (128, 256)
                factory = () -> sensor_graph(n, false)
                compare_budgets(io, report, Symbol(:sensors, n), factory,
                    serial_products(factory()), OPTICAL)
            end
            factory, truth = mirror_workload()
            compare_budgets(io, report, :mirrors, factory, truth, MIRRORS)
        end
        @assert FFTW.get_num_threads() == BLAS.get_num_threads() == 1
    finally
        budget!(fft, blas)
    end
end

# Hold the library settings constant throughout an independent process.
# This also gives the ranked controls a run with no prior BLAS team.
function steady_mirrors(io, label)
    Threads.nthreads(:default) == 4 || error("run with --threads=4,0")
    Backends.configure_fftw_threading!(:native)
    b = getproperty((; ranked2=BASELINES[2], ranked4=BASELINES[3],
        blas2=GraphCPUBudget(blas_threads=2), blas4=GraphCPUBudget(blas_threads=4)), label)
    fft, blas = FFTW.get_num_threads(), BLAS.get_num_threads()
    try
        budget!(1, 1)
        factory, truth = mirror_workload()
        budget!(1, b.blas_threads)
        graph = b.workers == 1 ? prepare_algorithm_graph(factory()) : baseline(factory, b.workers)
        for _ in 1:20
            sample_frame!(graph, truth, b)
        end
        GC.gc(true)
        samples = Vector{Tuple{Float64,Int,Float64}}(undef, 1001)
        for i in eachindex(samples)
            samples[i] = sample_frame!(graph, truth, b)
        end
        @assert BLAS.get_num_threads() == b.blas_threads && FFTW.get_num_threads() == 1
        println(io, "case,frame,policy,ms,bytes,gc_ms")
        for i in eachindex(samples)
            println(io, join((:mirrors, i, label, samples[i]...), ','))
        end
    finally
        budget!(fft, blas)
    end
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    if isempty(ARGS)
        benchmark_budgets(stdout, stderr)
    elseif ARGS == ["--rates"]
        benchmark_budgets(stdout, stderr; rates=true)
    elseif length(ARGS) == 2 && first(ARGS) == "--steady"
        steady_mirrors(stdout, Symbol(last(ARGS)))
    else
        error("use no arguments, --rates or --steady ranked2|ranked4|blas2|blas4")
    end
end
