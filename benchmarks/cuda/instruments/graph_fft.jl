# Offline REVOLT YAML graph replay. Use the instrument environment and pass
# the adaptive-optics-simulations checkout as the first argument.
include("../../../test/instrument_replay.jl")
using Statistics
const Provider = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimCUDAExt)
BLAS.set_num_threads(1)
Backends.set_fft_provider_threads!(1)
CUDA.allowscalar(false)

function timed_frame!(graph)
    start = time_ns()
    step_graph!(graph)
    return (time_ns() - start) / 1000
end

function measure!(graphs, restore!, valid)
    for graph in graphs
        restore!(graph)
        timed_frame!(graph)
        @assert valid(graph)
        @assert @allocated(step_graph!(graph)) == 0
        @assert CUDA.@allocated(step_graph!(graph)) == 0
    end
    # Follow the same evolving wind sequence with each independently
    # prepared graph. Rotate order so the same graph doesn't always go first.
    times = zeros(length(graphs), 60)
    for frame in axes(times, 2), offset in 0:(length(graphs) - 1)
        index = mod1(frame + offset, length(graphs))
        times[index, frame] = timed_frame!(graphs[index])
    end
    return median.(eachrow(times))
end

function compare(root, name, dir)
    case = instrument_case(root, name; pupil_resolution=240)
    cpu = IC.prepare_system(case.model; target=Backends.HostComputeDevice(),
        execution=StreamGraphExecution()).graph
    screens = instrument_screens(cpu)
    command!(cpu, true, 1f0)
    step_graph!(cpu)
    reference = read_frame(cpu, case)
    target = Backends.compute_device(CUDA.zeros(Float32, 1))
    builds = Ref(0)
    layout = Ref("")
    function build()
        builds[] += 1
        graph = IC.prepare_system(case.model; target, execution=CapturedGraphExecution()).graph
        @assert captured_graph_node_count(graph) == length(graph.nodes)
        choices = Provider._tune_ffts[].observed
        names = sort!(collect(keys(choices)))
        layout[] = join(uppercase(first(Provider._layout_name(choices[k]))) for k in names)
        return graph
    end
    function restore!(graph)
        reset_graph!(graph)
        stage_screens!(graph, screens)
        command!(graph, true, 1f0)
        CUDA.synchronize()
    end
    worst = Ref(0.0)
    function valid(graph)
        rate = Array(graph_output(graph, case.rate))
        err = norm(rate - reference.rate) / norm(reference.rate)
        worst[] = max(worst[], err)
        frame = Array(graph_output(graph, case.frame))
        adc_ok = case.fractional_codes ? isapprox(frame, reference.frame; rtol=5e-4) :
            maximum(abs, Int.(frame) .- Int.(reference.frame)) <= 1
        return err < 5e-4 && adc_ok
    end
    function search(extra, path)
        return Backends.prepare_fft_graph(build, step_graph!, valid, Backends.CUDABackend();
            reset! = restore!, cache_path=path, graph_key=name, extra_trials=extra)
    end
    native = Provider._build_fft_graph(build, Dict{String,Bool}())
    for key in sort!(collect(keys(native.layouts)))
        fields = split(key, '|')
        println(stderr, name, " ", fields[1], " ", fields[end - 2])
    end
    flush(stderr)
    # Warm both policies and the cache reader before measuring preparation.
    warm = joinpath(dir, "warm")
    search(0, warm)
    search(10, warm)
    search(10, warm)
    GC.gc(true)
    path = joinpath(dir, name)
    builds[] = 0
    before = CUDA.CUDACore.alloc_stats.alloc_bytes
    previous = @timed search(0, path)
    old_bytes = CUDA.CUDACore.alloc_stats.alloc_bytes - before
    old_layout = layout[]
    previous_trials = builds[] - 1
    builds[] = 0
    before = CUDA.CUDACore.alloc_stats.alloc_bytes
    enhanced = @timed search(10, path)
    search_bytes = CUDA.CUDACore.alloc_stats.alloc_bytes - before
    new_layout = layout[]
    trials = builds[] - 1
    builds[] = 0
    before = CUDA.CUDACore.alloc_stats.alloc_bytes
    hit = @timed search(10, path)
    hit_bytes = CUDA.CUDACore.alloc_stats.alloc_bytes - before
    @assert layout[] == new_layout
    @assert builds[] == 1
    latencies = measure!((native.owner, previous.value, enhanced.value, hit.value), restore!, valid)
    println(join((name, length(native.layouts), previous_trials, trials, old_layout, new_layout,
        latencies...,
        previous.time, enhanced.time, hit.time, old_bytes, search_bytes, hit_bytes, worst[]), ','))
    flush(stdout)
end

println("model,keys,old_trials,trials,old_layout,layout,native_us,old_us,search_us,hit_us,old_s,search_s,hit_s,old_bytes,search_bytes,hit_bytes,max_rate_error")
mktempdir() do dir
    for name in ("revolt-copper", "revolt-classic")
        compare(abspath(only(ARGS)), name, dir)
        GC.gc(true)
    end
end
