include("frames.jl")

const BASELINE = "0040738fe8a1bde541533d2dc04107088c1b82fc"
const BATCH = 64
const PAIRS_PER_BLOCK = 100

function restore_baseline_capture!()
    source_tree = pkgdir(AdaptiveOpticsSim)
    baseline_source(path) = read(`git -C $source_tree show $(BASELINE):$path`, String)
    random = baseline_source("src/backends/random.jl")
    enqueue = baseline_source("src/detectors/frame_enqueue.jl")

    # Use a separate kernel name to keep the optimized native executable live.
    baseline_kernel = "_baseline_counter_poisson_noise_kernel!"
    for pattern in (r"(?ms)^@kernel function _counter_poisson_noise_kernel!\(.*?^end$",
                    r"(?ms)^function _counter_poisson_noise_async!\(.*?^end$")
        definition = match(pattern, random).match
        definition = replace(definition, "_counter_poisson_noise_kernel!" => baseline_kernel)
        Base.include_string(Backends, definition, "baseline-random.jl")
    end
    for pattern in (r"(?ms)^@kernel function _fill_enqueued_detector_scratch_kernel!\(.*?^end$",
                    r"(?ms)^@inline function _enqueue_detector_poisson_rate!\(.*?^end$")
        Base.include_string(Detectors, match(pattern, enqueue).match, "baseline-enqueue.jl")
    end
    return nothing
end

function verify_capture!(graph, config, archived)
    measured = verify_frames!(graph, config)
    measured["native_nodes"] = native_nodes(graph.execution.captured.graph)
    for name in ("frames", "after_reset", "native_nodes")
        @assert measured[name] == archived[config.name][name]
    end
    return measured
end

function sample_case!(csv, baseline, optimized, config, block)
    reset_graph!(baseline)
    reset_graph!(optimized)
    replay!(baseline, WARMUP)
    replay!(optimized, WARMUP)
    @assert fingerprint(baseline) == fingerprint(optimized)
    baseline_times = Matrix{Int}(undef, BATCH, PAIRS_PER_BLOCK)
    optimized_times = similar(baseline_times)
    for pair in 1:PAIRS_PER_BLOCK
        baseline_samples = view(baseline_times, :, pair)
        optimized_samples = view(optimized_times, :, pair)
        if isodd(pair + block)
            measure!(baseline_samples, baseline)
            measure!(optimized_samples, optimized)
        else
            measure!(optimized_samples, optimized)
            measure!(baseline_samples, baseline)
        end
    end
    @assert fingerprint(baseline) == fingerprint(optimized)
    for pair in 1:PAIRS_PER_BLOCK, frame in 1:BATCH
        first_variant = isodd(pair + block) ? "baseline" : "optimized"
        println(csv, config.name, ',', block, ',', pair, ',', frame, ',',
            first_variant, ',', baseline_times[frame, pair], ',', optimized_times[frame, pair])
    end
    return nothing
end

function paired_main(output)
    @assert BACKEND == "cuda"
    @assert Threads.nthreads() == 1
    BLAS.set_num_threads(1)
    Backends.set_fft_provider_threads!(1)
    CUDA.versioninfo()
    input = BackendArray([1000f0 + 100f0 * sinpi(Float32(i + j) / WIDTH)
        for i in 1:WIDTH, j in 1:WIDTH])
    configs = (first(CONFIGS), last(CONFIGS))
    optimized = map(config -> detector_graph(input, config), configs)
    restore_baseline_capture!()
    baseline = map(config -> Base.invokelatest(detector_graph, input, config), configs)

    captures = Dict()
    for (label, graphs) in (("baseline", baseline), ("optimized", optimized))
        archived = TOML.parsefile(joinpath(@__DIR__, "$label-cuda.toml"))["cases"]
        captures[label] = Dict(config.name => verify_capture!(graph, config, archived)
            for (graph, config) in zip(graphs, configs))
    end
    open(output * ".csv", "w") do csv
        println(csv, "case,block,pair,frame,first_variant,baseline_ns,optimized_ns")
        for block in 1:BLOCKS, offset in eachindex(configs)
            i = mod1(block + offset - 1, length(configs))
            sample_case!(csv, baseline[i], optimized[i], configs[i], block)
        end
    end
    open(output * ".toml", "w") do io
        TOML.print(io, Dict("captures" => captures, "blocks" => BLOCKS,
            "frames_per_pair" => BATCH, "pairs_per_block" => PAIRS_PER_BLOCK,
            "baseline_commit" => BASELINE, "warmup_frames" => WARMUP); sorted=true)
    end
end

paired_main(ARGS[2])
