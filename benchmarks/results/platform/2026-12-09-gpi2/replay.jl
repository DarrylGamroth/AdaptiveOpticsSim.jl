# Use the actual graph admission policy, including the configured Proper relay.
include("../2026-12-09-full-prefix/gpi2/replay.jl")
const ROOT = joinpath(SIMULATIONS, "gpi2")
const CONFIG = YAML.load_file(joinpath(ROOT, "simulation", "configuration.yaml"))["plant"]
const DEFINITION = joinpath(ROOT, CONFIG["definition"])
const MODELS = ("production", CONFIG["graph"], SINGLE_TRAIN_MODEL)
const TARGET = if ACCELERATOR === nothing
    Backends.HostComputeDevice()
else
    @assert ACCELERATOR.functional()
    ACCELERATOR.allowscalar(false)
    Backends.compute_device(DEVICE_ARRAY(zeros(Float32, 1)))
end

function prepare_graph(model; wind=10.0)
    execution = ACCELERATOR === nothing ? StreamGraphExecution() : CapturedGraphExecution()
    settings = (pupil_resolution=PUPIL_SIDE, optics=(resolution=2PUPIL_SIDE,),
        atmosphere=(wind_speed_m_s=[wind],))
    system = INSTRUMENT.prepare_system(DEFINITION; simulation_graph=model, settings, target=TARGET, execution)
    graph = system.graph
    count = length(system.definition.nodes)
    @assert captured_graph_node_count(graph) == (ACCELERATOR === nothing ? 0 : count)
    println(stderr, model, " nodes=", count, " wind=", wind)
    return graph
end

BLAS.set_num_threads(1)
Backends.set_fft_provider_threads!(1)

# The CPU and GPU random streams differ. Check each realization's conversion
# separately and save its seeded products for before/after comparisons.
function check_camera(graph, model, index)
    signal = Array(graph_output(graph, :detector_frame))
    frame = Array(graph_output(graph, :frame))
    @assert all(isfinite, signal)
    layout = prepared_graph_node(graph, :frame_layout)
    expected = round.(UInt16, clamp.(signal .* layout.scale .+ layout.bias, 0f0, 16383f0))
    @assert frame[layout.rows, layout.columns] == expected
    write(joinpath(RUN_DIRECTORY, "$model-camera-$index.bin"), frame)
    write(joinpath(RUN_DIRECTORY, "$model-electrons-$index.bin"), signal)
    return nothing
end

function validate_model(model)
    graph = prepare_graph(model; wind=0.0)
    products = model == SINGLE_TRAIN_MODEL ? PWFS_PRODUCTS :
        model == CONFIG["graph"] ? CONFIGURED_PRODUCTS : (:photon_rate,)
    values, atmosphere_error = snapshots(graph, (:pupil_opd, products...), model, :ordinary;
        observe=check_camera)
    checks = CPU_REFERENCE == "-" ? [] : compare_products(values, nothing, model, :ordinary, "cpu")
    reset_graph!(graph)
    stage_atmosphere!(graph, model, :reset)
    stage_command!(graph, first(POKES))
    step_graph!(graph)
    @assert graph_step_sequence(graph) == 1
    for (name, product) in (("camera", :frame), ("electrons", :detector_frame))
        actual = Array(graph_output(graph, product))
        @assert actual == read!(joinpath(RUN_DIRECTORY, "$model-$name-1.bin"), similar(actual))
    end
    return (; model, atmosphere_error, checks)
end

function run_replay()
    @assert CONFIG["graph"] == "optical-reference"
    @assert Threads.nthreads() == 1 && WARMUP > 0 && SAMPLES > 0
    @assert (CPU_REFERENCE == "-") == (ACCELERATOR === nothing)
    for model in MODELS
        parity = validate_model(model)
        GC.gc()
        if ACCELERATOR === nothing
            result = parity
        else
            ACCELERATOR.reclaim()
            # Keep validation copies and fixed-screen inputs out of the timed graph.
            timing = measure(prepare_graph(model), SAMPLES)
            println(stderr, model, " median (ms) ", timing.median_ns * 1e-6)
            result = (; parity..., timing)
        end
        open(joinpath(RUN_DIRECTORY, "$model.toml"), "w") do io
            TOML.print(io, as_toml(result); sorted=true)
        end
        GC.gc()
        ACCELERATOR === nothing || ACCELERATOR.reclaim()
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_replay()
end
