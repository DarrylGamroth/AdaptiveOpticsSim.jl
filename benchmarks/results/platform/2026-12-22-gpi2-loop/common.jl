using LinearAlgebra, Statistics, YAML
const simulations, application, work, backend = abspath(ARGS[1]), abspath(ARGS[2]),
    abspath(ARGS[3]), ARGS[4]
const sides = parse.(Int, ARGS[5:end])
@assert !isempty(sides) && all(>(0), sides) && allunique(sides)
# The upstream modal tools pass the system install prefix explicitly for
# relaxed SPA JSON. Point only those parser calls to the selected installation.
function local_tools(source)
    tools = joinpath(source, "tools")
    get(ENV, "PIPEWIREAO_PREFIX", "/opt/pipewireao") == "/opt/pipewireao" && return tools
    scratch = cp(tools, joinpath(mktempdir(), "tools"))
    for file in ("modal_calibration.jl", "modal_validation.jl")
        path = joinpath(scratch, "interaction_calibration", file)
        original = read(path, String)
        write(path, replace(original, string('"', "/opt/pipewireao", '"') =>
            """ENV["PIPEWIREAO_PREFIX"]"""))
    end
    return scratch
end

const tools = local_tools(simulations)
include(joinpath(tools, "calibration-runtime.jl"))
include(joinpath(tools, "interaction_calibration", "InteractionCalibration.jl"))
const C = InteractionCalibration
const AG = AdaptiveOpticsSim.AlgorithmGraphs
const B = AdaptiveOpticsSim.Backends
const IC = PipeWireAORTC.InstrumentConfiguration
const Calibration = PipeWireAORTC.InstrumentCalibration
const target = calibration_target(backend)
const execution = calibration_execution(backend == "cuda" ? "capture" : "stream")
if backend == "cuda"
    import CUDA, MathDx
    CUDA.allowscalar(false)
end
BLAS.set_num_threads(1)
B.set_fft_provider_threads!(1)
mkpath(work)
bundle(side) = joinpath(work, "calibration-$side")
cache(side) = joinpath(work, "layout-$side")
function on_grid(run, side)
    return withenv("PWFS_SIDE" => string(side)) do
        backend == "cuda" || return run()
        B.with_fft_tuning(run, B.CUDABackend(); cache_path=cache(side))
    end
end

# Check the physical graph that actually ran, including the first calibration exposure.
function check_grid(system, side)
    sensors = filter(values(system.graph.nodes)) do node
        hasproperty(node.owner, :prepared) &&
            node.owner.prepared isa AdaptiveOpticsSim.WavefrontSensors.PreparedPyramidOptics
    end
    @assert !isempty(sensors)
    for sensor in sensors
        p = sensor.owner.prepared
        @assert size(p.workspace.intensity) == (side, side)
    end
    return nothing
end
