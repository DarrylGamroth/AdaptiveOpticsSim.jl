using LinearAlgebra, Statistics, SHA, YAML
const simulations, application, work = abspath.(ARGS[1:3])
const sizes = parse.(Int, ARGS[4:end])
@assert !isempty(sizes) && allunique(sizes) && all(in((240, 360, 480)), sizes)
mkpath(work)
# Resolve the upstream SPA JSON reader against the selected native installation.
function local_tools()
    scratch = cp(joinpath(simulations, "tools"), joinpath(mktempdir(), "tools"))
    for file in ("modal_calibration.jl", "modal_validation.jl")
        path = joinpath(scratch, "interaction_calibration", file)
        text = replace(read(path, String), "\"/opt/pipewireao\"" => "ENV[\"PIPEWIREAO_PREFIX\"]")
        if file == "modal_calibration.jl" && Threads.nthreads() > 1 &&
                basename(PROGRAM_FILE) == "acquire.jl"
            # Interpose only at the open-loop measurement call in the temporary copy.
            call = "reference, interaction, mode_rms = measure_pyramid_response!("
            @assert count(call, text) == 1
            text = replace(text, call => """
                reference, interaction, mode_rms = Main.partitioned!(
                    declaration, settings, target, execution, concrete, parameters,
                """)
        end
        write(path, text)
    end
    return scratch
end
const tools = local_tools()
include(joinpath(tools, "calibration-runtime.jl"))
include(joinpath(tools, "interaction_calibration", "InteractionCalibration.jl"))
const C = InteractionCalibration
const AG = AdaptiveOpticsSim.AlgorithmGraphs
const B = AdaptiveOpticsSim.Backends
const IC = PipeWireAORTC.InstrumentConfiguration
const Calibration = PipeWireAORTC.InstrumentCalibration
const target = calibration_target("cpu")
const execution = calibration_execution("stream")
BLAS.set_num_threads(1)
B.set_fft_provider_threads!(1)
bundle(n) = joinpath(work, "calibration-$n")

function recipe_for(n)
    recipe = Calibration.read_recipe(application)
    get!(recipe, "settings", Dict{String,Int}())["pupil_resolution"] = n
    return recipe
end

function check_grid(system, n)
    p = system.graph.nodes.pyramid.owner.prepared
    @assert size(p.input.opd) == (n, n)
    @assert size(p.workspace.intensity) == (4n, 4n)
    @assert size(p.output.values) == (240, 240)
    @assert size(AG.hil_frame_buffer(system.boundary)) == (242, 240)
end
