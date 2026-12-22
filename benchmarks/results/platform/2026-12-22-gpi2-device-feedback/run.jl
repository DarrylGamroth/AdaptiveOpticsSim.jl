using SHA
include("../2026-12-22-gpi2-loop/common.jl")
@assert backend == "cuda" && sides == [960]
const FG = FilterGraphs
const FGA = FilterGraphAlgorithms
include(joinpath(simulations, "tools", "simulation_feedback.jl"))
include("replay.jl")

function check_bundle(path, directory)
    report = Calibration.read_bundle(directory).report
    declaration = IC.load_simulation(path)
    settings = IC.settings(declaration, Dict())
    @assert IC.prescription_identity(declaration, settings) == report["source_prescription_identity"]
    @assert Calibration.digest(joinpath(directory, "graph.conf")) == report["graph_sha256"]
    for (name, hash) in report["artifact_sha256"]
        @assert Calibration.digest(joinpath(directory, "artifacts", name)) == hash
    end
    @assert !haskey(report, "reference_figure")
    @assert report["measurement_count"] == 11104 && report["mode_count"] == 1509
    println("Calibration rank ", report["retained_rank"], ", graph ", report["graph_sha256"])
end

function run_comparison()
    recipe = Calibration.read_recipe(application)
    @assert isempty(get(recipe, "settings", Dict()))
    path = joinpath(application, recipe["simulation"])
    check_bundle(path, bundle(960))
    configuration = IC.load_rtc(joinpath(application, recipe["rtc_configuration"]))
    limits = C.reference_command_limits(recipe, configuration, (:woofer, :tweeter, :tiptilt))
    graph = Calibration.prepare_bundle_graph(bundle(960))
    try
        open(joinpath(work, "static.csv"), "w") do io
            system = on_grid(960) do
                IC.prepare_system(path; target, execution, calibration=true)
            end
            check_grid(system, 960)
            probes(io, prepare_pair(system, graph), limits)
        end
        open(joinpath(work, "paired.csv"), "w") do io
            println(io, "seed,control,matched_max_command_delta_nm,incident_nm,residual_nm," *
                "p95_nm,max_nm,first_frame_and_atmosphere_sha256,median_ms,p95_ms,max_ms")
            hashes = Set{String}()
            for (order, seed) in enumerate((1, 11, 21, 31))
                GC.gc(true)
                CUDA.reclaim()
                settings = Dict("atmosphere" => Dict("rng_seed" => seed))
                system = on_grid(960) do
                    IC.prepare_system(path; target, execution, settings, simulation_graph="production")
                end
                @assert system.configured["atmosphere"]["rng_seed"] == seed
                check_grid(system, 960)
                pair = prepare_pair(system, graph)
                push!(hashes, compare_seed(io, pair, limits, seed, order))
            end
            @assert length(hashes) == 4
        end
    finally
        FilterGraphPipeWire.close_execution(graph)
    end
end

run_comparison()
