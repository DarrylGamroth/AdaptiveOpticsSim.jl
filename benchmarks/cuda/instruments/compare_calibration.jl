# Run with the instrument environment after selecting the new reconstructor.
# Re-score both frozen matrices on the same locked frames, through the same
# RTC graph and background. Keep the locked probes out of model selection.
using JSON, LinearAlgebra
const root, application, maps, capture, selection = abspath.(ARGS)
include(joinpath(root, "tools", "interaction_calibration", "pyramid_replay.jl"))
const Replay = PyramidCalibrationReplay

function compare_controllers()
    BLAS.set_num_threads(1)
    recipe = Replay.load_recipe(joinpath(application, "calibration", "pyramid-replay.yaml"))
    Replay.selected_bindings(selection, recipe; application)
    command = Replay.command_map(recipe, maps)
    path = joinpath(capture, "capture.json")
    inputs = JSON.parsefile(path)
    chosen = JSON.parsefile(joinpath(selection, "selection.json"))
    @assert chosen["passes_locked"] && chosen["capture_manifest_sha256"] == Replay.digest(path)
    @assert chosen["recipe_sha256"] == recipe.sha256
    background = Replay.float_array(capture, inputs["background"], (recipe.detector_size,))
    Replay.with_replay_controller(application, recipe, background) do acquisition
        @assert chosen["acquisition_graph_sha256"] == acquisition.graph_hash
        heldout = [Replay.heldout_capture(recipe, capture, binding, acquisition)
            for binding in inputs["locked"]]
        previous = joinpath(application, "generated", "pyramid-calibration")
        println("controller,repeat,sse,zero_sse,sparse_sse,mixed_sse")
        for (label, folder) in (("original", previous), ("selected", selection))
            receipt = JSON.parsefile(joinpath(folder, "selection.json"))
            binding = receipt["controller_binding"]
            @assert binding["sign"] == recipe.command["controller_sign"]
            matrix = Replay.float_array(folder, binding, Tuple(binding["shape"]))
            for (i, observation) in enumerate(heldout)
                score = Replay.inverse_score(binding["sign"] .* matrix, command.B, observation)
                if label == "selected"
                    expected = chosen["selected_locked_scores"][i]["absolute_physical_sse"]
                    @assert score.eligible && isapprox(score.absolute_physical_sse, expected)
                end
                println(join((label, i, score.absolute_physical_sse, score.zero_command_sse,
                    score.groups["sparse"].absolute_physical_sse,
                    score.groups["mixed"].absolute_physical_sse), ','))
            end
        end
    end
end

compare_controllers()
