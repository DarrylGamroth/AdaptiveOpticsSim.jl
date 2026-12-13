# Offline instrument validation. See ANALYSIS_PLAN.md for the input generator
# and the independent HCIPy checks. Files use Julia column order throughout.
using AdaptiveOpticsSim, AdaptiveOpticsSim.AlgorithmGraphs
using LinearAlgebra, Proper, Test, YAML
import CUDA

function cal2_graph(path, ::Type{T}, clear, device) where {T}
    document = YAML.load_file(path)
    optics = first(document["nodes"])
    # The matched Float32 case changes only the field and FFT precision.
    if T === Float32 && optics["type"] == "proper_optical_train_f64"
        optics["type"] = "proper_optical_train_f32"
    end
    config = optics["config"]
    if clear
        # Keep every lens, aperture and the unfringed stop for photometry.
        steps = config["steps"]
        i = only(findall(s -> s["op"] == "circular_obscuration", steps))
        deleteat!(steps, i)
    end
    p = config["pupil_resolution"]
    storage() = device ? CUDA.zeros(T, p, p) : zeros(T, p, p)
    bindings = (pupil_opd=storage(), pupil_amplitude=storage())
    definition = load_algorithm_graph(document; bindings)
    target = AdaptiveOpticsSim.Backends.compute_device(bindings.pupil_opd)
    execution = device ? CapturedGraphExecution() : StreamGraphExecution()
    graph = prepare_algorithm_graph(definition; target, execution)
    if device
        @test captured_graph_node_count(graph) == length(document["nodes"])
    end
    return graph
end

function cal2_inputs(packet, ::Type{T}) where {T}
    opd = T.(packet[1, :, :])
    amplitude = T.(packet[2, :, :])
    n = size(opd, 1)
    x = ((1:n) .- (n ÷ 2 + 1)) ./ n
    # [y,x] as delivered by the publisher. Signed perturbations are in OPD.
    probe = T[40e-9 * (u - 0.4v) for v in x, u in x]
    companion = T[1.55e-6 * (5u - 2v) for v in x, u in x]
    return amplitude, (; gpi=opd, flat=zeros(T, n, n), plus=probe, minus=-probe, companion)
end

function expose!(graph, amplitude, opd)
    AlgorithmGraphs.copyto_graph_input!(graph, :pupil_amplitude, amplitude)
    AlgorithmGraphs.copyto_graph_input!(graph, :pupil_opd, opd)
    step_graph!(graph)
    return Array(graph_output(graph, :intensity))
end

function check_cal2(path, packet, output, branch, profile)
    camera = profile == "camera"
    clear = branch == "clear"
    T = profile == "reference" ? Float64 : Float32
    amplitude, inputs = cal2_inputs(packet, T)
    cpu = cal2_graph(path, T, clear, false)
    gpu = cal2_graph(path, T, clear, true)
    cases = if camera
        (:gpi,)
    elseif clear
        (:flat, :companion)
    elseif branch == "scc_unfringed"
        keys(inputs)
    else
        (:gpi, :flat, :plus, :minus)
    end
    label = profile == "reference" ? branch : "$(profile)_$branch"
    first_image = nothing
    for name in cases
        reference = expose!(cpu, amplitude, inputs[name])
        actual = expose!(gpu, amplitude, inputs[name])
        @test all(isfinite, reference) && minimum(reference) >= 0 && sum(reference) > 0
        image_error = norm(actual - reference) / norm(reference)
        flux_error = abs(sum(Float64, actual) / sum(Float64, reference) - 1)
        @info "CAL2 CPU/CUDA" label name image_error flux_error
        @test image_error < (T === Float32 ? 5e-4 : 1e-8)
        @test flux_error < (T === Float32 ? 5e-5 : 1e-9)
        stem = joinpath(output, "$(label)_$name")
        write(stem * ".cpu", reference)
        write(stem * ".cuda", actual)
        if !camera
            # LLOWFS ends on a sphere. Read its native reference envelope
            # without interpreting it as a planar electric field.
            for (graph, image, backend) in ((cpu, reference, "cpu"), (gpu, actual, "cuda"))
                owner = AlgorithmGraphs.prepared_graph_node(graph, Val(:optics))
                field = Array(Proper.prop_get_wavefront(owner.workspace.wavefront))
                @test abs2.(field) ≈ image rtol=8eps(T)
                write(stem * ".$backend.field", field)
            end
        end
        name == first(cases) && (first_image = actual)
    end
    reset_graph!(gpu)
    @test expose!(gpu, amplitude, inputs[first(cases)]) == first_image
end

function main(root, output, profiles)
    BLAS.set_num_threads(1)
    AdaptiveOpticsSim.Backends.set_fft_provider_threads!(1)
    CUDA.allowscalar(false)
    packet = read!(joinpath(output, "packet.bin"), zeros(Float32, 2, 240, 240))
    @testset "CAL2 $profile" for profile in profiles
        profile in ("reference", "matched", "camera") || error("unknown profile $profile")
        camera = profile == "camera"
        directory = joinpath(root, "cal2", "generated", camera ? "camera-cred2-f32" : "")
        branches = camera ? ("scc", "scc_unfringed", "llowfs") :
            ("scc", "scc_unfringed", "llowfs", "clear")
        @testset "$branch" for branch in branches
            clear = branch == "clear"
            path = joinpath(directory, (clear ? "scc_unfringed" : branch) * ".yaml")
            check_cal2(path, packet, output, branch, profile)
            GC.gc()
            CUDA.reclaim()
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    profiles = length(ARGS) > 2 ? ARGS[3:end] : ("reference", "matched", "camera")
    main(ARGS[1], ARGS[2], profiles)
end
