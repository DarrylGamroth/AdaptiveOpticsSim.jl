# CPU diagnostic only. Compare native SCC against two interventions, one at
# a time. Never rebase a live graph or use these internal hooks in a replay.
include("cal2_hcipy.jl")

const ProperExt = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimProperExt)

function diagnostic_train(path, packet, T)
    graph = cal2_graph(path, T, false, false)
    copyto!(graph_input(graph, :pupil_opd), T.(packet[1, :, :]))
    copyto!(graph_input(graph, :pupil_amplitude), T.(packet[2, :, :]))
    owner = AlgorithmGraphs.prepared_graph_node(graph, Val(:optics))
    ProperExt._begin_optical_train!(owner)
    return owner
end

function trace_scc(root, output)
    BLAS.set_num_threads(1)
    AdaptiveOpticsSim.Backends.set_fft_provider_threads!(1)
    path = joinpath(root, "cal2", "generated", "scc.yaml")
    packet = read!(joinpath(output, "packet.bin"), zeros(Float32, 2, 240, 240))
    runs = map(T -> diagnostic_train(path, packet, T),
        (; reference=Float64, native=Float32, stored=Float64, local_z=Float32))
    println("step,field_error,stored_error,local_z_error,pitch_error,local_z_pitch_error")
    for (i, step) in enumerate(runs.reference.plan.steps)
        # Only the distance to the waist affects this envelope calculation.
        # Move both z coordinates by the same amount before each operation.
        wf = runs.local_z.workspace.wavefront
        wf.z_w0_m -= wf.z_m
        wf.z_m = 0
        for owner in runs
            w = owner.workspace
            ProperExt._train_optic!(w.wavefront, owner.plan.steps[i], w.masks[i], w.context)
        end
        # The storage control retains Float64 propagation within each step.
        stored = runs.stored.workspace.wavefront.field
        stored .= ComplexF32.(stored)
        waves = map(run -> run.workspace.wavefront, runs)
        ref = waves.reference
        field_error(w) = norm(w.field - ref.field) / norm(ref.field)
        pitch_error(w) = w.sampling_m / ref.sampling_m - 1
        println(join((step.name, field_error(waves.native), field_error(waves.stored),
            field_error(waves.local_z), pitch_error(waves.native), pitch_error(waves.local_z)), ','))
    end
    # Require the instrumented paths to reproduce the normal CPU graph exactly.
    for (owner, prefix) in ((runs.reference, ""), (runs.native, "matched_"))
        field = Proper.prop_get_wavefront(owner.workspace.wavefront)
        saved = read!(joinpath(output, prefix * "scc_gpi.cpu.field"), similar(field))
        field == saved || error("instrumented SCC diverged from the original replay")
    end
end

trace_scc(ARGS...)
