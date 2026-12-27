# Diagnostic for a previously verified REVOLT Classic capture. Run separately
# from cuda_reuse.jl latency measurements, with the same package preferences.
include("../instruments/cuda_reuse.jl")

function timed_classic_frames!(times, loop)
    (; plant, spec, rtc, owner, command, pixels, detector, pupil, history, stamps) = loop
    # Split the normal synchronous step at its existing submission boundary.
    # Record host wall time, including any wait or transfer in each call.
    graph = plant.graph
    stamps[1] = time_ns()
    for i in eachindex(history)
        AlgorithmGraphs.copyto_graph_input!(graph, :pdm_command, command)
        uploaded = time_ns()
        ticket = step_graph_async!(graph)
        submitted = time_ns()
        wait_graph_step!(ticket)
        completed = time_ns()
        @assert graph_step_sequence(graph) == i
        copyto!(detector, pixels)
        received = time_ns()
        submit_pixels!(rtc, owner, command, spec, detector, i)
        controlled = time_ns()
        row = history[i]
        copyto!(row.raw, rtc.inputs.raw)
        copyto!(row.command, command)
        copyto!(row.feedback, rtc.inputs[FEEDBACK])
        recorded = time_ns()
        copyto!(row.pupil, pupil)
        stopped = time_ns()
        times[i] = (uploaded - stamps[i], submitted - uploaded, completed - submitted,
            received - completed, controlled - received, recorded - controlled, stopped - recorded)
        stamps[i + 1] = stopped
    end
    return nothing
end

function trace_classic!(loop, folder)
    device_frames!(loop, 1:8)
    profile_range!(folder, basename(folder)) do
        device_frames!(loop, 9:20)
    end
    device_frames!(loop, 21:FRAMES)
end

function classic_pass!(folder, loop, reference, timings, mode, trial)
    loop = reset_loop(loop)
    fence!()
    reset_peak!()
    result = @timed begin
        if mode === :normal
            device_frames!(loop)
        elseif mode === :stages
            timed_classic_frames!(timings, loop)
        elseif mode === :trace
            trace_classic!(loop, folder)
        else
            error("unknown mode")
        end
        fence!()
    end
    @assert graph_step_sequence(loop.plant.graph) == FRAMES
    peak = peak_used()
    @assert peak <= DEVICE_LIMIT
    (; actual, verifier) = verify_history!(reference, loop.history)
    @assert actual == reference.digest
    samples = diff(loop.stamps)
    stats = quantiles(samples)
    row = (; mode, trial, digest=actual, verifier, peak, run_s=result.time,
        run_bytes=result.bytes, gc_s=result.gctime, stats...)
    record!(joinpath(folder, "passes.csv"), row)
    if mode === :stages
        open(joinpath(folder, "stages.csv"), "a") do io
            iszero(filesize(io)) && println(io,
                "trial,frame,upload_ns,submit_ns,wait_ns,pixels_ns,control_ns,record_ns,pupil_ns")
            for i in eachindex(timings)
                @assert sum(timings[i]) == samples[i]
                println(io, trial, ',', i, ',', join(timings[i], ','))
            end
        end
    end
    println(row)
    flush(stdout)
    return loop
end

function diagnose_classic(args)
    backend, root, folder, refs = args
    @assert backend == "cuda" && REVOLTReplay.DEVICE_ROOT == root
    ispath(folder) && error("supply an unused output directory")
    mkpath(folder)
    @show pathof(AdaptiveOpticsSim) pathof(REVOLTReplay)
    name, digest = first(CASES)
    @assert name == "revolt-classic"
    spec = inputs_for(joinpath(root, name), digest)
    reference = history_check(read(joinpath(refs, name * ".sha256"), String))
    times = Vector{NTuple{7,UInt64}}(undef, FRAMES)
    loop = prepare_device_loop(spec, :whole)
    device_frames!(loop)
    fence!()
    @assert verify_history!(reference, loop.history).actual == reference.digest
    for trial in 0:4
        modes = isodd(trial) ? (:normal, :stages) : (:stages, :normal)
        for mode in modes
            loop = classic_pass!(folder, loop, reference, times, mode, trial)
        end
    end
    classic_pass!(folder, loop, reference, times, :trace, 1)
end

abspath(PROGRAM_FILE) == (@__FILE__) && diagnose_classic(ARGS)
