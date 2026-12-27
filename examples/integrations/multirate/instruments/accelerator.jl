# Use the same driver with the 0.5.0 package and with the checkout under test.
# No transport. The device plant and the CPU controller share a frame boundary.
if get(ENV, "REVOLT_DEVICE_APPLICATION", "script") == "package"
    using AdaptiveOpticsSim.AlgorithmGraphs
    import REVOLTReplay: IC, FG, CASES, FEEDBACK, FRAMES, inputs_for, prepare_rtc,
        prepare_device_system, submit_pixels!, history_digest, YAML, device_frames!,
        reset_loop, DeviceSession, replay_campaign!, search_campaign,
        advances_screen, admits_campaign
    import REVOLTReplay
    const DeviceApp = REVOLTReplay
else
    include("src/loop.jl")
    include("src/device.jl")
    const DeviceApp = @__MODULE__
end
include("../device_metrics.jl")

# Equality alone admits a change in the sign of a floating-point zero.
# The release reference covers every bit of all four products.
function disagreement(history, expected)
    isnothing(expected) && return (; mismatch=0, product=:none, zeros_only=false)
    for i in eachindex(history), key in keys(history[i])
        a, b = history[i][key], expected[i][key]
        if !isequal(a, b)
            return (; mismatch=i, product=key, zeros_only=history == expected)
        end
    end
    return (; mismatch=0, product=:none, zeros_only=false)
end

prepare_device_loop(spec, mode) =
    mode === :whole ? DeviceApp.prepare_captured_loop(spec, TARGET) :
    DeviceApp.prepare_device_loop(spec, mode, TARGET, fence!)

function trial!(folder, name, spec, mode, trial, expected)
    start_bytes = begin_pool!()
    setup = @timed prepare_device_loop(spec, mode)
    loop = setup.value
    fence!()
    prepared = pool_used()
    result = @timed device_frames!(loop)
    fence!()
    peak = peak_used()
    peak <= 8 * 1024^3 || error("device pool budget exceeded")
    (; history, stamps) = loop
    @assert first(history).raw != last(history).raw
    @assert first(history).command != last(history).command
    @assert all(row -> all(isfinite, row.pupil), history)
    digest = history_digest(history)
    check = disagreement(history, expected)
    if !isnothing(expected)
        @assert iszero(check.mismatch) == (digest == history_digest(expected))
    end
    key = (; name, mode, trial)
    ns = diff(stamps)
    transfer_in = mode === :host_mirror ? sizeof(graph_output(loop.plant.mirror, :surface)) :
        sizeof(loop.command)
    transfer_out = sizeof(loop.detector) + sizeof(loop.pupil)
    row = (; key..., digest, check..., start_bytes, prepared, peak,
        transfer_in, transfer_out, setup_s=setup.time, setup_bytes=setup.bytes,
        run_s=result.time, run_bytes=result.bytes, gc_ms=result.gctime * 1e3,
        quantiles(ns)...)
    record!(joinpath(folder, "runs.csv"), row)
    open(joinpath(folder, "frames.csv"), "a") do io
        iszero(filesize(io)) && println(io, "name,mode,trial,frame,ns")
        for i in eachindex(ns)
            println(io, name, ',', mode, ',', trial, ',', i, ',', ns[i])
        end
    end
    println(row)
    flush(stdout)
    return history, iszero(check.mismatch)
end

function control_digest(folder, name)
    return read(joinpath(dirname(folder), "release", name * ".sha256"), String)
end

# The grouped executor also changes from captured to ordinary node execution.
# Test that difference separately with the same nodes on just one stream.
function check_streams(folder, name, spec)
    captured, _ = trial!(folder, name, spec, :whole, 0, nothing)
    @assert history_digest(captured) == control_digest(folder, name)
    serial, _ = trial!(folder, name, spec, :stream, 0, captured)
    grouped, _ = trial!(folder, name, spec, :grouped, 0, captured)
    @assert history_digest(grouped) == history_digest(serial)
    for product in keys(first(serial))
        frame = findfirst(i -> !isequal(serial[i][product], captured[i][product]),
            eachindex(serial))
        isnothing(frame) && continue
        a, b = serial[frame][product], captured[frame][product]
        different = count(!, isequal.(a, b))
        max_delta = maximum(abs, Float64.(a) .- Float64.(b))
        record!(joinpath(folder, "differences.csv"),
            (; name, product, frame, different, max_delta))
    end
    @assert history_digest(serial) == history_digest(captured)
end

function trace_instrument(folder, name, spec)
    digest = control_digest(folder, name)
    for mode in (:whole, :overlap, :grouped)
        loop = prepare_device_loop(spec, mode)
        device_frames!(loop, 1:8)
        label = name * "-" * string(mode)
        profile_range!(folder, label) do
            device_frames!(loop, 9:20)
        end
        device_frames!(loop, 21:FRAMES)
        fence!()
        actual = history_digest(loop.history)
        record!(joinpath(folder, "checks.csv"), (; name, mode, actual, valid=actual == digest))
        @assert actual == digest
    end
end

function benchmark_instrument(folder, name, spec, modes)
    expected, _ = trial!(folder, name, spec, :whole, 0, nothing)
    control = joinpath(dirname(folder), "release", name * ".sha256")
    if basename(folder) == "release"
        write(control, history_digest(expected))
    else
        control_digest(folder, name) == history_digest(expected) ||
            error("whole-graph history differs from the reference")
    end
    accepted = Symbol[:whole]
    for mode in modes
        _, valid = trial!(folder, name, spec, mode, 0, expected)
        if !valid && basename(folder) == "phase62"
            error("$name $mode changed the reference history")
        end
        valid && push!(accepted, mode)
    end
    for trial in 1:3
        for mode in (isodd(trial) ? accepted : reverse(accepted))
            _, valid = trial!(folder, name, spec, mode, trial, expected)
            valid || error("a previously admitted placement changed the trajectory")
        end
    end
end

function main(args)
    backend, root, directory, build = args
    build in ("release", "candidate", "phase61", "phase62", "trace", "streams") ||
        error("choose release, candidate, phase61, phase62, trace or streams")
    folder = joinpath(directory, backend, build)
    ispath(folder) && error("supply an unused results directory")
    mkpath(folder)
    modes = build == "release" ? () :
        build == "candidate" ? (:split, :overlap, :host_mirror) : (:overlap, :grouped)
    for (name, digest) in CASES
        spec = inputs_for(joinpath(root, name), digest)
        if build == "trace"
            trace_instrument(folder, name, spec)
        elseif build == "streams"
            check_streams(folder, name, spec)
        else
            benchmark_instrument(folder, name, spec, modes)
        end
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && main(ARGS)
