# One process per backend. Use the existing clocked replay
# for the dual-camera case, with its original command and timestamp checks.
using SHA, FITSIO
const directory = pop!(ARGS)
include("../../../cuda/instruments/clocked_exposures.jl")

const on_host = BACKEND == "cpu"
const execution = on_host ? StreamGraphExecution() : CapturedGraphExecution()
allocation_counts() = on_host ? (0, 0) : (AllocStats.alloc_count, AllocStats.alloc_bytes)
refresh_stamp() = BACKEND == "amdgpu" ? AMDGPU.memory_stats().last_updated : 0

function captured(graph)
    on_host && return 0
    n = captured_graph_node_count(graph)
    @assert n == length(graph.nodes) > 0
    return n
end

function product!(io, label, name, input)
    x = Array(input)
    @assert all(isfinite, x)
    digest = bytes2hex(sha256(reinterpret(UInt8, vec(x))))
    println(io, join((label, name, eltype(x), join(size(x), 'x'),
        sum(Float64, abs.(x)), digest), ','))
    if get(ENV, "SAVE_PRODUCTS", "0") == "1"
        write(joinpath(directory, "$label-$name.bin"), x)
    end
    return x
end

function record_block!(times, step!::F) where {F}
    for i in eachindex(times)
        start = time_ns()
        step!()
        times[i] = time_ns() - start
    end
end

function time_blocks!(step!::F, verify!::G, io, label, nodes, count) where {F,G}
    times = zeros(Int, count)
    GC.gc(true)
    record_block!(times, step!)
    verify!(count)
    # Compile the allocation probe too, before collecting the paired blocks.
    @allocated record_block!(times, step!)
    verify!(count)
    if get(ENV, "COORDINATED", "0") == "1"
        println("READY ", label)
        flush(stdout)
        @assert readline() == "run"
    end
    for block in 1:4
        last_update = refresh_stamp()
        calls, bytes = allocation_counts()
        start = time_ns()
        host = @allocated record_block!(times, step!)
        stop = time_ns()
        events, device = allocation_counts() .- (calls, bytes)
        refresh = last_update != refresh_stamp()
        verify!(count)
        for (i, ns) in pairs(times)
            println(io, join((label, block, i, nodes, start, stop, ns, host, events,
                device, refresh), ','))
        end
        flush(io)
        println(label, " block ", block, " median ", median(times) / 1e6,
            " ms, host=", host, ", device=", device, ", refresh=", refresh)
        flush(stdout)
    end
    if get(ENV, "COORDINATED", "0") == "1"
        println("DONE ", label)
        flush(stdout)
        @assert readline() == "next"
    end
end

function frame_products(graph, names)
    outputs = map(name -> Array(graph_output(graph, name)), names)
    @assert all(x -> all(isfinite, x), outputs)
    @assert all(x -> minimum(x) >= 0 && sum(Float64, x) > 0, outputs[1:2])
    return outputs
end

function frame_trial(io, checks, label, graph, names)
    function pair!()
        reset_graph!(graph)
        return ntuple(2) do _
            step_graph!(graph)
            frame_products(graph, names)
        end
    end
    pair = pair!()
    @assert pair[1][1] != pair[2][1]
    for (i, data) in pairs(pair), (name, x) in zip(names, data)
        product!(checks, label, "$(i)_$name", x)
    end
    time_blocks!(() -> step_graph!(graph), identity, io, label, captured(graph), 16)
    for (name, x) in zip(names, frame_products(graph, names))
        product!(checks, label, "last_$name", x)
    end
    @assert pair!() == pair
end

function configured(root)
    plant = YAML.load_file(joinpath(root, "simulation", "configuration.yaml"))["plant"]
    return joinpath(root, plant["definition"]), plant
end

function sensor_trial(io, checks, label, target)
    name = label == "gpi2" ? label : "revolt-" * label
    path, plant = configured(joinpath(SIMULATIONS, name))
    model = get(plant, "graph", "production")
    system = IC.prepare_system(path; settings=plant["settings"], simulation_graph=model,
        target, execution)
    names = if label == "gpi2"
        (:photon_rate, :frame, :pupil_opd, :detector_frame, :science_relay_intensity)
    elseif label == "classic"
        (:shwfs_photon_rate, :shwfs_frame, :pupil_opd)
    else
        (:pwfs_photon_rate, :pwfs_frame, :pupil_opd)
    end
    frame_trial(io, checks, label, system.graph, names)
end

function camera_trial(io, checks, label, target)
    path, _ = configured(joinpath(SIMULATIONS, "cal2"))
    branch = replace(label, "cal2-" => "")
    graph = IC.prepare_system(path; simulation_graph=branch,
        target, execution).graph
    n = size(graph_input(graph, :pupil_amplitude), 1)
    x = ((1:n) .- (n + 1) / 2) ./ n
    amplitude = Float32.(hypot.(x, transpose(x)) .< 0.5)
    function image!(probe)
        opd = Float32[probe * (u - 0.4v) for u in x, v in x]
        AG.copyto_graph_input!(graph, :pupil_amplitude, amplitude)
        AG.copyto_graph_input!(graph, :pupil_opd, opd)
        step_graph!(graph)
        result = Array(graph_output(graph, :intensity))
        @assert all(isfinite, result) && minimum(result) >= 0 && sum(Float64, result) > 0
        return result
    end
    initial = image!(0.0)
    tilted = image!(400e-9)
    @assert tilted != initial
    product!(checks, label, "flat", initial)
    product!(checks, label, "tilt", tilted)
    time_blocks!(() -> step_graph!(graph), identity, io, label, captured(graph), 3)
    @assert Array(graph_output(graph, :intensity)) == tilted
    reset_graph!(graph)
    @assert image!(0.0) == initial
end

function exposure_trial(io, checks, label, target)
    run = clocked_plant(joinpath(SIMULATIONS, label), target, 5, :midpoint)
    plant = run.science.plant
    graphs = (values(branch_graphs(plant))...,
        (o.response.graph for o in values(plant.observations))...)
    nodes = sum(captured, graphs)
    commands = probe_commands(run.science)
    pair = check_pair!(run, commands)
    for (kind, arrays) in pairs(pair), (i, x) in enumerate(arrays)
        kind === :frames && @assert sum(Float64, x) > 0
        product!(checks, label, "$(kind)_$i", x)
    end
    reset_run!(run)
    emit, counts = count_exposures()
    time_blocks!(() -> expose!(emit, run, commands[2]),
        n -> check_matched_frames!(counts, n), io, label, nodes, 6)
    @assert check_pair!(run, commands) == pair
end

function main()
    @assert Threads.nthreads() == 1
    BACKEND == "amdgpu" && @assert AMDGPU.EAGER_GC[]
    BLAS.set_num_threads(1)
    Backends.set_fft_provider_threads!(1)
    target = on_host ? CPU : Backends.compute_device(DeviceArray(zeros(Float32, 1)))
    @show getpid() VERSION BACKEND pkgdir(AdaptiveOpticsSim)
    on_host || @show pkgversion(Accelerator) Accelerator.device()
    for label in split(ENV["CASES"], ',')
        println("Preparing ", label)
        flush(stdout)
        trial = label == "spiders" ? exposure_trial :
            startswith(label, "cal2-") ? camera_trial : sensor_trial
        open(joinpath(directory, "$label.csv"), "w") do io
            open(joinpath(directory, "$label.checks"), "w") do checks
                trial(io, checks, String(label), target)
            end
        end
        GC.gc(true)
        on_host || Accelerator.reclaim()
        println("Verified ", label)
        flush(stdout)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
