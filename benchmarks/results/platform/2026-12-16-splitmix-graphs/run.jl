# Arguments after the script name are backend, simulations checkout and output stem.
using SHA
const isolated = last(ARGS) == "isolated"
isolated && pop!(ARGS)
const stem = pop!(ARGS)
if ARGS[1] == "amdgpu"
    import AMDGPU
else
    import CUDA
end
include(joinpath(@__DIR__, "../../../cuda/instruments/clocked_exposures.jl"))
using FITSIO

function checksum(io, product, data)
    x = Array(data)
    @assert all(isfinite, x)
    println(io, join((product, eltype(x), length(x), sum(Float64, abs.(x)),
        bytes2hex(sha256(reinterpret(UInt8, vec(x))))), ','))
    flush(io)
end

function captured(graph)
    n = captured_graph_node_count(graph)
    @assert n == length(graph.nodes) > 0
    return n
end

function sample!(times, step!::F) where {F}
    for i in eachindex(times)
        start = time_ns()
        step!()
        times[i] = time_ns() - start
    end
    return nothing
end

# The driver alternates revisions. Each process sleeps on stdin between blocks.
function wait_turn(label, i)
    isolated && return
    println("READY ", label, " ", i)
    flush(stdout)
    @assert readline() == "run"
end

# Isolated Radeon control. Observe the backend timestamp outside each
# timed block, then force a refresh in a separate untimed replay.
function check_refresh!(step!::F, label) where {F}
    @assert AMDGPU.EAGER_GC[]
    stats = AMDGPU.memory_stats()
    open(stem * "-" * label * "-refresh.csv", "w") do io
        println(io, "step,expired,refreshed,host_bytes,device_bytes,device_calls")
        for i in 1:8
            expire = i == 1 || i == 5
            if expire
                Base.@atomic stats.last_updated = 0.0
            end
            before = stats.last_updated
            calls, bytes = AllocStats.alloc_count, AllocStats.alloc_bytes
            host = @allocated step!()
            refreshed = stats.last_updated != before
            device = AllocStats.alloc_bytes - bytes
            events = AllocStats.alloc_count - calls
            println(io, join((i, expire, refreshed, host, device, events), ','))
            @assert !expire || refreshed
            @assert iszero(device) && iszero(events)
            @assert refreshed || iszero(host)
        end
    end
    @assert AMDGPU.EAGER_GC[]
end

function measure!(step!::F, verify!::G, label, n, count) where {F,G}
    stats = isolated ? AMDGPU.memory_stats() : nothing
    times = zeros(Int, count)
    sample!(times, step!)
    verify!()
    open(stem * "-" * label * ".csv", "w") do io
        println(io, "block,captured_nodes,host_bytes,device_bytes,device_calls,",
            join(("ns$i" for i in eachindex(times)), ','))
        for i in 1:6
            wait_turn(label, i)
            sample!(times, step!)
            verify!()
            calls, bytes = AllocStats.alloc_count, AllocStats.alloc_bytes
            stamp = isolated ? stats.last_updated : 0.0
            host = @allocated sample!(times, step!)
            device = AllocStats.alloc_bytes - bytes
            events = AllocStats.alloc_count - calls
            isolated && println("refresh ", label, " ", i, " ", stats.last_updated != stamp)
            verify!()
            println(io, join((i, n, host, device, events, times...), ','))
            flush(io)
            println(label, " ", i, " median ms ", median(times) / 1e6, " alloc ", (host, device, events))
            flush(stdout)
        end
    end
    wait_turn(label, 7)
end

function gpi_products(graph)
    relay = AG.prepared_graph_node(graph, Val(:science_relay))
    trains = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimProperExt)
    field = Array(trains._scalar_train(relay).workspace.wavefront.field)
    images = map(k -> Array(graph_output(graph, k)),
        (:science_relay_intensity, :photon_rate, :detector_frame, :frame, :pupil_opd))
    @assert !iszero(norm(field)) && all(x -> sum(Float64, x) > 0, images[1:4])
    return (; field, science=images[1], rate=images[2], detector=images[3],
        frame=images[4], opd=images[5])
end

function gpi_pair!(graph)
    reset_graph!(graph)
    return ntuple(2) do _
        step_graph!(graph)
        gpi_products(graph)
    end
end

function gpi_run(io, graph)
    n = captured(graph)
    pair = gpi_pair!(graph)
    @assert pair[1].frame != pair[2].frame
    @assert pair == gpi_pair!(graph)
    for (i, products) in enumerate(pair), (name, x) in pairs(products)
        checksum(io, "gpi2_$(i)_$name", x)
    end
    measure!(() -> step_graph!(graph), () -> nothing, "gpi2", n, 32)
    for (name, x) in pairs(gpi_products(graph))
        checksum(io, "gpi2_last_$name", x)
    end
    @assert gpi_pair!(graph) == pair
    isolated && check_refresh!(() -> step_graph!(graph), "gpi2")
end

function spiders_run(io, run)
    plant = run.science.plant
    graphs = (values(branch_graphs(plant))...,
        (o.response.graph for o in values(plant.observations))...)
    n = sum(captured, graphs)
    commands = probe_commands(run.science)
    pair = check_pair!(run, commands)
    @assert pair == check_pair!(run, commands)
    for (name, arrays) in pairs(pair), (i, x) in enumerate(arrays)
        name === :frames && @assert sum(Float64, x) > 0
        checksum(io, "spiders_$(name)_$i", x)
    end
    reset_run!(run)
    emit, counts = count_exposures()
    measure!(() -> expose!(emit, run, commands[2]),
        () -> check_matched_frames!(counts, 8), "spiders", n, 8)
    @assert check_pair!(run, commands) == pair
    if isolated
        check_refresh!(() -> expose!(emit, run, commands[2]), "spiders")
        check_matched_frames!(counts, 8)
    end
end

@assert Threads.nthreads() == 1
BLAS.set_num_threads(1)
Backends.set_fft_provider_threads!(1)
@show VERSION pkgversion(Accelerator) pkgdir(AdaptiveOpticsSim)
target = Backends.compute_device(DeviceArray(zeros(Float32, 1)))
open(stem * "-checks.csv", "w") do io
    println(io, "product,type,length,l1,sha256")
    path = joinpath(SIMULATIONS, "gpi2/generated/simulation.yaml")
    system = IC.prepare_system(path; simulation_graph="optical-reference", target,
        execution=CapturedGraphExecution())
    gpi_run(io, system.graph)
    run = clocked_plant(joinpath(SIMULATIONS, "spiders"), target, 5, :midpoint)
    spiders_run(io, run)
end
