# Load one instrument per process. Stdin selects a retained graph or requests
# a second instance. No work is submitted by a process waiting on stdin.
import AMDGPU
using AdaptiveOpticsSim, AdaptiveOpticsSim.AlgorithmGraphs, AdaptiveOpticsSim.Backends
using AdaptiveOpticsSimPipeWireHIL, PipeWireAORTC, Proper, FITSIO
using LinearAlgebra, Statistics, SHA

const IC = PipeWireAORTC.InstrumentConfiguration
const path, stem = ARGS
BLAS.set_num_threads(1)
Backends.set_fft_provider_threads!(1)
AMDGPU.allowscalar(false)
const target = Backends.compute_device(AMDGPU.zeros(Float32, 1))

function prepare()
    system = IC.prepare_system(path; simulation_graph="optical-reference",
        target, execution=CapturedGraphExecution())
    @assert captured_graph_node_count(system.graph) == length(system.graph.nodes) == 12
    return system
end

function check!(graph)
    reset_graph!(graph)
    step_graph!(graph)
    x = Array(graph_output(graph, :frame))
    hash = bytes2hex(sha256(reinterpret(UInt8, vec(x))))
    @assert hash == first_frame
    return hash
end

function block!(times, graph)
    for i in eachindex(times)
        t = time_ns()
        step_graph!(graph)
        times[i] = time_ns() - t
    end
end

function measure!(graph, label)
    hash = check!(graph)
    times = zeros(Int, 16)
    block!(times, graph)
    stats = AMDGPU.memory_stats()
    open(stem * ".csv", "a") do io
        for i in 1:3
            previous = stats.last_updated
            bytes = AMDGPU.alloc_stats.alloc_bytes
            host = @allocated block!(times, graph)
            device = AMDGPU.alloc_stats.alloc_bytes - bytes
            updated = previous != stats.last_updated
            @assert iszero(device) && (iszero(host) || updated)
            println(io, join((label, i, host, device, updated, times...), ','))
            println(label, " ", i, " ", median(times)/1e6, " ms host=", host)
        end
    end
    @assert check!(graph) == hash
    return nothing
end

function trace!(graph, label)
    check!(graph)
    block!(zeros(Int, 12), graph)
    @assert ccall((:roctxProfilerResume, roctx), Cint, (UInt64,), 0) == 0
    try
        for _ in 1:8
            ccall((:roctxRangePushA, roctx), Cint, (Cstring,), label)
            step_graph!(graph)
            ccall((:roctxRangePop, roctx), Cint, ())
        end
    finally
        @assert ccall((:roctxProfilerPause, roctx), Cint, (UInt64,), 0) == 0
    end
    check!(graph)
end

const roctx = "librocprofiler-sdk-roctx.so"

function main()
    @assert Threads.nthreads() == 1
    println("PID ", getpid(), " ", AMDGPU.device())
    flush(stdout)
    a = prepare()
    b = nothing
    open(stem * ".csv", "w") do io
        println(io, "condition,block,host_bytes,device_bytes,refresh,", join(("ns$i" for i in 1:16), ','))
    end
    measure!(a.graph, "initial")
    while true
        println("READY")
        flush(stdout)
        eof(stdin) && break
        cmd = readline()
        cmd == "exit" && break
        if cmd == "prepare"
            @assert isnothing(b)
            b = prepare()
        else
            index, label = split(cmd)
            if index == "trace"
                trace!(a.graph, label)
            else
                @assert index in ("1", "2")
                measure!(index == "1" ? a.graph : b.graph, label)
            end
        end
    end
end

const baseline = joinpath(@__DIR__, "../2026-12-16-splitmix-graphs/isolated/amdgpu-after-checks.csv")
const first_frame = only(split(line, ',')[end] for line in readlines(baseline)
    if startswith(line, "gpi2_1_frame,"))
main()
