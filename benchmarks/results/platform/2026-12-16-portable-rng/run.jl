using Statistics
using Random

const TARGET = ARGS[1]
const CHECK_CONVERSION = length(ARGS) == 3 && ARGS[3] == "conversion"
if TARGET == "amdgpu"
    import AMDGPU
    const DeviceArray = AMDGPU.ROCArray
    const STATS = AMDGPU.alloc_stats
elseif TARGET == "cuda"
    import CUDA
    const DeviceArray = CUDA.CuArray
    const STATS = CUDA.CUDACore.alloc_stats
else
    @assert TARGET == "cpu"
    const DeviceArray = Array
    const STATS = nothing
end
include("sampling.jl")

const SEED = UInt64(0xfedcba9876543210)
const ENGINES = (:splitmix, :philox, :stream_key, :pixel_key)
const OPERATIONS = CHECK_CONVERSION ? (UniformFill(), PhotonFill(1.75f0), PhotonFill(25f0)) :
    (UniformFill(), NormalFill(), PhotonFill(1.75f0),
    PhotonFill(25f0), PhotonFill(80f0))
label(::UniformFill) = "uniform"
label(::NormalFill) = "normal"
label(op::PhotonFill) = "photons_$(op.rate)"
candidates(names, op::PhotonFill) =
    CHECK_CONVERSION ? (names..., :philox, :philox64) : op.rate < 30 ? (names..., :splitmix32, :philox64) : names
candidates(names, op) = CHECK_CONVERSION ? names : (names..., :packed_splitmix, :packed_philox)
function strategy(name, seed)
    name === :scaled && return ScaledSplitMix(), seed
    name === :splitmix32 && return ShortSplitMix(), seed
    name === :philox64 && return WidePhilox(), seed
    name === :packed_splitmix && return Packed(SplitMix()), seed
    name === :packed_philox && return Packed(Philox{false}()), seed
    name === :native && return HostStream(), seed
    name === :splitmix && return SplitMix(), seed
    name === :stream_key && return Philox{false}(), AOS.splitmix64(seed)
    name === :pixel_key && return Philox{true}(), seed
    @assert name === :philox
    return Philox{false}(), seed
end

struct Replay{A,E,O,R,C,G}
    output::A
    engine::E
    op::O
    seed::UInt64
    rng::R
    context::C
    graph::G
end
function prepare(out::Vector, engine, op, seed)
    rng = engine isa HostStream ? runtime_rng(seed) : UInt64[0]
    return Replay(out, engine, op, seed, rng, nothing, nothing)
end
function prepare(out, engine, op, seed)
    target = B.compute_device(out)
    rng = B._prepare_graph_rng(target, seed)
    context = B._prepare_device_execution_context(target)
    B._synchronize_context!(context)
    graph = B._with_prepared_device_execution_context(context) do
        enqueue = () -> fill_frame!(out, engine, op, seed, rng)
        enqueue()
        B._synchronize_context!(context)
        B._capture_prepared_device_kernel_graph(enqueue, context)
    end
    return Replay(out, engine, op, seed, rng, context, graph)
end

function reset!(p)
    if isnothing(p.graph)
        if p.engine isa HostStream
            Random.seed!(p.rng, p.seed)
        else
            p.rng[1] = 0
        end
    else
        B._with_prepared_device_execution_context(p.context) do
            B._reset_graph_rng!(p.rng, p.seed)
            B._synchronize_context_blocking!(p.context)
        end
    end
    return nothing
end
@inline function replay!(p)
    if isnothing(p.graph)
        fill_frame!(p.output, p.engine, p.op, p.seed, p.rng)
    else
        B._launch_prepared_device_graph!(p.graph, p.context)
        B._synchronize_context_blocking!(p.context)
    end
    return nothing
end

function recorded_pair(p)
    reset!(p)
    replay!(p)
    first = Array(p.output)
    replay!(p)
    second = Array(p.output)
    @assert first != second
    return first, second
end

direct_groups(engine) = (64, 128)
function verify!(p)
    a, b = recorded_pair(p)
    @assert all(isfinite, a) && all(isfinite, b)
    @assert recorded_pair(p) == (a, b)
    if !isnothing(p.graph)
        reset!(p)
        B._with_prepared_device_execution_context(p.context) do
            for (group, expected) in zip(direct_groups(p.engine), (a, b))
                fill_frame!(p.output, p.engine, p.op, p.seed, p.rng, group)
                B._synchronize_context_blocking!(p.context)
                @assert Array(p.output) == expected
            end
        end
        @assert only(Array(p.rng.state.draw_sequence)) == 2
    end
    return a, b
end

include("statistics.jl")

function repeat_frames!(p, count)
    for _ in 1:count
        replay!(p)
    end
    return nothing
end
function allocations(p, count)
    bytes = isnothing(STATS) ? 0 : STATS.alloc_bytes
    calls = isnothing(STATS) ? 0 : STATS.alloc_count
    host = @allocated repeat_frames!(p, count)
    if !isnothing(STATS)
        bytes = STATS.alloc_bytes - bytes
        calls = STATS.alloc_count - calls
    end
    return host, bytes, calls
end
function measure!(times, p)
    for i in eachindex(times)
        t = time_ns()
        replay!(p)
        times[i] = time_ns() - t
    end
    return nothing
end
function run_case(io, raw, plans, width, op, names)
    rounds = 5
    frames = 21
    times = [zeros(Int, frames, rounds) for _ in plans]
    for (index, p) in pairs(plans)
        verify!(p)
        reset!(p)
        repeat_frames!(p, 12)
        measure!(view(times[index], :, 1), p)
        allocations(p, 2)
    end
    # Rotate the first measured candidate to limit systematic order effects.
    for round in 1:rounds
        for k in eachindex(names)
            index = mod1(k + round - 1, length(names))
            p = plans[index]
            repeat_frames!(p, 3)
            measure!(view(times[index], :, round), p)
        end
    end
    for (index, p) in pairs(plans)
        host, device, calls = allocations(p, 64)
        id = (TARGET, width, label(op), names[index])
        t = times[index]
        println(io, join((id..., median(t)/1000, quantile(vec(t), 0.95)/1000,
            maximum(t)/1000, host, device, calls), ','))
        for r in axes(t,2)
            println(raw, join((id..., r, t[:,r]...), ','))
        end
        flush(io)
        flush(raw)
        @assert iszero(host) && iszero(device) && iszero(calls)
    end
    println("verified ", width, " ", label(op))
    flush(stdout)
end

function main(directory)
    @show VERSION pkgversion(Random123) Threads.nthreads() Sys.CPU_NAME TARGET
    if TARGET == "cuda"
        B.disable_scalar_backend!(B.CUDABackendTag)
        @show pkgversion(CUDA) CUDA.device()
    elseif TARGET == "amdgpu"
        B.disable_scalar_backend!(B.AMDGPUBackendTag)
        @show pkgversion(AMDGPU) AMDGPU.device()
    end
    names = CHECK_CONVERSION ? (:splitmix, :splitmix32, :scaled) :
        TARGET == "cpu" ? (ENGINES..., :native) : ENGINES
    validate(directory, names)
    open(joinpath(directory, TARGET * "-timing.csv"), "w") do io
        open(joinpath(directory, TARGET * "-raw.csv"), "w") do raw
            println(io, "backend,width,operation,engine,median_us,p95_us,max_us,host_bytes,device_bytes,device_calls")
            println(raw, "backend,width,operation,engine,round,", join(("ns$i" for i in 1:21), ','))
            for width in (128, 352), op in OPERATIONS
                engines = candidates(names, op)
                plans = map(engines) do name
                    engine, seed = strategy(name, SEED)
                    prepare(DeviceArray{Float32}(undef, width^2), engine, op, seed)
                end
                run_case(io, raw, plans, width, op, engines)
            end
        end
    end
end
import Random123
if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS[2])
end
