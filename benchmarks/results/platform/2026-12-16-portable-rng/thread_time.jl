# Supplemental Linux CPU measurements on the shared host.
include("run.jl")
@assert Sys.islinux() && Sys.WORD_SIZE == 64 && TARGET == "cpu"

function thread_ns()
    stamp = Ref{NTuple{2,Clong}}()
    # Linux CLOCK_THREAD_CPUTIME_ID
    rc = ccall(:clock_gettime, Cint, (Cint, Ref{NTuple{2,Clong}}), 3, stamp)
    iszero(rc) || error("clock_gettime failed")
    s, ns = stamp[]
    return s * 1_000_000_000 + ns
end

function thread_samples!(wall, cpu, p)
    for i in eachindex(wall)
        t = time_ns()
        start = thread_ns()
        replay!(p)
        cpu[i] = thread_ns() - start
        wall[i] = time_ns() - t
    end
end

function thread_case(io, op)
    names = candidates((ENGINES..., :native), op)
    if op isa PhotonFill && op.rate < 30
        names = (names..., :scaled)
    end
    plans = map(names) do name
        engine, seed = strategy(name, SEED)
        prepare(Vector{Float32}(undef, 352^2), engine, op, seed)
    end
    wall, cpu = zeros(Int, 5), zeros(Int, 5)
    for p in plans
        verify!(p)
        thread_samples!(wall, cpu, p)
        @assert allocations(p, 3) == (0, 0, 0)
        reset!(p)
    end
    for round in 1:5, i in eachindex(names)
        idx = mod1(i + round - 1, length(names))
        thread_samples!(wall, cpu, plans[idx])
        for j in eachindex(cpu)
            println(io, join((label(op), names[idx], round, j, wall[j], cpu[j]), ','))
        end
    end
    flush(io)
end
open(joinpath(ARGS[2], "thread-time.csv"), "w") do io
    println(io, "operation,engine,round,frame,wall_ns,thread_ns")
    for op in OPERATIONS
        thread_case(io, op)
    end
end
