# Fresh process only. Instrument captured graph waits without changing the
# application or the completion policy used for the latency comparison.
import AdaptiveOpticsSim
include("../qualify.jl")
const DeviceContext = Base.get_extension(AdaptiveOpticsSim,
    :AdaptiveOpticsSimCUDAExt).CUDAPreparedDeviceExecutionContext

mutable struct WaitCounts
    policy::Symbol
    calls::Int
    polls::Int
    yields::Int
    ns::UInt64
end
const COUNTS = WaitCounts(:cooperative, 0, 0, 0, 0)

function AlgorithmGraphs._synchronize_graph!(
        ::AlgorithmGraphs._PreparedCapturedGraphExecution, context::DeviceContext)
    stream = context.stream
    s = COUNTS
    start = time_ns()
    if s.policy === :blocking
        CUDA.synchronize(stream; blocking=true)
    else
        limit = s.policy === :bounded ? 16 : 1
        n = 0
        while !CUDA.isdone(stream)
            n += 1
            GC.safepoint()
            if n % limit == 0
                yield()
                s.yields += 1
            end
        end
        s.polls += n + 1
        CUDA.synchronize(stream; blocking=false)
    end
    s.calls += 1
    s.ns += time_ns() - start
    return nothing
end

function compare_waits(folder)
    ispath(folder) && error("supply an unused results directory")
    mkpath(folder)
    reference = prepare_case(:device, 29)
    trajectory!(reference)
    expected = snapshot(reference)
    sim = prepare_case(:event, 29)
    trajectory!(sim)
    policies = (:cooperative, :bounded, :blocking)
    for i in 0:200
        i % 10 == 0 && begin_pool!()
        for policy in (isodd(i) ? policies : reverse(policies))
            reset_simulation!(sim)
            fence!()
            s = COUNTS
            s.policy = policy
            s.calls = s.polls = s.yields = 0
            s.ns = 0
            _, timing = timed_trajectory!(sim, expected, true)
            @assert s.calls == 59 && peak_used() <= 8 * 1024^3
            record!(joinpath(folder, "waits.csv"), (; policy, trial=i,
                s.calls, s.polls, s.yields, wait_ns=s.ns, timing...))
        end
    end
end

compare_waits(ARGS[2])
