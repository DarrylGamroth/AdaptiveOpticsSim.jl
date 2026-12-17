# Allocation diagnostic for the production capture, with no fusion override.
using Profile

# Keep the experiment's reporting and result storage out of the sampled region.
function repeat_steps!(reports, times, graph)
    for i in axes(reports, 2)
        host, device, _ = measure!(times, graph)
        reports[1, i] = host
        reports[2, i] = device
    end
end

function trace_replay(graph)
    reports = zeros(Int, 2, 10)
    times = zeros(Int, 2000)
    repeat_steps!(reports, zeros(Int, 3), graph)
    GC.gc(true)
    after_gc = measure!(times, graph)
    Profile.Allocs.clear()
    Profile.Allocs.start(sample_rate=1)
    repeat_steps!(reports, times, graph)
    Profile.Allocs.stop()
    data = Profile.Allocs.fetch().allocs
    @show after_gc reports length(data)
    for a in Iterators.take(Iterators.reverse(data), 15)
        frames = (string(f.func, " at ", basename(string(f.file)), ":", f.line)
            for f in Iterators.take(a.stacktrace, 18))
        println(a.type, " ", a.size, " ", join(frames, " → "))
    end
    # Julia's allocation counter includes the periodic CUDA cleanup task.
    # Accept only its timer registration. Any other allocation fails the check.
    @assert after_gc[2] == 0 && all(iszero, reports[2, :])
    for a in data
        @assert any(f -> f.func === :drain_retired_periodically, a.stacktrace)
        @assert any(f -> f.func === :preserve_handle, a.stacktrace)
    end
end

opd = Storage(zeros(Float32, 256, 256))
graph = build(opd, 96)
verify!(graph, opd, 512, 96, false)
trace_replay(graph)
verify!(graph, opd, 512, 96, false)
