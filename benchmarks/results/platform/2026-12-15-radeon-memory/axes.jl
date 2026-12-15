using Proper, AMDGPU, Statistics

AMDGPU.allowscalar(false)

function timed_phase(wf, ctx, kind, phase_storage)
    AMDGPU.synchronize()
    before = copy(AMDGPU.alloc_stats)
    start = time_ns()
    p = Proper.prepare_propagation(wf, -0.013, ctx; kind, phase_storage)
    AMDGPU.synchronize()
    ms = (time_ns() - start) / 1e6
    device = copy(AMDGPU.alloc_stats) - before
    phase = kind === :ptp ? p.transfer : kind === :wts ? p.before : p.after
    return ms, device.alloc_bytes, phase
end

function compare_phases(n)
    wf = WaveFront(AMDGPU.ones(ComplexF32, n, n), 1.57e-6, 4.11e-5, 0.01, 1.0)
    ctx = RunContext(wf)
    storage = (:quadrant, :axes)
    for kind in (:ptp, :wts, :stw)
        table, lazy = map(s -> last(timed_phase(wf, ctx, kind, s)), storage)
        @assert lazy isa Proper.PhaseAxes && all(isequal.(table, lazy))
        times = zeros(2, 8)
        bytes = zeros(Int, 2, 8)
        for repeat in axes(times, 2), turn in 1:2
            i = mod1(repeat + turn - 1, 2)
            times[i, repeat], bytes[i, repeat], _ = timed_phase(wf, ctx, kind, storage[i])
        end
        for i in 1:2
            @assert allequal(bytes[i, :])
            println(join((n, kind, storage[i], bytes[i, 1], median(times[i, :]),
                times[i, :]...), ','))
        end
        flush(stdout)
        GC.gc(true)
        AMDGPU.reclaim()
    end
end

println("side,kind,storage,device_bytes,median_ms,", join(("ms$i" for i in 1:8), ','))
foreach(compare_phases, (1024, 3072, 4096))
@assert !any(pkg -> pkg.name in ("CUDA", "CUDACore"), keys(Base.loaded_modules))
