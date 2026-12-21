using LinearAlgebra, Statistics, FFTW, Test
BLAS.set_num_threads(1)
FFTW.set_num_threads(1)

# Linux replay processes are launched on a contiguous set of physical CPUs.
# Only inspect affinity. Never expand a cpuset to satisfy a requested budget.
function core_limit()
    allowed = match(r"Cpus_allowed_list:\s*([0-9,-]+)", read("/proc/thread-self/status", String))[1]
    cpus = Int[]
    for item in split(allowed, ',')
        ends = parse.(Int, split(item, '-'))
        append!(cpus, first(ends):last(ends))
    end
    function physical(cpu)
        root = "/sys/devices/system/cpu/cpu$cpu/topology"
        return (readchomp(joinpath(root, "physical_package_id")), readchomp(joinpath(root, "core_id")))
    end
    return length(unique(physical.(cpus))), allowed
end

const cores, affinity = core_limit()
const budget = min(cores, Threads.nthreads(:default))
@assert ENV["JULIA_KA_CPU_THREADS"] == "1"
@assert BLAS.get_num_threads() == FFTW.get_num_threads() == 1
println(stderr, "affinity=$affinity budget=$budget Julia=$VERSION pools=",
    (Threads.nthreads(:default), Threads.nthreads(:interactive)), " GC=", Threads.ngcthreads(),
    " load=", readchomp("/proc/loadavg"))

function lanes!(work, jobs, limit=1)
    1 <= limit <= budget || throw(ArgumentError("worker limit outside CPU budget"))
    width = min(jobs, limit)
    if width <= 1
        for j in 1:jobs
            work(1, j)
        end
    else
        @sync for lane in 1:width
            Threads.@spawn :default for j in lane:width:jobs
                work(lane, j)
            end
        end
    end
    return nothing
end

cpu_seconds() = ccall(:clock, Clong, ()) / 1e6
const header = "case,cores,lanes,fft,completed,samples,setup_s,retained_B,peak_RSS_B,min_ms,median_ms,max_ms,cpu_ms,alloc_B,gc_ms,per_s"
function measure(f, io, name, width, fft, completed, setup, retained; trials=7)
    f()
    cpu_seconds()
    times = map(1:trials) do _
        before = cpu_seconds()
        sample = @timed f()
        cpu = cpu_seconds() - before
        (sample.time * 1000, cpu * 1000, sample.bytes, sample.gctime * 1000)
    end
    wall = first.(times)
    println(io, join((name, cores, width, fft, completed, trials, setup, retained,
        Sys.maxrss(), minimum(wall), median(wall), maximum(wall),
        (median(getindex.(times, i)) for i in 2:4)..., 1000completed / median(wall)), ','))
    flush(io)
end

function check_lanes()
    @test_throws ArgumentError lanes!(identity, 1, budget+1)
    @test_throws ArgumentError lanes!(identity, 1, 0)
    slots = zeros(Int, budget)
    @test_throws Exception lanes!(budget, budget) do i, j
        try
            j == 1 && error("trial failure")
        finally
            slots[i] = j
        end
    end
    @test slots == 1:budget
    lanes!((i, j) -> slots[i] = -j, budget, budget)
    @test slots == -(1:budget)
end
