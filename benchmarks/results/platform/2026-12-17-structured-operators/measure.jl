using AdaptiveOpticsSim, LinearAlgebra, Statistics
using KernelAbstractions: @kernel, @index, get_backend
import AdaptiveOpticsSim.Backends as B

const device, results, simulations = ARGS
if device == "cu"
    import CUDA
    CUDA.allowscalar(false)
    const Storage = CUDA.CuArray
    const stats = CUDA.CUDACore.alloc_stats
elseif device == "amd"
    import AMDGPU
    AMDGPU.allowscalar(false)
    const Storage = AMDGPU.ROCArray
    const stats = AMDGPU.alloc_stats
else
    @assert device == "cpu"
    const Storage = Array
end
BLAS.set_num_threads(1)
B.set_fft_provider_threads!(1)
function prepare_run(f::F, context) where {F}
    device == "cpu" && return f, 0
    f()
    B._synchronize_context_blocking!(context)
    native = B._capture_prepared_device_graph(f, context)
    count = Ref{Csize_t}(0)
    if device == "cu"
        CUDA.CUDACore.cuGraphGetNodes(native.graph, C_NULL, count)
    else
        AMDGPU.HIP.hipGraphGetNodes(native.graph, C_NULL, count)
    end
    function replay!()
        GC.@preserve f begin
            B._launch_prepared_device_graph!(native, context)
            B._synchronize_context_blocking!(context)
        end
        return nothing
    end
    return replay!, Int(count[])
end

calls() = device == "cpu" ? 0 : stats.alloc_count
stamp() = device == "amd" ? AMDGPU.memory_stats().last_updated : 0

function block!(io, run!::F, times, tag, index) where {F}
    mark, before = stamp(), calls()
    host = @allocated for k in eachindex(times)
        start = time_ns()
        run!()
        times[k] = time_ns() - start
    end
    events, refresh = calls() - before, stamp() != mark
    println(io, join((tag..., index, host, events, refresh, join(times, ' ')), ','))
    flush(io)
    @assert events == 0
end

function compare(io, label, runs, count)
    times = zeros(Int, count)
    for (name, (run!, nodes)) in pairs(runs)
        @assert device == "cpu" || nodes > 0
        block!(devnull, run!, times, (label, name, nodes), 0)
    end
    for block in 1:6
        order = isodd(block) ? keys(runs) : reverse(keys(runs))
        for name in order
            run!, nodes = runs[name]
            block!(io, run!, times, (label, name, nodes), block)
        end
    end
    println("Measured ", label)
    flush(stdout)
end

function experiment(f, name)
    context = B._prepare_device_execution_context(Storage(zeros(Float32, 1)))
    B._with_prepared_device_execution_context(context) do
        open(joinpath(results, "$name-$device.csv"), "w") do io
            println(io, "case,method,nodes,block,host_bytes,device_calls,refresh,ns")
            f(io, context)
        end
    end
end
