using Statistics, LinearAlgebra
import AdaptiveOpticsSim as AOS

const on_cuda = first(ARGS) == "cuda"
if on_cuda
    import CUDA
    CUDA.functional() || error("CUDA required")
    CUDA.allowscalar(false)
    @eval device_bytes(f) = CUDA.@allocated f()
    println("CUDA ", pkgversion(CUDA), " ", CUDA.name(CUDA.device()), " ", CUDA.runtime_version())
else
    first(ARGS) == "cpu" || error("select cpu or cuda")
    device_bytes(f) = 0
end
const storage = on_cuda ? CUDA.CuArray : Array
const selector = on_cuda ? AOS.Backends.CUDABackend() : AOS.Backends.CPUBackend()
const blocking_wait = get(ENV, "AOS_BLOCKING_WAIT", "0") == "1"
sync_device() = on_cuda ? CUDA.synchronize(; blocking=blocking_wait) : nothing
BLAS.set_num_threads(1)
AOS.Backends.set_fft_provider_threads!(1)
@assert Threads.nthreads() == 1
println("Julia ", VERSION, " AOS ", pkgversion(AOS), " ", Sys.CPU_NAME)

array_bytes(a::AbstractArray) = sizeof(a)
array_bytes(t::Union{Tuple,NamedTuple}) = sum(array_bytes, t; init=0)

function samples(f, count)
    f()
    sync_device()
    host = @allocated f()
    sync_device()
    gpu = device_bytes(f)
    sync_device()
    events = on_cuda ? (CUDA.CuEvent(), CUDA.CuEvent()) : nothing
    wall = zeros(count)
    stream = zeros(count)
    wait = zeros(count)
    for i in eachindex(wall)
        on_cuda && CUDA.record(events[1])
        start = time_ns()
        f()
        submitted = time_ns()
        on_cuda && CUDA.record(events[2])
        sync_device()
        stop = time_ns()
        wall[i] = (stop - start) / 1000
        if on_cuda
            stream[i] = 1e6 * CUDA.elapsed(events...)
            wait[i] = (stop - submitted) / 1000
        end
    end
    return (host, gpu, minimum(wall), median(wall), quantile(wall, 0.99),
        maximum(wall), median(stream), median(wait))
end
const sample_names = "host_B,device_B,min_us,median_us,p99_us,max_us,stream_us,final_wait_us"
