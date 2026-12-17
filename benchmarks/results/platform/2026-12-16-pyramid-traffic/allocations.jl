# Measure the same packed FFT and reduction inside and outside graph capture.
import AdaptiveOpticsSim, AMDGPU
using AdaptiveOpticsSim: Backends, WavefrontSensors

const W = WavefrontSensors
const AMD = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimAMDGPUExt)

function batches!(submit!, count)
    for _ in 1:count
        submit!()
    end
    AMDGPU.synchronize()
    return nothing
end

function measure_allocations(n)
    width, count = 97, 16
    stack = AMDGPU.zeros(ComplexF32, n, n, count)
    style = Backends.execution_style(stack)
    forward, backward, ws = AMD._prepare_roc_pyramid_fft(stack, width)
    batch = (; field_stack=stack, batch_size=count, fft_plan=forward, bfft_plan=backward)
    out = AMDGPU.zeros(Float32, n, n)
    mask = transpose(AMDGPU.ones(ComplexF32, n, n))
    function step!()
        fill!(ws.tiled.forward_input, one(ComplexF32))
        planes = W._pyramid_intensity_input!(ws, batch, mask, style,
            Backends.launch_kernel_async!, Backends.enqueue_fft_plan!)
        Backends.launch_kernel_async!(style, W.pyramid_modulation_batch_intensity_kernel!,
            out, planes, W.pyramid_bfft_amplitude_scale(Float32, n), 1; ndrange=size(out))
        return nothing
    end

    batches!(step!, 2)
    graph = AMDGPU.HIP.capture(step!)
    executable = AMDGPU.HIP.instantiate(graph)
    GC.@preserve ws batch out mask graph begin
        for submit! in (step!, () -> AMDGPU.HIP.launch(executable))
            batches!(submit!, 2)
            stats = AMDGPU.memory_stats()
            stamp = stats.last_updated
            before = AMDGPU.alloc_stats.alloc_bytes
            host = @allocated batches!(submit!, 64)
            device = AMDGPU.alloc_stats.alloc_bytes - before
            refresh = stats.last_updated != stamp
            println(n, " ", submit! === step! ? "stream" : "replay",
                " host=", host, " device=", device, " refresh=", refresh)
            @assert iszero(device) && (iszero(host) || refresh)
            @assert isapprox(sum(Float64, Array(out)), n * width * count; rtol=1e-5)
        end
    end
end

AMDGPU.allowscalar(false)
measure_allocations(128)
measure_allocations(256)
