# Optional one-axis experiment in a separate project with MathDx 0.1.2,
# CUDACore 6.6, AbstractFFTs and cuFFT. No simulator dependency.
using AbstractFFTs, CUDACore, LinearAlgebra, MathDx, Random, Statistics
import cuFFT

CUDACore.allowscalar(false)
BLAS.set_num_threads(1)

function masked_pair!(ops, out, input, mask)
    x = MathDx.load!(MathDx.shared_array(first(ops)), input)
    fft!(x)
    base = (blockIdx().x - 1) * length(x)
    @inbounds for i in MathDx.lane_indices(x)
        x[i] *= mask[(base + i - 1) % length(mask) + 1]
    end
    MathDx.store!(out, bfft!(MathDx.shared_array(last(ops))))
    return
end

function record_pair(f)
    f()
    CUDACore.synchronize()
    graph = CUDACore.capture(f)
    return (; f, graph, exec=CUDACore.instantiate(graph))
end

function sample!(owner)
    CUDACore.launch(owner.exec)
    CUDACore.synchronize()
end

function compare_pair(T, n, count, lanes)
    rng = Xoshiro(441)
    input = CuArray(randn(rng, T, n, n, count))
    mask = CuArray(randn(rng, T, n, n))
    out = similar(input)
    forward = plan_fft(input, (1,))
    backward = plan_bfft!(out, (1,))
    native = record_pair() do
        mul!(out, forward, input)
        out .*= mask
        mul!(out, backward, out)
    end
    sample!(native)
    expected = Array(out)
    ops = (MathDx.BlockFFT(T, n; ffts_per_block=lanes),
        MathDx.BlockFFT(T, n; direction=:inverse, ffts_per_block=lanes))
    kernel = MathDx.plan_kernel(masked_pair!, ops, out, input, mask)
    fused = record_pair(() -> kernel(out, input, mask; blocks=div(n * count, lanes)))
    fill!(out, T(NaN))
    sample!(fused)
    err = norm(Array(out) - expected) / norm(expected)
    @assert err < (T === ComplexF32 ? 3e-5 : 2e-12)
    times = zeros(2, 101)
    owners = (native, fused)
    for i in -10:101, j in (isodd(i) ? (1, 2) : (2, 1))
        duration = @elapsed sample!(owners[j])
        i > 0 && (times[j, i] = duration * 1e6)
    end
    resources = ()
    if "--profile" in ARGS
        traits = MathDx.traits(kernel)
        stage = first(traits.stages)
        k = kernel.code.kernel
        threads = prod(traits.threads)
        blocks = CUDACore.active_blocks(k.fun, threads; shmem=traits.shmem)
        resources = (threads, stage.elements_per_thread, stage.storage_size, traits.shmem,
            CUDACore.registers(k), CUDACore.memory(k).local, blocks)
        if haskey(ENV, "MATHDX_CUBIN_DIR")
            write(joinpath(ENV["MATHDX_CUBIN_DIR"], "$T-$n-$lanes.cubin"), kernel.code.image)
        end
    end
    println(join((T, n, count, lanes, median.(eachrow(times))..., err, resources...), ','))
    flush(stdout)
end

header = "type,side,batch,ffts_per_block,cufft_us,mathdx_us,relative_error"
if "--profile" in ARGS
    println(header, ",threads,elements,storage,shared_bytes,registers,local_bytes,blocks_per_sm")
    for T in (ComplexF32, ComplexF64), n in (960, 1024, 1152, 1000, 480, 512, 576, 768, 2048)
        compare_pair(T, n, 4, 1)
    end
else
    println(header)
    for T in (ComplexF32, ComplexF64)
        for (n, count, lanes) in ((256, 8, 1), (256, 8, 4), (960, 4, 1), (1152, 4, 1))
            compare_pair(T, n, count, lanes)
        end
    end
    compare_pair(ComplexF32, 1024, 24, 1)
    compare_pair(ComplexF32, 2048, 2, 1)
end
