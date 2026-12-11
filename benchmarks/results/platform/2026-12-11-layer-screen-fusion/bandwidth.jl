# Run with the AMDGPU benchmark environment. No optics or RNG state is modified.
import AMDGPU
using KernelAbstractions
using Statistics: median

# Each pass reads and writes one ComplexF32 value per thread. The in-place
# passes vary arithmetic depth while keeping the same logical byte count.
@inline function transform(z, a, b, ::Val{N}) where {N}
    x, y = reim(z)
    for _ in 1:N
        x = fma(a, x, b)
        y = fma(a, y, -b)
    end
    return complex(x, y)
end

@kernel function stream_pass!(dest, source, a, b, depth)
    i = @index(Global, Linear)
    @inbounds dest[i] = transform(source[i], a, b, depth)
end

function measure!(dest, source, depth, repeats)
    pass! = stream_pass!(get_backend(dest), 256)
    a, b = 0.99999f0, 0.00003f0
    return AMDGPU.@elapsed begin
        for _ in 1:repeats
            pass!(dest, source, a, b, depth; ndrange=length(dest))
        end
    end
end

function run_grid(n, planes, repeats)
    count = n^2 * planes
    initial = ComplexF32(0.125, -0.25)
    source = AMDGPU.ROCArray(fill(initial, count))
    dest = similar(source)
    depths = (0, 1, 16, 64, 256)
    times = zeros(7, length(depths))
    src(k) = k == 0 ? source : dest
    for k in depths
        measure!(dest, src(k), Val(k), 4)
    end
    for sample in axes(times, 1)
        order = isodd(sample) ? eachindex(depths) : reverse(eachindex(depths))
        for col in order
            k = depths[col]
            fill!(dest, k == 0 ? ComplexF32(NaN) : initial)
            times[sample, col] = measure!(dest, src(k), Val(k), repeats) / repeats
            expected = initial
            for _ in 1:repeats
                expected = transform(expected, 0.99999f0, 0.00003f0, Val(k))
            end
            @assert only(Array(view(dest, count:count))) == expected
        end
    end
    for (col, k) in enumerate(depths)
        seconds = median(times[:, col])
        println(join((n, planes, repeats, k, k == 0 ? "copy" : "in_place",
            1e3 * seconds, 2 * sizeof(dest) / seconds / 1e9), ','))
    end
end

AMDGPU.allowscalar(false)
println("side,planes,passes_per_sample,fma_per_component,mode,median_ms,logical_GB_s")
run_grid(960, 1, 48)
run_grid(2400, 1, 12)
run_grid(960, 24, 4)
