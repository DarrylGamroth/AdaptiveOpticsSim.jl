module AdaptiveOpticsSimMathDxExt

using AbstractFFTs: fft!, bfft!
using CUDA
import MathDx

# The forward and unnormalized inverse descriptors share one block tile.
# The physical mask is transposed, just like the spectrum. A block never
# crosses the end of a plane because the group size divides its side.
function masked_axis!(ops::Tuple{<:MathDx.BlockFFT{N},<:MathDx.BlockFFT},
        spectrum, mask, columns, padding) where {N}
    tile = MathDx.shared_array(first(ops))
    start = (blockIdx().x - 1) * length(tile)
    plane, base = divrem(start, N * N)
    # Gather only active columns. Restore the omitted zeros while loading
    # the shared tile, avoiding a separate padded transpose and its write.
    @inbounds for i in MathDx.lane_indices(tile)
        row, column = divrem(base + i - 1, N)
        y = column + 1 - padding
        tile[i] = 1 <= y <= size(columns, 2) ?
            columns[row + 1, y, plane + 1] : zero(eltype(tile))
    end
    fft!(tile)
    @inbounds for i in MathDx.lane_indices(tile)
        tile[i] *= mask[base + i]
    end
    MathDx.store!(spectrum, bfft!(MathDx.shared_array(last(ops))))
    return
end

struct MaskedAxis{K}
    kernel::K
    blocks::Int
end

@inline function (axis::MaskedAxis)(spectrum, mask, columns, padding)
    axis.kernel(spectrum, mask, columns, padding; blocks=axis.blocks)
end

function prepare_axis(stack, group)
    n, _, count = size(stack)
    T = eltype(stack)
    iszero(n % group) || throw(DimensionMismatch("incomplete cuFFTDx group"))
    ops = (MathDx.BlockFFT(T, n; ffts_per_block=group),
        MathDx.BlockFFT(T, n; direction=:inverse, ffts_per_block=group))
    mask = reshape(view(stack, 1:(n * n)), n, n)
    kernel = MathDx.plan_kernel(masked_axis!, ops, stack, mask, stack, 0)
    return MaskedAxis(kernel, div(n * count, group))
end

# The SM 8.6 profile found a large cost when one transform occupies a
# convolution block at least twice its length. Query only the descriptor,
# before paying for LTO. MathDx 0.1.2 exposes this via an internal helper,
# so leave other provider versions and devices on the complete search.
function _expanded_block(T, n, capability, version)
    n > 512 && !ispow2(n) || return false
    capability == v"8.6" && version == v"0.5.0" && pkgversion(MathDx) == v"0.1.2" ||
        return false
    op = MathDx.BlockFFT(T, n)
    descriptor = Base.@lock MathDx.plan_lock MathDx.generate(op, 860; traits_only=true)
    traits = descriptor.traits
    return prod(traits.threads) * traits.elements_per_thread >= 2n
end

function cache_id(stack)
    # Existing pixel integration projects can keep the older block API.
    pkgversion(MathDx) >= v"0.1.2" || return nothing
    n = size(stack, 1)
    limit = CUDA.attribute(CUDA.device(stack), CUDA.DEVICE_ATTRIBUTE_MAX_SHARED_MEMORY_PER_BLOCK)
    n <= 4096 && n * sizeof(eltype(stack)) <= limit || return nothing
    version = MathDx.library_version()
    v"0.5" <= version < v"0.6" || return nothing
    _expanded_block(eltype(stack), n, CUDA.capability(CUDA.device(stack)), version) &&
        return nothing
    # Also try grouping short transforms to populate more of a warp.
    groups = n <= 512 && n % 4 == 0 && 4n * sizeof(eltype(stack)) <= limit ? "14" : "1"
    return "dx$groups-$(pkgversion(MathDx))-$version-$(CUDA.CUDACore.compiler_version())"
end

end
