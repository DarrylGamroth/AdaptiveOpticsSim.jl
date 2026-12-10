# Benchmark-only full FFT/mask/inverse pipeline. Include fft_layout_override.jl
# first, then this file, then the physical profile harness. Set
# AOS_FFT_LAYOUT=native AOS_FFT_PAIR=1. The temporary holds transposed frequency
# coordinates through the mask and first inverse transform, avoiding two of the
# four transposes in the independent forward/backward transpose experiment.
module FFTPairLayoutExperiment

using AdaptiveOpticsSim
import AdaptiveOpticsSim.Backends
import AdaptiveOpticsSim.WavefrontSensors as WFS
import CUDA
import ..FFTLayoutExperiment
import ..FFTTransposeExperiment
using LinearAlgebra: mul!, permutedims!

const ENABLED = get(ENV, "AOS_FFT_PAIR", "0") == "1"
ENABLED && FFTLayoutExperiment.LAYOUT != "native" &&
    error("AOS_FFT_PAIR=1 requires AOS_FFT_LAYOUT=native")

struct PairFFTPlan{P1,P2,P3,A}
    axis_1::P1
    transposed_axis_1::P2
    transposed_inverse_axis_1::P3
    temporary::A
end

if ENABLED
    function Backends.plan_repeated_fft_backend!(
        buffer::CUDA.CuArray{T,3}, dims::Tuple{Int,Int},
    ) where {T<:Union{ComplexF32,ComplexF64}}
        dims == (1, 2) || return Backends.plan_fft_backend!(buffer, dims)
        size(buffer, 1) == size(buffer, 2) || error("FFT pair benchmark requires square planes")
        temporary = similar(buffer)
        return PairFFTPlan(Backends.plan_fft_backend!(buffer, (1,)),
            Backends.plan_fft_backend!(temporary, (1,)),
            Backends.plan_bfft_backend!(temporary, (1,)), temporary)
    end

    function Backends.plan_repeated_bfft_backend!(
        buffer::CUDA.CuArray{T,3}, dims::Tuple{Int,Int},
    ) where {T<:Union{ComplexF32,ComplexF64}}
        return Backends.plan_bfft_backend!(buffer, dims == (1, 2) ? (1,) : dims)
    end
end

# This owner is a pipeline experiment, not a replacement FFT with an implicit
# output layout. Reject accidental use outside the explicit pair execution.
Backends.enqueue_fft_plan!(buffer, ::PairFFTPlan) =
    error("PairFFTPlan requires the complete pyramid FFT/mask/inverse pipeline")
Backends.execute_fft_plan!(buffer, ::PairFFTPlan) =
    error("PairFFTPlan requires the complete pyramid FFT/mask/inverse pipeline")

@inline function execute_pair!(batch, mask, style, launch)
    forward = batch.fft_plan
    stack = batch.field_stack
    temporary = forward.temporary
    mul!(stack, forward.axis_1, stack)
    FFTTransposeExperiment.transpose_planes!(temporary, stack)
    mul!(temporary, forward.transposed_axis_1, temporary)
    launch(style, WFS.pyramid_modulation_batch_mask_kernel!, temporary, transpose(mask),
        size(stack, 1), batch.batch_size; ndrange=size(mask))
    mul!(temporary, forward.transposed_inverse_axis_1, temporary)
    FFTTransposeExperiment.transpose_planes!(stack, temporary)
    mul!(stack, batch.bfft_plan, stack)
    return stack
end

@inline function WFS._pyramid_fft_mask_bfft!(::WFS.NoPyramidModulationFFTWorkspace,
    batch::WFS.PyramidModulationBatchWorkspace{C,P,V,Pf,Pb}, mask, style, launch, execute_fft!,
) where {C,P,V,Pf<:PairFFTPlan,Pb}
    execute_pair!(batch, mask, style, launch)
    return nothing
end

FFTLayoutExperiment.layout_name(::PairFFTPlan) = "pair"
FFTLayoutExperiment.scratch_bytes(plan::PairFFTPlan) =
    sizeof(eltype(plan.temporary)) * length(plan.temporary)

end
