# Experiment only. Replace the last batch sum and bin kernel during capture.
using KernelAbstractions

@kernel function finish_rate!(out, previous, stack, scale, first_point, factor)
    i, j = @index(Global, NTuple)
    rate = zero(eltype(out))
    # Match bin2d's pixel order and the modulation sum within each pixel.
    @inbounds for di in 1:factor, dj in 1:factor
        row, col = factor * (i - 1) + di, factor * (j - 1) + dj
        intensity = zero(eltype(out))
        for k in axes(stack, 3)
            intensity += W._pyramid_point_intensity(stack[row, col, k], scale)
        end
        prefix = first_point == 1 ? zero(eltype(out)) : previous[row, col]
        rate += prefix + intensity
    end
    @inbounds out[i, j] = rate
end

struct FinalBatch{A}
    output::A
    points::Int
    factor::Int
end

function (finish::FinalBatch)(style, kernel, args...; ndrange)
    return Backends.launch_kernel_async!(style, kernel, args...; ndrange)
end

function (finish::FinalBatch)(style, kernel::typeof(W.pyramid_modulation_batch_intensity_kernel!),
        out, planes, scale, first_point; ndrange)
    if first_point + size(planes, 3) <= finish.points
        return Backends.launch_kernel_async!(style, kernel, out, planes, scale, first_point; ndrange)
    end
    return Backends.launch_kernel_async!(style, finish_rate!, finish.output, out,
        planes, scale, first_point, finish.factor; ndrange=size(finish.output))
end

function W.enqueue_wfs_optical_products!(output::W.IntensityMap, input::W.PupilFunction,
        prepared::W.PreparedPyramidOptics{P,F,S}) where {P,F,S<:W.PyramidRateWorkspace}
    if ordinary[]
        return invoke(W.enqueue_wfs_optical_products!,
            Tuple{W.IntensityMap,W.PupilFunction,W.PreparedPyramidOptics}, output, input, prepared)
    end
    front = prepared.front_end
    factor = W.pyramid_output_sampling_factor(front, size(input.opd, 1))
    finish = FinalBatch(output.values, W.modulation_point_count(front.modulation), factor)
    W._pyramid_native_rate!(front, input, finish, Backends.enqueue_fft_plan!)
    return output
end

# FinalBatch forwards all FFT transposes to the same asynchronous stream.
Backends._finish_fft_transpose!(::FinalBatch, style) =
    Backends._finish_fft_transpose!(Backends.launch_kernel_async!, style)
