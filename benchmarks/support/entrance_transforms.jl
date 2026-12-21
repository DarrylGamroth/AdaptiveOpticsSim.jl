# A supported pupil can be packed into an n × p strip. The first FFT
# leaves the omitted columns identically zero. Expand before axis two.
@kernel function place_kernel!(out, input, row_offset, col_offset)
    i, j = @index(Global, NTuple)
    @inbounds out[i + row_offset, j + col_offset] = input[i, j]
end

function center!(out, input)
    fill!(out, zero(eltype(out)))
    offsets = fld.(size(out), 2) .- fld.(size(input), 2)
    place_kernel!(get_backend(out), (32, 8))(out, input, offsets...; ndrange=size(input))
    return nothing
end

function center!(out::Matrix, input)
    fill!(out, zero(eltype(out)))
    rows, cols = fld.(size(out), 2) .- fld.(size(input), 2)
    @inbounds for j in axes(input, 2), i in axes(input, 1)
        out[i + rows, j + cols] = input[i, j]
    end
    return nothing
end

function transpose_centered!(out, input)
    offset = fld(size(out, 1), 2) - fld(size(input, 2), 2)
    B._transpose_fft_planes!(B.execution_style(out), out, input,
        B.launch_kernel_async!, offset == 0 ? nothing : offset)
end

function transpose_centered!(out::Matrix, input)
    offset = fld(size(out, 1), 2) - fld(size(input, 2), 2)
    offset == 0 || fill!(out, zero(eltype(out)))
    # Bound the working set of the strided stores.
    @inbounds for start in 1:16:size(input, 1), j in axes(input, 2)
        for i in start:min(start + 15, size(input, 1))
            out[j + offset, i] = input[i, j]
        end
    end
end

function prepare_split(context, field, input, first_axis, transfer; measured=false)
    plan_forward = measured ? B.plan_repeated_fft_backend! : B.plan_fft_backend!
    plan_backward = measured ? B.plan_repeated_bfft_backend! : B.plan_bfft_backend!
    spectrum = similar(field)
    forward = B._prepare_inplace_fft(plan_forward(first_axis, (1,)))
    second = B._prepare_inplace_fft(plan_forward(spectrum, (1,)))
    backward = B._prepare_inplace_fft(plan_backward(spectrum, (1,)))
    final = B._prepare_inplace_fft(measured ?
        (one(real(eltype(field))) / length(field)) * plan_backward(field, (1,)) :
        O._fresnel_backward_axis!(field, (1,)))
    return prepare_run(context) do
        center!(first_axis, input)
        B.enqueue_fft_plan!(first_axis, forward)
        transpose_centered!(spectrum, first_axis)
        B.enqueue_fft_plan!(spectrum, second)
        isnothing(transfer) ||
            O._complex_hadamard_async!(B.execution_style(spectrum), spectrum, transpose(transfer))
        B.enqueue_fft_plan!(spectrum, backward)
        transpose_centered!(field, spectrum)
        B.enqueue_fft_plan!(field, final)
    end
end

function prepare_strided(context, field, input, strip, transfer, inverse; measured=false)
    plan_forward = measured ? B.plan_repeated_fft_backend! : B.plan_fft_backend!
    first = B._prepare_inplace_fft(plan_forward(strip, (1,)))
    second = B._prepare_inplace_fft(plan_forward(field, (2,)))
    return prepare_run(context) do
        center!(strip, input)
        B.enqueue_fft_plan!(strip, first)
        center!(field, strip)
        B.enqueue_fft_plan!(field, second)
        isnothing(transfer) ||
            O._complex_hadamard_async!(B.execution_style(field), field, transfer)
        B.enqueue_fft_plan!(field, inverse)
    end
end

function prepare_native(context, field, input, transfer, fft)
    return prepare_run(context) do
        center!(field, input)
        if isnothing(transfer)
            B.enqueue_fft_plan!(field, fft.forward)
            B.enqueue_fft_plan!(field, fft.inverse)
        else
            O._enqueue_fresnel!(field, transfer, fft)
        end
    end
end
