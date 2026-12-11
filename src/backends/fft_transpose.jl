# A forward/backward pair can leave its spectrum in (fy, fx) order while a
# caller applies a transfer or mask. The backward pass restores (x, y).
struct _TransposedFFT{A,F,B}
    spectrum::A
    forward::F
    backward::B
end

function _plan_transposed_fft(values, final_backward!::F=plan_repeated_bfft_backend!) where {F}
    ndims(values) in (2, 3) || throw(ArgumentError("expected a matrix or a stack of FFT planes"))
    nx, ny, batch... = size(values)
    spectrum = similar(values, (ny, nx, batch...))
    forward = (plan_repeated_fft_backend!(values, (1,)), plan_repeated_fft_backend!(spectrum, (1,)))
    backward = (plan_repeated_bfft_backend!(spectrum, (1,)), final_backward!(values, (1,)))
    return _TransposedFFT(spectrum, forward, backward)
end

# A backend may opt in when the paired axis plans use less FFT scratch.
_prefer_transposed_fft(values) = false

function _prepare_inplace_fft(fft::_TransposedFFT)
    return _TransposedFFT(fft.spectrum, map(_prepare_inplace_fft, fft.forward),
        map(_prepare_inplace_fft, fft.backward))
end

@kernel function transpose_fft_planes_kernel!(destination, source)
    x, y, _ = @index(Local, NTuple)
    bx, by, plane = @index(Group, NTuple)
    tile = @localmem eltype(source) (33, 32)
    source_x = (bx - 1) * 32 + x
    source_y = (by - 1) * 32 + y
    for offset in 0:8:24
        if source_x <= size(source, 1) && source_y + offset <= size(source, 2)
            @inbounds tile[x, y + offset] = source[source_x, source_y + offset, plane]
        end
    end
    @synchronize
    destination_x = (by - 1) * 32 + x
    destination_y = (bx - 1) * 32 + y
    for offset in 0:8:24
        if destination_x <= size(destination, 1) && destination_y + offset <= size(destination, 2)
            @inbounds destination[destination_x, destination_y + offset, plane] =
                tile[y + offset, x]
        end
    end
end

@inline _finish_fft_transpose!(::typeof(launch_kernel_async!), style) = nothing
@inline _finish_fft_transpose!(::typeof(launch_kernel!), style) =
    synchronize_backend!(style)

@inline function _transpose_fft_planes!(style::AcceleratorStyle, destination, source,
    launch::L) where {L}
    transpose_fft_planes_kernel!(style.backend, (32, 8, 1))(
        destination, source; ndrange=(cld(size(source, 1), 32) * 32,
            cld(size(source, 2), 32) * 8, size(source, 3)))
    _finish_fft_transpose!(launch, style)
    return destination
end

# Transform the contiguous axis, transpose, then transform the other axis.
# A matrix has one plane. A stack transforms each plane independently.
@inline function _transform_transposed!(destination, source, plans, style, launch::L,
        execute_fft!::F) where {L,F}
    execute_fft!(source, first(plans))
    _transpose_fft_planes!(style, destination, source, launch)
    execute_fft!(destination, last(plans))
    return destination
end
