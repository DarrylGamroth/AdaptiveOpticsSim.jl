# Preserve the policy's batch divisor and budget. Only the FFT pair and
# the orientation of its mask are candidates for measurement.
struct TunedPyramidFFT end

function WavefrontSensors._pyramid_fft_layout(
        policy::Union{Backends.AcceleratorStyle{CUDA.CUDABackend},TransposedPyramidFFT},
        field::CuMatrix{T,CUDA.DeviceMemory}, count, stack_bytes) where
        {T<:Union{ComplexF32,ComplexF64}}
    return isnothing(_tune_ffts[]) ? policy : TunedPyramidFFT()
end

function _pyramid_pair(stack, axes)
    return axes ? WavefrontSensors._prepare_pyramid_transpose_fft(stack) :
        WavefrontSensors._prepare_pyramid_native_fft(stack)
end

function _pyramid_trial!(stack, input, mask, pair, events)
    forward, backward, workspace = pair
    batch = (; field_stack=stack, fft_plan=forward, bfft_plan=backward,
        batch_size=size(stack, 3))
    copyto!(stack, input)
    CUDA.record(first(events))
    WavefrontSensors._pyramid_fft_mask_bfft!(workspace, batch, mask,
        Backends.execution_style(stack), Backends.launch_kernel_async!,
        Backends.enqueue_fft_plan!)
    CUDA.record(last(events))
    CUDA.synchronize(last(events))
    return CUDA.elapsed(events...)
end

function _tune_pyramid(stack)
    # The batch constructor just allocated this private stack. No incident
    # light, pupil, mask or accumulated detector product is bound to it yet.
    native = _pyramid_pair(stack, false)
    transposed = _pyramid_pair(stack, true)
    input = _trial_input!(similar(stack))
    mask = _trial_input!(similar(stack, size(stack, 1), size(stack, 2)))
    events = (CUDA.CuEvent(), CUDA.CuEvent())
    trial!(pair) = _pyramid_trial!(stack, input, mask, pair, events)
    trial!(native)
    reference = copy(stack)
    trial!(transposed)
    isapprox(stack, reference; rtol=eltype(stack) === ComplexF32 ? 3e-5 : 2e-12) ||
        error("CUDA Pyramid modulation strategies disagree")
    axes = _choose_fft!(trial!, native, transposed)
    return axes ? transposed : native, axes
end

function WavefrontSensors._prepare_pyramid_modulation_fft(::TunedPyramidFFT,
        stack, points, resolution)
    option = _tune_ffts[]
    option === true && return first(_tune_pyramid(stack))
    return _cached_layout(axes -> _pyramid_pair(stack, axes), () -> _tune_pyramid(stack),
        option, _fft_key(stack, "pyramid-mask-pair-v1"))
end
