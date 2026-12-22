# Preserve the policy's batch divisor and budget. Only the FFT pair and
# the orientation of its mask are candidates for measurement.
struct TunedPyramidFFT end

function WavefrontSensors._pyramid_fft_layout(
        policy::Union{Backends.AcceleratorStyle{CUDA.CUDABackend},TransposedPyramidFFT,
            PackedForwardPyramidFFT},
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

# Only the first transform has zero columns. Restore them while transposing,
# then keep (y,x) through the native 2-D inverse. The intensity reduction
# writes (x,y) once instead of transposing every complex modulation plane.
struct PackedForwardWorkspace{A,P}
    columns::A
    second_axis::P
    padding::Int
end

function WavefrontSensors._prepare_pyramid_modulation_fft(::PackedForwardPyramidFFT,
        stack, points, width)
    return _packed_forward_plans(stack, width)
end

function _packed_forward_plans(stack, width)
    n, pad, count = size(stack)
    0 < width <= pad || throw(DimensionMismatch("invalid Pyramid pupil width"))
    columns = similar(stack, n, width, count)
    forward = Backends.plan_repeated_fft_backend!(columns, (1,))
    second = Backends.plan_repeated_fft_backend!(stack, (1,))
    backward = Backends.plan_repeated_bfft_backend!(stack, (1, 2))
    return forward, backward, PackedForwardWorkspace(columns, second, div(pad - width, 2))
end

WavefrontSensors._resize_pyramid_modulation_fft(ws::PackedForwardWorkspace, stack) =
    _packed_forward_plans(stack, size(ws.columns, 2))
WavefrontSensors._pyramid_fft_input(ws::PackedForwardWorkspace, stack) = ws.columns
WavefrontSensors._pyramid_mask_layout(::PackedForwardWorkspace, storage) = transpose(storage)
WavefrontSensors._pyramid_intensity_destination(::PackedForwardWorkspace, out) = transpose(out)
WavefrontSensors._pyramid_modulation_fft_workspace_binding(ws::PackedForwardWorkspace) = ws
WavefrontSensors._pyramid_fft_storage(ws::PackedForwardWorkspace) =
    (; layout=:packed_forward, spectrum_bytes=sizeof(ws.columns), packed_bytes=0,
        intensity_bytes=0, callbacks=:none, plans=(ws.second_axis,))

function WavefrontSensors._require_exact_pyramid_modulation_fft_target(
        ws::PackedForwardWorkspace, target)
    WavefrontSensors._require_exact_wfs_storage_target(ws.columns, target,
        :wfs_optics, "Pyramid packed forward columns")
    return nothing
end

@inline function WavefrontSensors._pyramid_intensity_input!(ws::PackedForwardWorkspace,
        batch, mask, style, launch::L, execute_fft!::F) where {L,F}
    stack = batch.field_stack
    Backends._transform_transposed!(stack, ws.columns, (batch.fft_plan, ws.second_axis),
        style, launch, execute_fft!, ws.padding)
    launch(style, WavefrontSensors.pyramid_modulation_batch_mask_kernel!,
        stack, transpose(mask), size(mask, 1), batch.batch_size; ndrange=size(mask))
    execute_fft!(stack, batch.bfft_plan)
    return stack
end
