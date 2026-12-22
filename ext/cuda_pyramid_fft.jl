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

function _pyramid_key(stack, points, width)
    if width < size(stack, 2) && _can_fuse_pyramid(stack)
        return _fft_key(stack, "pyramid-store-v3-$width-$points")
    end
    kind = width < size(stack, 2) ? "padded" : "full"
    return _fft_key(stack, "pyramid-$kind-v2-$width-$points")
end

function _pyramid_pair(stack, width, axes::Bool)
    return axes ? WavefrontSensors._prepare_pyramid_transpose_fft(stack) :
        WavefrontSensors._prepare_pyramid_native_fft(stack)
end
_pyramid_pair(stack, width, policy::PackedForwardPyramidFFT) =
    _packed_forward_plans(stack, width, policy.fuse_mask)

# Packing changes both the input extent and the reduction orientation.
# Time the complete batch with the same kernels used in propagation.
function _pyramid_trial!(trial, candidate)
    (; stack, input, phases, weights, phasor, out, events) = trial
    (; pair, mask) = candidate
    forward, backward, workspace = pair
    n, _, count = size(stack)
    width = size(input, 1)
    batch = (; field_stack=stack, fft_plan=forward, bfft_plan=backward, batch_size=count)
    style = Backends.execution_style(stack)
    target = WavefrontSensors._pyramid_fft_input(workspace, stack)
    destination = WavefrontSensors._pyramid_intensity_destination(workspace, out)
    scale = WavefrontSensors.pyramid_bfft_amplitude_scale(eltype(out), n)
    CUDA.record(first(events))
    Backends.launch_kernel_async!(style, WavefrontSensors.pyramid_modulation_batch_kernel!,
        target, input, phases, weights, phasor, div(n - width, 2), width, 1;
        ndrange=size(target))
    planes = WavefrontSensors._pyramid_intensity_input!(workspace, batch, mask, style,
        Backends.launch_kernel_async!, Backends.enqueue_fft_plan!)
    Backends.launch_kernel_async!(style,
        WavefrontSensors.pyramid_modulation_batch_intensity_kernel!,
        destination, planes, scale, 1; ndrange=size(out))
    CUDA.record(last(events))
    CUDA.synchronize(last(events))
    return CUDA.elapsed(events...)
end

function _tune_pyramid(stack, width)
    n, _, count = size(stack)
    T = real(eltype(stack))
    input = _trial_input!(similar(stack, width, width))
    phases = ntuple(_ -> _trial_input!(similar(stack, width, count)), 2)
    weights = CUDA.ones(T, count)
    phasor = Optics._CenteringPhasor(Optics._fraunhofer_centering_phases(input, n))
    out = similar(stack, T, n, n)
    mask = _trial_input!(similar(stack, n, n))
    events = (CUDA.CuEvent(), CUDA.CuEvent())
    trial = (; stack, input, phases, weights, phasor, out, events)
    run!(candidate) = _pyramid_trial!(trial, candidate)
    best = (; pair=_pyramid_pair(stack, width, false), mask)
    run!(best)
    reference = copy(out)
    choice = false
    layouts = _FFTLayout[true]
    if width < n
        push!(layouts, PackedForwardPyramidFFT())
        _can_fuse_pyramid(stack) && push!(layouts, PackedForwardPyramidFFT(true))
    end
    for layout in layouts
        pair = _pyramid_pair(stack, width, layout)
        candidate = (; pair, mask=_trial_pyramid_mask!(last(pair), mask))
        run!(candidate)
        isapprox(out, reference; rtol=T === Float32 ? 3e-5 : 2e-12) ||
            error("CUDA Pyramid modulation strategies disagree")
        if _choose_fft!(run!, best, candidate)
            best, choice = candidate, layout
        end
    end
    return best.pair, choice
end

function WavefrontSensors._prepare_pyramid_modulation_fft(::TunedPyramidFFT,
        stack, points, resolution)
    option = _tune_ffts[]
    option === true && return first(_tune_pyramid(stack, resolution))
    return _cached_layout(layout -> _pyramid_pair(stack, resolution, layout),
        () -> _tune_pyramid(stack, resolution), option, _pyramid_key(stack, points, resolution))
end

# Only the first transform has zero columns. Restore them while transposing,
# then keep (y,x) through the native 2-D inverse. The intensity reduction
# writes (x,y) once instead of transposing every complex modulation plane.
struct PackedForwardWorkspace{A,P}
    columns::A
    second_axis::P
    padding::Int
    store::Union{Nothing,PyramidMaskStore}
end

_trial_pyramid_mask!(workspace, mask) = mask
function _trial_pyramid_mask!(ws::PackedForwardWorkspace, mask)
    target = isnothing(ws.store) ? similar(mask) : ws.store.mask
    permutedims!(target, mask, (2, 1))
    return transpose(target)
end

function WavefrontSensors._prepare_pyramid_modulation_fft(policy::PackedForwardPyramidFFT,
        stack, points, width)
    return _packed_forward_plans(stack, width, policy.fuse_mask)
end

function _packed_forward_plans(stack, width, fuse=false)
    n, pad, count = size(stack)
    0 < width <= pad || throw(DimensionMismatch("invalid Pyramid pupil width"))
    columns = similar(stack, n, width, count)
    forward = Backends.plan_repeated_fft_backend!(columns, (1,))
    second = Backends.plan_repeated_fft_backend!(stack, (1,))
    backward = Backends.plan_repeated_bfft_backend!(stack, (1, 2))
    store = fuse ? _pyramid_mask_store(stack) : nothing
    return forward, backward, PackedForwardWorkspace(columns, second, div(pad - width, 2), store)
end

WavefrontSensors._resize_pyramid_modulation_fft(ws::PackedForwardWorkspace, stack) =
    _packed_forward_plans(stack, size(ws.columns, 2), !isnothing(ws.store))
WavefrontSensors._pyramid_fft_input(ws::PackedForwardWorkspace, stack) = ws.columns
WavefrontSensors._pyramid_mask_layout(ws::PackedForwardWorkspace, storage) =
    transpose(isnothing(ws.store) ? storage : ws.store.mask)
WavefrontSensors._pyramid_intensity_destination(::PackedForwardWorkspace, out) = transpose(out)
WavefrontSensors._pyramid_modulation_fft_workspace_binding(ws::PackedForwardWorkspace) = ws
WavefrontSensors._pyramid_fft_storage(ws::PackedForwardWorkspace) =
    (; layout=:packed_forward, spectrum_bytes=sizeof(ws.columns), packed_bytes=0,
        intensity_bytes=0, callbacks=isnothing(ws.store) ? :none : :mask, plans=(ws.second_axis,))

function WavefrontSensors._require_exact_pyramid_modulation_fft_target(
        ws::PackedForwardWorkspace, target)
    WavefrontSensors._require_exact_wfs_storage_target(ws.columns, target,
        :wfs_optics, "Pyramid packed forward columns")
    if !isnothing(ws.store)
        WavefrontSensors._require_exact_wfs_storage_target(ws.store.mask, target,
            :wfs_optics, "Pyramid cuFFT mask")
    end
    return nothing
end

@inline function WavefrontSensors._pyramid_intensity_input!(ws::PackedForwardWorkspace,
        batch, mask, style, launch::L, execute_fft!::F) where {L,F}
    stack = batch.field_stack
    execute_fft!(ws.columns, batch.fft_plan)
    Backends._transpose_fft_planes!(style, stack, ws.columns, launch, ws.padding)
    store = ws.store
    if !isnothing(store) && transpose(mask) === store.mask
        _enqueue_pyramid_store!(stack, store)
    else
        execute_fft!(stack, ws.second_axis)
        launch(style, WavefrontSensors.pyramid_modulation_batch_mask_kernel!,
            stack, transpose(mask), size(mask, 1), batch.batch_size; ndrange=size(mask))
    end
    execute_fft!(stack, batch.bfft_plan)
    return stack
end
