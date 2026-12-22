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
        return _fft_key(stack, "pyramid-store-v4-$width-$points")
    end
    kind = width < size(stack, 2) ? "padded" : "full"
    return _fft_key(stack, "pyramid-$kind-v2-$width-$points")
end

function _pyramid_pair(stack, width, axes::Bool)
    return axes ? WavefrontSensors._prepare_pyramid_transpose_fft(stack) :
        WavefrontSensors._prepare_pyramid_native_fft(stack)
end
_pyramid_pair(stack, width, policy::PackedForwardPyramidFFT) =
    _packed_forward_plans(stack, width, policy)

# Packing changes both the input extent and the reduction orientation.
# Time the complete batch with the same kernels used in propagation.
function _pyramid_trial!(trial, candidate)
    (; stack, input, phases, weights, phasor, out, events) = trial
    (; pair, mask) = candidate
    forward, backward, workspace = pair
    n, _, count = size(stack)
    width = size(input, 1)
    batch = (; field_stack=stack, fft_plan=forward, bfft_plan=backward, batch_size=count,
        operating_weights=weights)
    style = Backends.execution_style(stack)
    destination = WavefrontSensors._pyramid_intensity_destination(workspace, out)
    scale = WavefrontSensors.pyramid_bfft_amplitude_scale(eltype(out), n)
    CUDA.record(first(events))
    args = (; input, phases, phasor, offset=div(n - width, 2), resolution=width, first_point=1)
    planes = WavefrontSensors._pyramid_modulated_planes!(workspace, batch, args, mask,
        style, Backends.launch_kernel_async!, Backends.enqueue_fft_plan!)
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
        append!(layouts, _packed_layouts(_pyramid_key(stack, count, width)))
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
struct PackedForwardWorkspace{T,M,P}
    columns::CuArray{Complex{T},3,M}
    second_axis::P
    padding::Int
    store::Union{Nothing,PyramidCallback{CuMatrix{Complex{T},CUDA.DeviceMemory}}}
    intensity::Union{Nothing,PyramidCallback{CuArray{T,3,CUDA.DeviceMemory}}}
    load::Union{Nothing,PyramidCallback{CuVector{UInt64,CUDA.DeviceMemory}}}
end

_trial_pyramid_mask!(workspace, mask) = mask
function _trial_pyramid_mask!(ws::PackedForwardWorkspace, mask)
    target = isnothing(ws.store) ? similar(mask) : ws.store.data
    permutedims!(target, mask, (2, 1))
    return transpose(target)
end

function WavefrontSensors._prepare_pyramid_modulation_fft(policy::PackedForwardPyramidFFT,
        stack, points, width)
    return _packed_forward_plans(stack, width, policy)
end

_pyramid_plan(plan) = _sensor_plan(Backends._prepare_inplace_fft(plan))
WavefrontSensors._pyramid_fft_work_bytes(plan::PreparedInplaceCuFFT) =
    isnothing(plan.workarea) ? 0 : sizeof(plan.workarea)

function _packed_forward_plans(stack, width, policy=PackedColumns)
    n, pad, count = size(stack)
    0 < width <= pad || throw(DimensionMismatch("invalid Pyramid pupil width"))
    columns = similar(stack, n, width, count)
    forward = _pyramid_plan(Backends.plan_repeated_fft_backend!(columns, (1,)))
    second = _pyramid_plan(Backends.plan_repeated_fft_backend!(stack, (1,)))
    backward = _pyramid_plan(Backends.plan_repeated_bfft_backend!(stack, (1, 2)))
    store = policy == PackedColumns ? nothing : _pyramid_mask_store(stack, second)
    intensity = !isnothing(store) && policy in (FusedMaskIntensity, FusedMaskEndpoints) ?
        _pyramid_intensity_store(stack, backward) : nothing
    load = !isnothing(store) && policy in (FusedMaskLoad, FusedMaskEndpoints) ?
        _pyramid_load(stack, width, forward) : nothing
    return forward, backward,
        PackedForwardWorkspace(columns, second, div(pad - width, 2), store, intensity, load)
end

function WavefrontSensors._resize_pyramid_modulation_fft(ws::PackedForwardWorkspace, stack)
    # Resizing preserves the packed family. Endpoint choices belong to
    # the measured shape and are selected again on fresh preparation.
    policy = isnothing(ws.store) ? PackedColumns : FusedMask
    return _packed_forward_plans(stack, size(ws.columns, 2), policy)
end
WavefrontSensors._pyramid_fft_input(ws::PackedForwardWorkspace, stack) = ws.columns
WavefrontSensors._pyramid_mask_layout(ws::PackedForwardWorkspace, storage) =
    transpose(isnothing(ws.store) ? storage : ws.store.data)
WavefrontSensors._pyramid_intensity_destination(::PackedForwardWorkspace, out) = transpose(out)
WavefrontSensors._pyramid_modulation_fft_workspace_binding(ws::PackedForwardWorkspace) = ws
WavefrontSensors._pyramid_fft_storage(ws::PackedForwardWorkspace) =
    (; layout=:packed_forward, spectrum_bytes=sizeof(ws.columns), packed_bytes=0,
        intensity_bytes=0, callback_bytes=(isnothing(ws.load) ? 0 : sizeof(ws.load.data)) +
            (isnothing(ws.intensity) ? 0 : sizeof(ws.intensity.data)),
        callbacks=isnothing(ws.store) ? :none : isnothing(ws.intensity) ?
            (isnothing(ws.load) ? :mask : :load_mask) :
            (isnothing(ws.load) ? :mask_intensity : :load_mask_intensity),
        plans=(ws.second_axis,))

function WavefrontSensors._require_exact_pyramid_modulation_fft_target(
        ws::PackedForwardWorkspace, target)
    WavefrontSensors._require_exact_wfs_storage_target(ws.columns, target,
        :wfs_optics, "Pyramid packed forward columns")
    if !isnothing(ws.intensity)
        WavefrontSensors._require_exact_wfs_storage_target(ws.intensity.data, target,
            :wfs_optics, "Pyramid cuFFT intensity planes")
    end
    if !isnothing(ws.load)
        WavefrontSensors._require_exact_wfs_storage_target(ws.load.data, target,
            :wfs_optics, "Pyramid cuFFT load bindings")
    end
    if !isnothing(ws.store)
        WavefrontSensors._require_exact_wfs_storage_target(ws.store.data, target,
            :wfs_optics, "Pyramid cuFFT mask")
    end
    return nothing
end

@inline function WavefrontSensors._pyramid_intensity_input!(ws::PackedForwardWorkspace,
        batch, mask, style, launch::L, execute_fft!::F) where {L,F}
    execute_fft!(ws.columns, batch.fft_plan)
    return _packed_after_forward!(ws, batch, mask, style, launch, execute_fft!)
end

@inline function _packed_after_forward!(ws, batch, mask, style,
        launch::L, execute_fft!::F) where {L,F}
    stack = batch.field_stack
    Backends._transpose_fft_planes!(style, stack, ws.columns, launch, ws.padding)
    store = ws.store
    if !isnothing(store) && transpose(mask) === store.data
        _enqueue_pyramid_callback!(stack, store, CUDA.cuFFT.CUFFT_FORWARD)
    else
        execute_fft!(stack, ws.second_axis)
        launch(style, WavefrontSensors.pyramid_modulation_batch_mask_kernel!,
            stack, transpose(mask), size(mask, 1), batch.batch_size; ndrange=size(mask))
    end
    inverse = ws.intensity
    if !isnothing(inverse)
        _enqueue_pyramid_callback!(stack, inverse, CUDA.cuFFT.CUFFT_INVERSE)
        return inverse.data
    end
    execute_fft!(stack, batch.bfft_plan)
    return stack
end

@inline function WavefrontSensors._pyramid_modulated_planes!(ws::PackedForwardWorkspace,
        batch, args, mask, style, launch::L, execute_fft!::F) where {L,F}
    load = ws.load
    T = eltype(ws.columns)
    input = _pyramid_load_input(args.input, real(T))
    if isnothing(load) || isnothing(input) ||
            !(args.phases isa Tuple{CuMatrix{T},CuMatrix{T}})
        return WavefrontSensors._pyramid_separate_modulation!(ws, batch, args, mask,
            style, launch, execute_fft!)
    end
    field, amplitude, scale = input
    GC.@preserve args batch begin
        CUDA.@cuda threads=1 blocks=1 _bind_pyramid_load!(load.data, field,
            args.phases[1], args.phases[2], batch.operating_weights, args.phasor.phases,
            args.first_point, amplitude, scale)
        _enqueue_pyramid_callback!(ws.columns, load, CUDA.cuFFT.CUFFT_FORWARD)
    end
    return _packed_after_forward!(ws, batch, mask, style, launch, execute_fft!)
end
