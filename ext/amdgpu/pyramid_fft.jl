struct PyramidIntensityStore{P,B}
    inverse::P
    planes::AMDGPU.ROCArray{Float32,3,B}
    load::Base.RefValue{Ptr{Cvoid}}
    store::Base.RefValue{Ptr{Cvoid}}
    destination::Base.RefValue{Ptr{Cvoid}}
end

# rocFFT reads the function and data pointer tables again at execution.
# The owner keeps both the host tables and their device code alive through
# capture and replay. The source arrays belong to the Pyramid workspace.
struct PyramidCallbacks{P,B}
    forward::P
    backward::P
    code::AMDGPU.HIP.HIPModule
    load_columns::Base.RefValue{Ptr{Cvoid}}
    load_mask::Base.RefValue{Ptr{Cvoid}}
    store::Base.RefValue{Ptr{Cvoid}}
    columns::Base.RefValue{Ptr{Cvoid}}
    mask::Base.RefValue{Ptr{Cvoid}}
    intensity::Union{Nothing,PyramidIntensityStore{P,B}}
end

struct ROCPyramidFFT{W,C}
    tiled::W
    callbacks::Union{Nothing,C}
end

struct PackedPyramidFFT end

# The 680M measurements used HSA_OVERRIDE_GFX_VERSION=10.3.0. The ISA
# alone also matches discrete cards. Use HIP's reported processor count.
function _device_facts(field)
    device = AMDGPU.device(field)
    props = AMDGPU.HIP.properties(device)
    return (; arch=AMDGPU.HIP.gcn_arch(device), integrated=!iszero(props.integrated),
        processors=props.multiProcessorCount, l2_bytes=props.l2CacheSize)
end

_radeon_680m(facts) = facts.arch == "gfx1030" && facts.integrated &&
    facts.processors == 6 && facts.l2_bytes == 2 * 1024^2

function WavefrontSensors._pyramid_batch_policy(
        style::Backends.AcceleratorStyle{AMDGPU.ROCBackend},
        field::AMDGPU.ROCMatrix{ComplexF32}, points, resolution)
    default = WavefrontSensors._default_pyramid_policy(style)
    # Two packed 16-plane stacks replace one native 32-plane stack.
    # Require at least half of the first-axis transforms to be dead.
    size(field) == (512, 512) && points == 96 && resolution <= 256 || return default
    _radeon_680m(_device_facts(field)) || return default
    return (; default..., limit=16, fft=PackedPyramidFFT(), reason=:padded_split)
end

function WavefrontSensors._pyramid_fft_layout(
        style::Backends.AcceleratorStyle{AMDGPU.ROCBackend},
        field::AMDGPU.ROCMatrix{ComplexF32}, count, stack_bytes)
    dims = (size(field)..., count)
    return _prefer_transposed_fft(dims, eltype(field), stack_bytes) ? PackedPyramidFFT() : style
end

WavefrontSensors._prepare_pyramid_modulation_fft(::PackedPyramidFFT, stack, points, width) =
    _prepare_roc_pyramid_fft(stack, width)

WavefrontSensors._pyramid_fft_work_bytes(plan::Union{PreparedInplaceROCFFT,
    AMDGPU.rocFFT.ROCFFTPlan}) = sizeof(plan.workarea)

function WavefrontSensors._pyramid_fft_storage(ws::ROCPyramidFFT)
    tiled = WavefrontSensors._pyramid_fft_storage(ws.tiled)
    cb = ws.callbacks
    isnothing(cb) && return tiled
    # The intensity planes alias the consumed spectrum. Only the private
    # callback plans can add storage beyond the tiled implementation.
    plans = (tiled.plans..., cb.forward, cb.backward)
    isnothing(cb.intensity) && return (; tiled..., callbacks=:mask, plans)
    return (; tiled..., callbacks=:intensity, intensity_bytes=sizeof(cb.intensity.planes),
        plans=(plans..., cb.intensity.inverse))
end

Base.include_dependency(joinpath(@__DIR__, "pyramid.hip"))
const PYRAMID_SOURCE = read(joinpath(@__DIR__, "pyramid.hip"), String)

# Large intensity-only stacks crossed over at 8 MiB on the measured APU.
_prefer_intensity_store(facts, bytes) = bytes >= 8 * 1024^2 && _radeon_680m(facts)

# Recycle the first half of the consumed complex spectrum. A separate
# private axis keeps ordinary complex inverse transforms unchanged.
function _pyramid_intensity_store(spectrum, load, store)
    fft = AMDGPU.rocFFT
    axis = _pyramid_axis(spectrum, fft.rocfft_transform_type_complex_inverse)
    planes = reshape(view(reinterpret(Float32, vec(spectrum)), 1:length(spectrum)),
        size(spectrum))
    binding = PyramidIntensityStore(axis, planes, Ref(load), Ref(store),
        Ref{Ptr{Cvoid}}(pointer(planes)))
    # rocFFT requires a paired load callback during graph capture. The
    # identity load uses the input pointer and ignores its data argument.
    fft.rocfft_execution_info_set_load_callback(axis.info,
        binding.load, binding.destination, 0)
    fft.rocfft_execution_info_set_store_callback(axis.info,
        binding.store, binding.destination, 0)
    return binding
end

function _pyramid_callbacks(
        ws::WavefrontSensors.PyramidTransposeFFTWorkspace{AMDGPU.ROCArray{ComplexF32,3,B}},
    ) where {B}
    # Limit the optimization to padded, scratch-free axes. Callback indices
    # are UInt32 and cover all planes in the stack.
    n, width, _ = size(ws.forward_input)
    width < n && length(ws.field_stack) <= typemax(UInt32) || return nothing
    isempty(ws.fft_plan.workarea) && isempty(ws.bfft_plan.workarea) || return nothing
    _hiprtc_handle() == C_NULL && return nothing
    hip = AMDGPU.HIP
    fft = AMDGPU.rocFFT
    facts = _device_facts(ws.field_stack)
    arch = facts.arch
    options = ["--offload-arch=$arch", "-DSIDE=$(n)u", "-DWIDTH=$(width)u",
        "-ffp-contract=off"]
    try
        code = _compile_hip(PYRAMID_SOURCE, options)
        functions = Ref{NTuple{5,Ptr{Cvoid}}}()
        GC.@preserve code begin
            table, bytes = hip.module_global(code, "pyramid_callbacks")
            bytes == sizeof(NTuple{5,Ptr{Cvoid}}) || error("Invalid rocFFT callback table")
            hip.hipMemcpyDtoH(functions, table, bytes)
        end
        load_pad, load_mask, store, load_value, store_intensity = functions[]
        C_NULL in functions[] && error("Missing rocFFT callback address")
        forward = _pyramid_axis(ws.field_stack, fft.rocfft_transform_type_complex_forward)
        backward = _pyramid_axis(ws.field_stack, fft.rocfft_transform_type_complex_inverse)
        intensity = _prefer_intensity_store(facts, sizeof(ws.field_stack)) ?
            _pyramid_intensity_store(ws.field_stack, load_value, store_intensity) : nothing
        bindings = PyramidCallbacks{typeof(forward),B}(forward, backward, code,
            Ref(load_pad), Ref(load_mask), Ref(store),
            Ref{Ptr{Cvoid}}(pointer(ws.forward_input)), Ref{Ptr{Cvoid}}(C_NULL), intensity)
        fft.rocfft_execution_info_set_load_callback(forward.info,
            bindings.load_columns, bindings.columns, 0)
        fft.rocfft_execution_info_set_store_callback(forward.info,
            bindings.store, bindings.columns, 0)
        fft.rocfft_execution_info_set_store_callback(backward.info,
            bindings.store, bindings.mask, 0)
        return bindings
    catch err
        # Unsupported toolchains can keep the same packed, tiled FFT.
        # Do not retry a failed execution or an invalidated capture.
        err isa Union{HIPRTCError,AMDGPU.rocFFT.ROCFFTError} || rethrow()
        @warn "Cannot prepare rocFFT callbacks, using tiled Pyramid propagation" exception=err maxlog=1
        return nothing
    end
end

function _pyramid_axis(values, direction)
    fft = AMDGPU.rocFFT
    handle, _ = fft.create_plan(direction, size(values), eltype(values), true, (1,))
    return _private_rocfft_axis(values, handle)
end

# Reuse the rocFFT pointer tables on the ordinary outer axes as well.
# Calling the raw plans allocates a host vector on every streamed FFT.
function _pyramid_axis_plans(first_axis, last_axis, workspace)
    forward = Backends._prepare_inplace_fft(first_axis)
    backward = Backends._prepare_inplace_fft(last_axis)
    return forward, backward, workspace
end

function _prepare_roc_pyramid_fft(stack::AMDGPU.ROCArray{ComplexF32,3}, width)
    first_axis, last_axis, ws = WavefrontSensors._prepare_pyramid_transpose_fft(stack, width)
    callbacks = _pyramid_callbacks(ws)
    workspace = ROCPyramidFFT{typeof(ws),typeof(callbacks)}(ws, callbacks)
    return _pyramid_axis_plans(first_axis, last_axis, workspace)
end

# Keep the original concrete workspace type even when a resize removes
# padding. An initially tiled-only workspace stays tiled on resize.
function WavefrontSensors._resize_pyramid_modulation_fft(workspace::ROCPyramidFFT{W,C},
        stack) where {W,C}
    a, b, tiled = WavefrontSensors._resize_pyramid_modulation_fft(workspace.tiled, stack)
    callbacks = C === Nothing ? nothing : _pyramid_callbacks(tiled)
    return _pyramid_axis_plans(a, b, ROCPyramidFFT{W,C}(tiled, callbacks))
end

WavefrontSensors._pyramid_mask_storage(::ROCPyramidFFT, field) = transpose(similar(field))
WavefrontSensors._pyramid_fft_input(ws::ROCPyramidFFT, stack) = ws.tiled.forward_input
WavefrontSensors._pyramid_modulation_fft_workspace_binding(ws::ROCPyramidFFT) = ws
WavefrontSensors._require_exact_pyramid_modulation_fft_target(ws::ROCPyramidFFT, target) =
    WavefrontSensors._require_exact_pyramid_modulation_fft_target(ws.tiled, target)

function Backends.execute_fft_plan!(buffer::AMDGPU.ROCArray, plan::PreparedInplaceROCFFT)
    Backends.enqueue_fft_plan!(buffer, plan)
    AMDGPU.synchronize()
    return buffer
end

function WavefrontSensors._pyramid_fft_mask_bfft!(workspace::ROCPyramidFFT, batch,
        mask, style, launch::L, execute_fft!::F) where {L,F}
    _roc_pyramid_fft!(workspace, batch, mask, style, launch, execute_fft!, nothing)
    return nothing
end

function WavefrontSensors._pyramid_intensity_input!(workspace::ROCPyramidFFT, batch,
        mask, style, launch::L, execute_fft!::F) where {L,F}
    callbacks = workspace.callbacks
    store = isnothing(callbacks) ? nothing : callbacks.intensity
    return _roc_pyramid_fft!(workspace, batch, mask, style, launch, execute_fft!, store)
end

function _roc_pyramid_fft!(workspace, batch, mask, style, launch::L, execute_fft!::F,
        store) where {L,F}
    ws, callbacks = workspace.tiled, workspace.callbacks
    if isnothing(callbacks) || !(mask isa Transpose{ComplexF32,<:AMDGPU.ROCArray})
        WavefrontSensors._pyramid_fft_mask_bfft!(ws, batch, mask, style, launch, execute_fft!)
        return batch.field_stack
    end

    size(mask) == size(ws.field_stack)[1:2] || throw(DimensionMismatch("Pyramid FFT mask"))

    # The mask is built after the FFT workspace. Bind its live storage on
    # first use, before capture. In-place changes remain visible on replay.
    GC.@preserve workspace mask begin
        address = pointer(parent(mask))
        if callbacks.mask[] != address
            callbacks.mask[] = address
            try
                AMDGPU.rocFFT.rocfft_execution_info_set_load_callback(
                    callbacks.backward.info, callbacks.load_mask, callbacks.mask, 0)
            catch
                callbacks.mask[] = C_NULL
                rethrow()
            end
        end
        execute_fft!(ws.forward_input, batch.fft_plan)
        execute_fft!(ws.field_stack, callbacks.forward)
        inverse = isnothing(store) ? batch.bfft_plan : store.inverse
        Backends._transform_transposed!(batch.field_stack, ws.field_stack,
            (callbacks.backward, inverse), style, launch, execute_fft!)
    end
    return isnothing(store) ? batch.field_stack : store.planes
end
