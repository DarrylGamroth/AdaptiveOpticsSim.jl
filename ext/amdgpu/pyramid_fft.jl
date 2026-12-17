# rocFFT reads the function and data pointer tables again at execution.
# The owner keeps both the host tables and their device code alive through
# capture and replay. The source arrays belong to the Pyramid workspace.
struct PyramidCallbacks{P}
    forward::P
    backward::P
    code::AMDGPU.HIP.HIPModule
    load_columns::Base.RefValue{Ptr{Cvoid}}
    load_mask::Base.RefValue{Ptr{Cvoid}}
    store::Base.RefValue{Ptr{Cvoid}}
    columns::Base.RefValue{Ptr{Cvoid}}
    mask::Base.RefValue{Ptr{Cvoid}}
end

struct ROCPyramidFFT{W,C}
    tiled::W
    callbacks::Union{Nothing,C}
end

Base.include_dependency(joinpath(@__DIR__, "pyramid.hip"))
const PYRAMID_SOURCE = read(joinpath(@__DIR__, "pyramid.hip"), String)

function _pyramid_callbacks(ws)
    # Limit the optimization to padded, scratch-free axes. Callback indices
    # are UInt32 and cover all planes in the stack.
    n, width, _ = size(ws.forward_input)
    width < n && length(ws.field_stack) <= typemax(UInt32) || return nothing
    isempty(ws.fft_plan.workarea) && isempty(ws.bfft_plan.workarea) || return nothing
    _hiprtc_handle() == C_NULL && return nothing
    hip = AMDGPU.HIP
    fft = AMDGPU.rocFFT
    arch = hip.gcn_arch(AMDGPU.device())
    options = ["--offload-arch=$arch", "-DSIDE=$(n)u", "-DWIDTH=$(width)u",
        "-ffp-contract=off"]
    try
        code = _compile_hip(PYRAMID_SOURCE, options)
        functions = Ref{NTuple{3,Ptr{Cvoid}}}()
        GC.@preserve code begin
            table, bytes = hip.module_global(code, "pyramid_callbacks")
            bytes == sizeof(NTuple{3,Ptr{Cvoid}}) || error("Invalid rocFFT callback table")
            hip.hipMemcpyDtoH(functions, table, bytes)
        end
        load_pad, load_mask, store = functions[]
        C_NULL in functions[] && error("Missing rocFFT callback address")
        forward = _pyramid_axis(ws.field_stack, fft.rocfft_transform_type_complex_forward)
        backward = _pyramid_axis(ws.field_stack, fft.rocfft_transform_type_complex_inverse)
        bindings = PyramidCallbacks(forward, backward, code,
            Ref(load_pad), Ref(load_mask), Ref(store),
            Ref{Ptr{Cvoid}}(pointer(ws.forward_input)), Ref{Ptr{Cvoid}}(C_NULL))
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

function _prepare_roc_pyramid_fft(stack::AMDGPU.ROCArray{ComplexF32,3}, width)
    first_axis, last_axis, ws = WavefrontSensors._prepare_pyramid_transpose_fft(stack, width)
    callbacks = _pyramid_callbacks(ws)
    workspace = ROCPyramidFFT{typeof(ws),typeof(callbacks)}(ws, callbacks)
    return first_axis, last_axis, workspace
end

# Keep the original concrete workspace type even when a resize removes
# padding. An initially tiled-only workspace stays tiled on resize.
function WavefrontSensors._resize_pyramid_modulation_fft(workspace::ROCPyramidFFT{W,C},
        stack) where {W,C}
    a, b, tiled = WavefrontSensors._resize_pyramid_modulation_fft(workspace.tiled, stack)
    callbacks = C === Nothing ? nothing : _pyramid_callbacks(tiled)
    return a, b, ROCPyramidFFT{W,C}(tiled, callbacks)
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
    ws, callbacks = workspace.tiled, workspace.callbacks
    if isnothing(callbacks) || !(mask isa Transpose{ComplexF32,<:AMDGPU.ROCArray})
        return WavefrontSensors._pyramid_fft_mask_bfft!(ws, batch, mask, style,
            launch, execute_fft!)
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
        Backends._transform_transposed!(batch.field_stack, ws.field_stack,
            (callbacks.backward, batch.bfft_plan), style, launch, execute_fft!)
    end
    return nothing
end
