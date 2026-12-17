import AMDGPU
import AdaptiveOpticsSim
using AdaptiveOpticsSim: Backends

const mask_library = get(ENV, "MASK_LIBRARY", "")

# Matches Mask<Complex> in load_mask.cpp. The owning arrays must survive
# every replay, including those after the plan has been captured.
struct MaskData{T}
    values::Ptr{T}
    area::Csize_t
end

# rocFFT 1.0.36 borrows all three host tables. Even after registration,
# rocfft_execute reads their entries when building the kernel arguments.
struct CallbackFFT{P,D,A}
    plan::P
    data::D
    source::A
    load::Base.RefValue{Ptr{Cvoid}}
    store::Base.RefValue{Ptr{Cvoid}}
    context::Base.RefValue{Ptr{Cvoid}}
end

function Backends.enqueue_fft_plan!(buffer::AMDGPU.ROCArray, op::CallbackFFT)
    GC.@preserve op Backends.enqueue_fft_plan!(buffer, op.plan)
end

function masked_inverse(spectrum::AMDGPU.ROCArray{T,3},
        mask::AMDGPU.ROCArray{T,2}) where {T<:Union{ComplexF32,ComplexF64}}
    size(mask) == size(spectrum)[1:2] || throw(DimensionMismatch("spectral mask"))
    load = Ref{Ptr{Cvoid}}(C_NULL)
    store = Ref{Ptr{Cvoid}}(C_NULL)
    AMDGPU.prepare_state()
    status = @ccall mask_library.mask_callbacks(load::Ref{Ptr{Cvoid}},
        store::Ref{Ptr{Cvoid}}, sizeof(T)::Csize_t)::Cint
    iszero(status) && load[] != C_NULL && store[] != C_NULL ||
        error("HIP callback lookup failed ($status)")

    direction = AMDGPU.rocFFT.rocfft_transform_type_complex_inverse
    descriptor = MaskData(pointer(mask), Csize_t(length(mask)))
    return callback_fft(spectrum, direction, mask, descriptor, load, store)
end

function callback_fft(spectrum, direction, source, descriptor, load, store)
    # The standalone lifetime probe can be the first rocFFT user.
    AMDGPU.rocFFT.rocfft_setup_once()
    ext = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimAMDGPUExt)
    plan = ext._pyramid_axis(spectrum, direction)
    data = AMDGPU.ROCArray([descriptor])
    context = Ref{Ptr{Cvoid}}(pointer(data))
    AMDGPU.rocFFT.rocfft_execution_info_set_load_callback(plan.info, load, context, 0)
    AMDGPU.rocFFT.rocfft_execution_info_set_store_callback(plan.info, store, context, 0)
    return CallbackFFT(plan, data, source, load, store, context)
end
