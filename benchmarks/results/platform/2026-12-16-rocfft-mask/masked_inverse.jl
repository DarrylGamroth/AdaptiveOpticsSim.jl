import AMDGPU
using AdaptiveOpticsSim: Backends

const mask_library = ENV["MASK_LIBRARY"]

# Matches Mask<Complex> in load_mask.cpp. The owning arrays must survive
# every replay, including those after the plan has been captured.
struct MaskData{T}
    values::Ptr{T}
    area::Csize_t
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

    # Keep both callback bindings local to this execution info. Other
    # graphs may use the same cached rocFFT plan with a different mask.
    plan = Backends._prepare_inplace_fft(Backends.plan_repeated_bfft_backend!(spectrum, (1,)))
    data = AMDGPU.ROCArray([MaskData(pointer(mask), Csize_t(length(mask)))])
    context = Ref{Ptr{Cvoid}}(pointer(data))
    AMDGPU.rocFFT.rocfft_execution_info_set_load_callback(plan.info, load, context, 0)
    AMDGPU.rocFFT.rocfft_execution_info_set_store_callback(plan.info, store, context, 0)
    return (; plan, data, mask, load, store, context)
end
