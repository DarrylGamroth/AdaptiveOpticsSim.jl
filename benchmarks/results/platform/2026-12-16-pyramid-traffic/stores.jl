function stores(n)
    code = AMD._compile_hip(read(joinpath(@__DIR__, "store.hip"), String),
        ["--offload-arch=$(HIP.gcn_arch(AMDGPU.device()))", "-DSIDE=$(n)u", "-ffp-contract=off"])
    table = Ref{NTuple{3,Ptr{Cvoid}}}()
    GC.@preserve code begin
        address, bytes = HIP.module_global(code, "stores")
        @assert bytes == sizeof(NTuple{3,Ptr{Cvoid}})
        HIP.hipMemcpyDtoH(table, address, bytes)
    end
    return (; code, transpose=Ref(table[][1]), load=Ref(table[][2]), intensity=Ref(table[][3]))
end

function inverse_axis(stack, load, source, store, dest)
    axis = AMD._pyramid_axis(stack, fftlib.rocfft_transform_type_complex_inverse)
    fftlib.rocfft_execution_info_set_load_callback(axis.info, load, source, 0)
    fftlib.rocfft_execution_info_set_store_callback(axis.info, store, dest, 0)
    return axis
end

@kernel function sum_planes!(out, planes, first_point)
    i = @index(Global, Linear)
    s = zero(eltype(out))
    @inbounds for k in axes(planes, 2)
        s += planes[i, k]
    end
    @inbounds out[i] = first_point == 1 ? s : out[i] + s
end
