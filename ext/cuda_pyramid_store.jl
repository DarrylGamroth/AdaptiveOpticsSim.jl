# Private one-axis cuFFT handle. The mask address is part of its compiled
# store callback and must stay fixed through capture and every replay.
mutable struct PyramidMaskStore
    const handle::CUDA.cuFFT.cufftHandle
    const mask::CuMatrix{ComplexF32,CUDA.DeviceMemory}
end

function _can_fuse_pyramid(stack)
    eltype(stack) === ComplexF32 || return false
    n = size(stack, 1)
    512 <= n <= 1024 && CUDA.cuFFT.largest_prime_factor(n) <= 7 || return false
    Sys.islinux() && !isnothing(_pyramid_nvrtc) || return false
    runtime = CUDA.runtime_version()
    compiler = CUDA.CUDACore.compiler_version()
    return runtime >= v"13.5" &&
        compiler.major == runtime.major && compiler.minor == runtime.minor &&
        CUDA.capability(CUDA.device(stack)) >= v"8.0"
end

# Use the compiler shipped with CUDA.jl. NVRTC emits the C++ ABI expected
# by cuFFT's link-time optimized callbacks, including on pre-Blackwell GPUs.
const _pyramid_nvrtc = isdefined(CUDA.CUDACore.CUDA_Compiler, :libnvrtc) ?
    CUDA.CUDACore.CUDA_Compiler.libnvrtc : nothing

function _pyramid_store_ir(n, capability)
    source = """
    __device__ void pyramid_store(void *data, unsigned long long offset,
                                  float2 z, void *info, void *) {
        const float2 w = ((const float2 *)info)[offset % $(n * n)];
        ((float2 *)data)[offset] = make_float2(z.x*w.x - z.y*w.y, z.x*w.y + z.y*w.x);
    }
    """
    program = Ref{Ptr{Cvoid}}()
    status = @ccall _pyramid_nvrtc.nvrtcCreateProgram(program::Ref{Ptr{Cvoid}},
        source::Cstring, "pyramid.cu"::Cstring, 0::Cint, C_NULL::Ptr{Cstring},
        C_NULL::Ptr{Cstring})::Cint
    iszero(status) || return nothing
    try
        arch = "compute_$(capability.major)$(capability.minor)"
        options = ["-dlto", "-rdc=true", "--gpu-architecture=$arch"]
        status = @ccall _pyramid_nvrtc.nvrtcCompileProgram(program[]::Ptr{Cvoid},
            length(options)::Cint, options::Ptr{Cstring})::Cint
        iszero(status) || return nothing
        bytes = Ref{Csize_t}()
        status = @ccall _pyramid_nvrtc.nvrtcGetLTOIRSize(program[]::Ptr{Cvoid},
            bytes::Ref{Csize_t})::Cint
        iszero(status) || return nothing
        ir = Vector{UInt8}(undef, bytes[])
        status = @ccall _pyramid_nvrtc.nvrtcGetLTOIR(program[]::Ptr{Cvoid},
            ir::Ptr{UInt8})::Cint
        return iszero(status) ? ir : nothing
    finally
        @ccall _pyramid_nvrtc.nvrtcDestroyProgram(program::Ref{Ptr{Cvoid}})::Cint
    end
end

function _pyramid_mask_store(stack)
    _can_fuse_pyramid(stack) || return nothing
    fft = CUDA.cuFFT
    n, _, count = size(stack)
    ir = _pyramid_store_ir(n, CUDA.capability(CUDA.device(stack)))
    isnothing(ir) && return nothing
    mask = similar(stack, n, n)
    info = Ref(reinterpret(Ptr{Cvoid}, pointer(mask)))
    handle = Ref{fft.cufftHandle}()
    fft.cufftCreate(handle)
    retained = false
    try
        fft.cufftSetAutoAllocation(handle[], false)
        fft.cufftXtSetJITCallback(handle[], "pyramid_store", ir, length(ir),
            fft.CUFFT_CB_ST_COMPLEX, info)
        work = Ref{Csize_t}()
        fft.cufftMakePlan1d(handle[], n, fft.CUFFT_C2C, n * count, work)
        iszero(work[]) || return nothing
        store = PyramidMaskStore(handle[], mask)
        CUDA.CUDACore.resource_finalizer(store) do owner
            CUDA.cuFFT.cufftDestroy(owner.handle)
        end
        retained = true
        return store
    catch err
        err isa CUDA.cuFFT.CUFFTError || rethrow()
        @warn "cuFFT mask callback unavailable, using separate multiplication" exception=err maxlog=1
        return nothing
    finally
        retained || fft.cufftDestroy(handle[])
    end
end

function _enqueue_pyramid_store!(stack, store)
    fft = CUDA.cuFFT
    GC.@preserve stack store begin
        # cuFFT receives only the stack here. Register the mask read on
        # this stream too, including after a write on another stream.
        pointer(store.mask)
        fft.cufftSetStream(store.handle, CUDA.stream())
        fft.cufftExecC2C(store.handle, stack, stack, fft.CUFFT_FORWARD)
    end
    return stack
end
