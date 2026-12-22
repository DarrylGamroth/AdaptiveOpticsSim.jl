# Private cuFFT handle. The data address is part of its compiled
# callback and must stay fixed through capture and every replay.
mutable struct PyramidCallback{A}
    const handle::CUDA.cuFFT.cufftHandle
    const data::A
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

function _pyramid_mask_source(n)
    return """
    __device__ void pyramid_store(void *data, unsigned long long offset,
                                  float2 z, void *info, void *) {
        const float2 w = ((const float2 *)info)[offset % $(n * n)];
        ((float2 *)data)[offset] = make_float2(z.x*w.x - z.y*w.y, z.x*w.y + z.y*w.x);
    }
    """
end

function _pyramid_callback_ir(source, capability)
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
    n, _, count = size(stack)
    return _pyramid_callback(similar(stack, n, n), _pyramid_mask_source(n),
        "pyramid_store", CUDA.cuFFT.CUFFT_CB_ST_COMPLEX, Cint[n], n * count)
end

function _pyramid_callback(data, source, name, kind, dims, count)
    fft = CUDA.cuFFT
    ir = _pyramid_callback_ir(source, CUDA.capability(CUDA.device(data)))
    isnothing(ir) && return nothing
    info = Ref(reinterpret(Ptr{Cvoid}, pointer(data)))
    handle = Ref{fft.cufftHandle}()
    fft.cufftCreate(handle)
    retained = false
    try
        fft.cufftSetAutoAllocation(handle[], false)
        fft.cufftXtSetJITCallback(handle[], name, ir, length(ir), kind, info)
        work = Ref{Csize_t}()
        fft.cufftMakePlanMany(handle[], length(dims), dims, C_NULL, 1, 1, C_NULL,
            1, 1, fft.CUFFT_C2C, count, work)
        iszero(work[]) || return nothing
        store = PyramidCallback(handle[], data)
        CUDA.CUDACore.resource_finalizer(store) do owner
            CUDA.cuFFT.cufftDestroy(owner.handle)
        end
        retained = true
        return store
    catch err
        err isa CUDA.cuFFT.CUFFTError || rethrow()
        @warn "cuFFT Pyramid callback unavailable, using separate kernel" exception=err maxlog=1
        return nothing
    finally
        retained || fft.cufftDestroy(handle[])
    end
end

function _enqueue_pyramid_callback!(stack, store, direction)
    fft = CUDA.cuFFT
    GC.@preserve stack store begin
        # cuFFT receives only the stack here. Register the callback buffer on
        # this stream too, including after a write on another stream.
        pointer(store.data)
        fft.cufftSetStream(store.handle, CUDA.stream())
        fft.cufftExecC2C(store.handle, stack, stack, direction)
    end
    return stack
end

# The first axis only needs the active rows. Compute the tilt and centering
# product as cuFFT loads them, preserving the two incident-field conventions.
_prefer_pyramid_load(stack, width) =
    (size(stack, 1), width, size(stack, 3)) == (960, 240, 24) &&
    _sm86_5mib(_device_facts(stack))

function _pyramid_load(stack, width)
    _prefer_pyramid_load(stack, width) || return nothing
    n, _, count = size(stack)
    offset = div(n - width, 2)
    source = """
    __device__ float2 product(float2 a, float2 b) {
        return make_float2(a.x*b.x - a.y*b.y, a.x*b.y + a.y*b.x);
    }
    __device__ float2 pupil_load(void *, unsigned long long index, void *info, void *) {
        unsigned row = (unsigned)index % $n;
        unsigned x = row - $offset;
        if (x >= $width) return make_float2(0, 0);
        unsigned column = (unsigned)index / $n;
        unsigned y = column % $width;
        const auto p = (const unsigned long long *)info;
        unsigned point = column / $width + p[5];
        unsigned pixel = x + y*$width;
        float2 tilt = product(((const float2 *)p[1])[x + $width*point],
                              ((const float2 *)p[2])[y + $width*point]);
        float weight = ((const float *)p[3])[point];
        float2 incident = ((const float2 *)p[0])[pixel];
        float2 field;
        if (p[6]) {
            float a = __uint_as_float((unsigned)p[7]) * weight * ((const float *)p[6])[pixel];
            field = product(make_float2(a*tilt.x, a*tilt.y), incident);
        } else {
            field = product(make_float2(weight*incident.x, weight*incident.y), tilt);
        }
        return product(field, ((const float2 *)p[4])[row + y + $offset]);
    }
    """
    return _pyramid_callback(similar(stack, UInt64, 8), source, "pupil_load",
        CUDA.cuFFT.CUFFT_CB_LD_COMPLEX, Cint[n], width * count)
end

# Populate device addresses on the execution stream. Neither host pointers
# nor a host-side copy of the first modulation point can survive capture.
function _bind_pyramid_load!(table, field, x, y, weights, center, first_point,
        amplitude, scale)
    @inbounds begin
        table[1] = UInt(pointer(field))
        table[2] = UInt(pointer(x))
        table[3] = UInt(pointer(y))
        table[4] = UInt(pointer(weights))
        table[5] = UInt(pointer(center))
        table[6] = first_point - 1
        table[7] = isnothing(amplitude) ? UInt(0) : UInt(pointer(amplitude))
        table[8] = reinterpret(UInt32, scale)
    end
    return nothing
end

_pyramid_load_input(input) = nothing
_pyramid_load_input(input::CuMatrix{ComplexF32}) = (input, nothing, 1f0)
_pyramid_load_input(input::NamedTuple{(:amplitude, :phase, :scale),
    <:Tuple{CuMatrix{Float32},CuMatrix{ComplexF32},Float32}}) =
    (input.phase, input.amplitude, input.scale)

_prefer_pyramid_intensity(stack, width) =
    (size(stack, 1), width, size(stack, 3)) in ((960, 240, 24), (768, 192, 16)) &&
    _sm86_5mib(_device_facts(stack))

function _pyramid_intensity_store(stack, width)
    _prefer_pyramid_intensity(stack, width) || return nothing
    n, _, count = size(stack)
    scale = WavefrontSensors.pyramid_bfft_amplitude_scale(Float32, n)
    # Each thread owns one real intensity. Keep the point reduction ordered
    # and separate, with no atomics or aliasing of outstanding inverse reads.
    source = """
    __device__ void intensity(void *, unsigned long long offset, float2 v,
                              void *info, void *) {
        float x = v.x * $(scale)f, y = v.y * $(scale)f;
        ((float *)info)[offset] = x*x + y*y;
    }
    """
    return _pyramid_callback(similar(stack, Float32), source, "intensity",
        CUDA.cuFFT.CUFFT_CB_ST_COMPLEX, Cint[n, n], count)
end
