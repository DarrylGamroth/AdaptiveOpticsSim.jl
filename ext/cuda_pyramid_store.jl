# Private cuFFT handle. The data address is part of its compiled
# callback and must stay fixed through capture and every replay.
mutable struct PyramidCallback{A}
    const handle::CUDA.cuFFT.cufftHandle
    const data::A
    const workarea::SensorWorkarea
end

function _can_fuse_pyramid(stack)
    eltype(stack) <: Union{ComplexF32,ComplexF64} || return false
    n = size(stack, 1)
    # PlanMany uses Cint counts and the load callback indexes one packed stack.
    n > 1 && n == size(stack, 2) && length(stack) <= typemax(Cint) || return false
    CUDA.cuFFT.largest_prime_factor(n) <= 7 || return false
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

# Keep the generated ABI, arithmetic and transform type in lockstep.
function _pyramid_precision(::Type{ComplexF32})
    return (; transform=CUDA.cuFFT.CUFFT_C2C, load=CUDA.cuFFT.CUFFT_CB_LD_COMPLEX,
        store=CUDA.cuFFT.CUFFT_CB_ST_COMPLEX, suffix="f", header="""
        using Real = float;
        using Pair = float2;
        __device__ Real scale_from_bits(unsigned long long x) { return __uint_as_float(x); }
        """)
end

function _pyramid_precision(::Type{ComplexF64})
    return (; transform=CUDA.cuFFT.CUFFT_Z2Z, load=CUDA.cuFFT.CUFFT_CB_LD_COMPLEX_DOUBLE,
        store=CUDA.cuFFT.CUFFT_CB_ST_COMPLEX_DOUBLE, suffix="", header="""
        using Real = double;
        using Pair = double2;
        __device__ Real scale_from_bits(unsigned long long x) { return __longlong_as_double(x); }
        """)
end

function _pyramid_mask_source(n)
    return """
    __device__ void pyramid_store(void *data, unsigned long long offset,
                                  Pair z, void *info, void *) {
        const Pair w = ((const Pair *)info)[offset % $(n * n)];
        ((Pair *)data)[offset] = Pair{z.x*w.x - z.y*w.y, z.x*w.y + z.y*w.x};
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

function _pyramid_mask_store(stack, plan)
    _can_fuse_pyramid(stack) || return nothing
    n, _, count = size(stack)
    spec = _pyramid_precision(eltype(stack))
    return _pyramid_callback(plan, spec, similar(stack, n, n), _pyramid_mask_source(n),
        "pyramid_store", spec.store, Cint[n], n * count)
end

function _pyramid_callback(plan, spec, data, source, name, kind, dims, count; pupil=nothing)
    fft = CUDA.cuFFT
    ir = _pyramid_callback_ir(spec.header * source, CUDA.capability(CUDA.device(data)))
    isnothing(ir) && return nothing
    load_ir = if !isnothing(pupil)
        header = replace(spec.header, "__device__" => "static __device__")
        code = _pyramid_callback_ir(header * pupil.source, CUDA.capability(CUDA.device(data)))
        isnothing(code) && return nothing
        code
    end
    info = Ref(reinterpret(Ptr{Cvoid}, pointer(data)))
    handle = Ref{fft.cufftHandle}()
    fft.cufftCreate(handle)
    retained = false
    try
        fft.cufftSetAutoAllocation(handle[], false)
        if !isnothing(pupil)
            load_info = Ref(reinterpret(Ptr{Cvoid}, pointer(pupil.data)))
            fft.cufftXtSetJITCallback(handle[], "pupil_load", load_ir, length(load_ir),
                spec.load, load_info)
        end
        fft.cufftXtSetJITCallback(handle[], name, ir, length(ir), kind, info)
        work = Ref{Csize_t}()
        fft.cufftMakePlanMany(handle[], length(dims), dims, C_NULL, 1, 1, C_NULL,
            1, 1, spec.transform, count, work)
        # Only one of the two plans executes per transform. Reuse the
        # prepared buffer if it also covers the linked plan's requirement.
        area = plan.workarea
        work[] <= (isnothing(area) ? 0 : sizeof(area)) || return nothing
        store = PyramidCallback(handle[], data, area)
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
        if !isnothing(store.workarea)
            fft.cufftSetWorkArea(store.handle, store.workarea)
        end
        fft.cufftXtExec(store.handle, stack, stack, direction)
    end
    return stack
end

# Match the native two-dimensional transform and synthesize only the
# zero padding. Unsigned underflow rejects the low edges on both axes.
function _compact_pupil_source(n, width)
    offset = div(n - width, 2)
    return """
    __device__ Pair pupil_load(void *, unsigned long long index, void *info, void *) {
        unsigned x = (unsigned)index % $n - $offset;
        unsigned y = (unsigned)index / $n % $n - $offset;
        if (x >= $width || y >= $width) return Pair{0, 0};
        unsigned k = (unsigned)index / $(n * n);
        return ((const Pair *)info)[x + $width * (y + $width * k)];
    }
    """
end

# The first axis only needs the active rows. Compute the tilt and centering
# product as cuFFT loads them, preserving the two incident-field conventions.
function _pyramid_load(stack, width, plan)
    n, _, count = size(stack)
    offset = div(n - width, 2)
    source = """
    __device__ Pair product(Pair a, Pair b) {
        return Pair{a.x*b.x - a.y*b.y, a.x*b.y + a.y*b.x};
    }
    __device__ Pair pupil_load(void *, unsigned long long index, void *info, void *) {
        unsigned row = (unsigned)index % $n;
        unsigned x = row - $offset;
        if (x >= $width) return Pair{0, 0};
        unsigned column = (unsigned)index / $n;
        unsigned y = column % $width;
        const auto p = (const unsigned long long *)info;
        unsigned long long point = column / $width + p[5];
        unsigned pixel = x + y*$width;
        Pair tilt = product(((const Pair *)p[1])[x + $width*point],
                              ((const Pair *)p[2])[y + $width*point]);
        Real weight = ((const Real *)p[3])[point];
        Pair incident = ((const Pair *)p[0])[pixel];
        Pair field;
        if (p[6]) {
            Real a = scale_from_bits(p[7]) * weight * ((const Real *)p[6])[pixel];
            field = product(Pair{a*tilt.x, a*tilt.y}, incident);
        } else {
            field = product(Pair{weight*incident.x, weight*incident.y}, tilt);
        }
        return product(field, ((const Pair *)p[4])[row + y + $offset]);
    }
    """
    spec = _pyramid_precision(eltype(stack))
    return _pyramid_callback(plan, spec, similar(stack, UInt64, 8), source,
        "pupil_load", spec.load, Cint[n], width * count)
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
        table[8] = _pyramid_scale_bits(scale)
    end
    return nothing
end

_pyramid_scale_bits(scale::Float32) = UInt64(reinterpret(UInt32, scale))
_pyramid_scale_bits(scale::Float64) = reinterpret(UInt64, scale)

_pyramid_load_input(input, T) = nothing
_pyramid_load_input(input::CuMatrix{Complex{T}}, ::Type{T}) where {T} =
    (input, nothing, one(T))
_pyramid_load_input(input::NamedTuple{(:amplitude, :phase, :scale),
    <:Tuple{CuMatrix{T},CuMatrix{Complex{T}},T}}, ::Type{T}) where {T} =
    (input.phase, input.amplitude, input.scale)

function _pyramid_intensity_store(stack, plan; consumed_spectrum=nothing)
    n, _, count = size(stack)
    T = real(eltype(stack))
    spec = _pyramid_precision(eltype(stack))
    scale = string(WavefrontSensors.pyramid_bfft_amplitude_scale(T, n), spec.suffix)
    # Each thread owns one real intensity. Keep the point reduction ordered
    # and separate, with no atomics or aliasing of outstanding inverse reads.
    source = """
    __device__ void intensity(void *, unsigned long long offset, Pair v,
                              void *info, void *) {
        Real x = v.x * $scale, y = v.y * $scale;
        ((Real *)info)[offset] = x*x + y*y;
    }
    """
    # In the split inverse, the return transpose has already consumed the
    # entire spectrum on this stream. Keep the current inverse input separate.
    single_axis = !isnothing(consumed_spectrum)
    planes = single_axis ?
        reshape(view(reinterpret(T, vec(consumed_spectrum)), 1:length(stack)), size(stack)) :
        similar(stack, T)
    return _pyramid_callback(plan, spec, planes, source, "intensity",
        spec.store, single_axis ? Cint[n] : Cint[n, n], single_axis ? n * count : count)
end
