module AdaptiveOpticsSimCUDAExt

import AdaptiveOpticsSim
import AdaptiveOpticsSim: AlgorithmGraphs, Backends, Calibration, Detectors, WavefrontSensors, Optics
import AbstractFFTs
using CUDA
using KernelAbstractions: @kernel, @index
using LinearAlgebra

Backends.gpu_backend_loaded(::Type{Backends.CUDABackendTag}) = true
Backends.gpu_backend_array_type(::Type{Backends.CUDABackendTag}) = CUDA.CuArray
Backends.gpu_backend_name(::Type{Backends.CUDABackendTag}) = :cuda
Backends.gpu_backend_name(::Type{<:CUDA.CuArray}) = :cuda
Backends.array_backend_selector(::Type{<:CUDA.CuArray}) = Backends.CUDABackend()
Backends.disable_scalar_backend!(::Type{Backends.CUDABackendTag}) = CUDA.allowscalar(false)
Backends.backend_rand(::Type{Backends.CUDABackendTag}, ::Type{T}, dims::Vararg{Int}) where {T} = CUDA.rand(T, dims...)
Backends.backend_randn(::Type{Backends.CUDABackendTag}, ::Type{T}, dims::Vararg{Int}) where {T} = CUDA.randn(T, dims...)
Backends.backend_zeros(::Type{Backends.CUDABackendTag}, ::Type{T}, dims::Vararg{Int}) where {T} = CUDA.zeros(T, dims...)
Backends.backend_fill(::Type{Backends.CUDABackendTag}, value, dims::Vararg{Int}) = CUDA.fill(value, dims...)
Backends.compute_device_identifier(array::CUDA.CuArray) =
    CUDA.deviceid(CUDA.device(array))

# Query the field's device at preparation. The active task may use another
# device or math mode, so neither belongs in a process-wide cache.
function _device_facts(field)
    device = CUDA.device(field)
    return (; capability=CUDA.capability(device),
        l2_bytes=CUDA.attribute(device, CUDA.DEVICE_ATTRIBUTE_L2_CACHE_SIZE))
end

_sm86_5mib(facts) = facts.capability == v"8.6" && facts.l2_bytes == 5 * 1024^2

function Optics._optical_train_cache(
    ::Backends.AcceleratorComputeDevice{Backends.CUDABackend},
    field::CUDA.CuMatrix{ComplexF32},
)
    side = size(field, 1)
    side in (480, 1024, 3072, 4096) || return nothing
    size(field, 2) == side && CUDA.math_mode() == CUDA.DEFAULT_MATH || return nothing
    _sm86_5mib(_device_facts(field)) || return nothing
    # Phase storage and mask caching are independent. Use separable
    # phases at 1024 while keeping surfaces in the existing FFT joins.
    return (; phases=side == 480 ? Val(:planes) : Val(:axes), masks=side <= 1024)
end

# The cooperative load was measured for this exact sampling and GPU family.
# Resolve the strategy before capture. Other sizes keep the general kernel.
function WavefrontSensors._pyramid_rate_binning(native::CUDA.CuMatrix{Float32},
        out::CUDA.CuMatrix{Float32})
    if size(native) == (256, 256) && size(out) == (4, 4) &&
            _sm86_5mib(_device_facts(native))
        return Val(:tile64)
    end
    return Val(:direct)
end

struct TransposedPyramidFFT end
@enum DxPyramidFFT DxSingle DxFour
@enum PackedForwardPyramidFFT begin
    PackedColumns
    FusedMask
    FusedMaskLoad
    FusedMaskIntensity
    FusedMaskEndpoints
end

# A smaller batch can change the grouping of intensity sums. Only an
# explicit, offline trial may restrict the normal preparation policy.
const _pyramid_trial_limit = Backends.ScopedValue(typemax(Int))
# This scope is private to offline qualification. Keep layouts out of
# the ordinary FFT cache until a full, noisy closed loop admits them.
const _pyramid_native_store = Backends.ScopedValue(:none)
struct NativeMaskFFT
    intensity::Bool
    load::Bool
end

function WavefrontSensors._pyramid_batch_policy(
        style::Backends.AcceleratorStyle{CUDA.CUDABackend},
        field::AbstractMatrix{ComplexF32}, points, resolution)
    n, m = size(field)
    n == m || return WavefrontSensors._default_pyramid_policy(style)
    facts = _device_facts(field)
    trial = _pyramid_native_store[]
    if trial in (:mask, :intensity, :endpoints) && (n, resolution, points) == (1024, 480, 32) &&
            _sm86_5mib(facts) && CUDA.math_mode() == CUDA.DEFAULT_MATH &&
            isnothing(_tune_ffts[]) && _can_fuse_pyramid(field)
        policy = WavefrontSensors._default_pyramid_policy(style)
        return (; policy..., fft=NativeMaskFFT(trial !== :mask, trial === :endpoints),
            reason=:native_mask)
    end
    # Four split-axis planes plus their spectrum fit in the original eight
    # native planes. Explicit searches retain their existing batch and keys.
    if (n, resolution, points) == (2048, 512, 24) && _sm86_5mib(facts) &&
            isnothing(_tune_ffts[]) && CUDA.math_mode() == CUDA.DEFAULT_MATH &&
            _can_fuse_pyramid(field)
        dx = _optional_mathdx(provider -> provider.cache_id(field))
        fft = isnothing(dx) ? FusedMaskEndpoints : DxSingle
        return (; WavefrontSensors._default_pyramid_policy(style)...,
            limit=4, fft, reason=:packed_forward)
    end
    policy = _pyramid_preference(style, facts, n, points, resolution)
    return (; policy..., limit=min(policy.limit, _pyramid_trial_limit[]))
end

# Measurements cover these exact pairs. Interpolating to side 560 regressed.
# All smaller caps below admit a divisor of at least two for the given points.
function _pyramid_preference(style, facts, side, points, width=side)
    default = WavefrontSensors._default_pyramid_policy(style)
    _sm86_5mib(facts) || return default
    if (side, width, points) == (960, 240, 24)
        return (; default..., fft=FusedMaskEndpoints, reason=:packed_forward)
    elseif (side, points) in ((2880, 192), (3072, 256))
        fft = side == 2880 ? TransposedPyramidFFT() : style
        return (; limit=16, budget=1536 * 1024^2, fft, reason=:fine_grid)
    elseif (side, points) in ((256, 32), (272, 24), (272, 30), (272, 32))
        return (; default..., limit=8, reason=:small_batch)
    elseif (side, points) in ((408, 32), (512, 12), (512, 32), (512, 96), (528, 64))
        return (; default..., limit=2, reason=:small_batch)
    end
    return default
end

WavefrontSensors._prepare_pyramid_modulation_fft(::TransposedPyramidFFT,
    stack, points, width) = WavefrontSensors._prepare_pyramid_transpose_fft(stack)

# Synchronous kernel phases retain their current-stream completion boundary.
# CUDA's cooperative wait can enter worker/task bookkeeping for longer kernels;
# the blocking wait avoids that latency and still checks device exceptions.
# Low-level callers that need task cooperation can select blocking=false.
@inline function Backends.synchronize_backend!(
    ::Backends.AcceleratorStyle{CUDA.CUDABackend};
    blocking::Bool=true,
)
    CUDA.synchronize(; blocking)
    return nothing
end

function Backends._prepare_mul_coefficients(
    output::CUDA.StridedCuVecOrMat{T},
) where {T<:Union{Float32,Float64,ComplexF32,ComplexF64}}
    return Backends._with_compute_device(Backends.compute_device(output)) do
        values = CUDA.CuArray(T[one(T), zero(T)])
        return (alpha=CUDA.CUDACore.CuRefArray(values, 1),
            beta=CUDA.CUDACore.CuRefArray(values, 2))
    end
end

# Measured for 512² ComplexF32 compiled propagation on sm86 / 5 MiB L2.
# Keep other devices, grids, precisions and explicit non-default math policies
# on their existing storage and GEMM implementation.
_compiled_paths_device_qualified(field) = false
function _compiled_paths_device_qualified(field::CUDA.CuMatrix{ComplexF32})
    size(field) == (512,512) || return false
    return _sm86_5mib(_device_facts(field))
end
function Optics._compiled_paths_branch_batch_enabled(
    ::Backends.AcceleratorComputeDevice{Backends.CUDABackend}, field::CUDA.CuMatrix{ComplexF32})
    return _compiled_paths_device_qualified(field) && CUDA.math_mode() == CUDA.DEFAULT_MATH
end

# Small detector-grid resampling groups reuse one matrix in L2. Physical-grid
# propagation uses the separate sibling eligibility and checkpoint policy.
function Optics._compiled_paths_resample_batch_size(
    ::Backends.AcceleratorComputeDevice{Backends.CUDABackend},
    field::CUDA.CuMatrix{ComplexF32}, image_size, count)
    return _compiled_paths_device_qualified(field) && image_size == 221 &&
        count >= 4 && CUDA.math_mode() == CUDA.DEFAULT_MATH ? 4 : 1
end
function Optics._compiled_paths_resample_mul!(
    field::CUDA.CuArray{ComplexF32,3}, temporary::CUDA.CuArray{ComplexF32,3},
    kernel::CUDA.CuArray{ComplexF32,3}, coefficients)
    CUDA.CUBLAS.gemm_strided_batched!('N', 'N', coefficients.alpha,
        kernel, field, coefficients.beta, temporary)
    CUDA.CUBLAS.gemm_strided_batched!('N', 'T', coefficients.alpha,
        temporary, kernel, coefficients.beta, field)
    return nothing
end

function Optics._compiled_paths_edge_cache_enabled(
    ::Backends.AcceleratorComputeDevice{Backends.CUDABackend}, field::CUDA.CuMatrix{ComplexF32})
    return _compiled_paths_device_qualified(field)
end
function Optics._prepare_compiled_paths_mul_coefficients(
    field::CUDA.CuMatrix{ComplexF32}, coefficients)
    _compiled_paths_device_qualified(field) && CUDA.math_mode() == CUDA.DEFAULT_MATH ||
        return coefficients
    return (; coefficients..., algorithm=Val(:gemm3m))
end

# Gaussian complex multiplication uses three full-precision real products.
# It changes rounding, but does not downconvert inputs to TF32/FP16. Restrict
# selection to measured cubic GEMMs; rectangular and smaller maps keep GEMM.
function _compiled_paths_gemm3m!(C, A, B, coefficients, transb)
    if size(C) == size(A) == size(B) == (512,512) &&
            stride(C,1) == stride(A,1) == stride(B,1) == 1
        CUDA.CUBLAS.cublasCgemm3m(CUDA.CUBLAS.handle(), CUDA.CUBLAS.CUBLAS_OP_N,
            transb == 'N' ? CUDA.CUBLAS.CUBLAS_OP_N : CUDA.CUBLAS.CUBLAS_OP_T,
            size(C,1), size(C,2), size(A,2), coefficients.alpha,
            A, stride(A,2), B, stride(B,2), coefficients.beta, C, stride(C,2))
        return C
    end
    return CUDA.CUBLAS.gemm!('N', transb, coefficients.alpha, A, B, coefficients.beta, C)
end
function Backends._enqueue_mul!(C::CUDA.StridedCuMatrix{ComplexF32},
    A::CUDA.StridedCuMatrix{ComplexF32}, B::CUDA.StridedCuMatrix{ComplexF32},
    coefficients::NamedTuple{(:alpha,:beta,:algorithm),Tuple{R,R,Val{:gemm3m}}}) where {
        R<:CUDA.CUDACore.CuRefArray{ComplexF32}}
    return _compiled_paths_gemm3m!(C, A, B, coefficients, 'N')
end
function Backends._enqueue_mul!(C::CUDA.StridedCuMatrix{ComplexF32},
    A::CUDA.StridedCuMatrix{ComplexF32}, B::Transpose{ComplexF32,<:CUDA.StridedCuMatrix{ComplexF32}},
    coefficients::NamedTuple{(:alpha,:beta,:algorithm),Tuple{R,R,Val{:gemm3m}}}) where {
        R<:CUDA.CUDACore.CuRefArray{ComplexF32}}
    return _compiled_paths_gemm3m!(C, A, parent(B), coefficients, 'T')
end

# Passing retained CuRefArray values directly to the typed BLAS wrappers avoids
# constructing transient device scalar allocations during graph capture.
@inline function Backends._enqueue_mul!(
    C::CUDA.StridedCuMatrix{T},
    A::CUDA.StridedCuMatrix{T},
    B::CUDA.StridedCuMatrix{T},
    coefficients::NamedTuple{(:alpha,:beta),Tuple{R,R}},
) where {T<:Union{Float32,Float64,ComplexF32,ComplexF64},
        R<:CUDA.CUDACore.CuRefArray{T}}
    return CUDA.CUBLAS.gemm!('N', 'N', coefficients.alpha, A, B,
        coefficients.beta, C)
end

@inline function Backends._enqueue_mul!(
    C::CUDA.StridedCuMatrix{T},
    A::CUDA.StridedCuMatrix{T},
    B::Transpose{T,<:CUDA.StridedCuMatrix{T}},
    coefficients::NamedTuple{(:alpha,:beta),Tuple{R,R}},
) where {T<:Union{Float32,Float64,ComplexF32,ComplexF64},
        R<:CUDA.CUDACore.CuRefArray{T}}
    return CUDA.CUBLAS.gemm!('N', 'T', coefficients.alpha, A, parent(B),
        coefficients.beta, C)
end

@inline function Backends._enqueue_mul!(
    C::CUDA.StridedCuVector{T},
    A::CUDA.StridedCuMatrix{T},
    B::CUDA.StridedCuVector{T},
    coefficients::NamedTuple{(:alpha,:beta),Tuple{R,R}},
) where {T<:Union{Float32,Float64,ComplexF32,ComplexF64},
        R<:CUDA.CUDACore.CuRefArray{T}}
    return CUDA.CUBLAS.gemv!('N', coefficients.alpha, A, B,
        coefficients.beta, C)
end

# Use the coefficient array's actual context. Re-resolving its ordinal on
# every Fourier pair allocates a callback and queries the driver.
function Optics._with_optical_device(f::F, storage::CUDA.CuArray) where {F}
    target = CUDA.context(storage)
    CUDA.context() == target && return f()
    return CUDA.context!(f, target)
end

# CUDA.jl 6.6 queries the library version and selects scalar types on every
# generic BLAS call. These two projections have fixed complex precision.
struct OpticalBLAS{S}
    scalars::S
end

function Optics._prepare_optical_mul(storage::CUDA.CuMatrix{T}) where {T<:Union{ComplexF32,ComplexF64}}
    return OpticalBLAS(Backends._prepare_mul_coefficients(storage))
end

_complex_gemm(::Type{ComplexF32}) = CUDA.CUBLAS.cublasCgemm_v2_64
_complex_gemm(::Type{ComplexF64}) = CUDA.CUBLAS.cublasZgemm_v2_64
_complex_gemv(::Type{ComplexF32}) = CUDA.CUBLAS.cublasCgemv_v2_64
_complex_gemv(::Type{ComplexF64}) = CUDA.CUBLAS.cublasZgemv_v2_64
_gemm_operand(A::CUDA.CuMatrix) = ('N', A)
_gemm_operand(A::Adjoint) = ('C', parent(A))

const CuOpticalMatrix{T} = Union{CUDA.CuMatrix{T}, Adjoint{T,<:CUDA.CuMatrix{T}}}

function Backends._enqueue_mul!(C::CUDA.CuMatrix{T}, A::CuOpticalMatrix{T},
    B::CuOpticalMatrix{T}, plan::OpticalBLAS) where {T}
    a, left = _gemm_operand(A)
    b, right = _gemm_operand(B)
    m, n, k = CUDA.CUBLAS.gemm_dims(a, b, left, right, C)
    α, β = plan.scalars
    if CUDA.math_mode() != CUDA.DEFAULT_MATH
        return CUDA.CUBLAS.gemm!(a, b, α, left, right, β, C)
    end
    _complex_gemm(T)(CUDA.CUBLAS.handle(), a, b, m, n, k, α, left, stride(left,2),
        right, stride(right,2), β, C, stride(C,2))
    return C
end

function Backends._enqueue_mul!(y::CUDA.CuVector{T}, A::CUDA.CuMatrix{T},
    x::CUDA.CuVector{T}, plan::OpticalBLAS) where {T}
    m, n = size(A)
    length(x) == n && length(y) == m || throw(DimensionMismatch("fiber projection"))
    α, β = plan.scalars
    _complex_gemv(T)(CUDA.CUBLAS.handle(), 'N', m, n, α, A, stride(A,2), x, stride(x,1),
        β, y, stride(y,1))
    return y
end

# Unusual layouts keep LinearAlgebra's array-specific dispatch.
Backends._enqueue_mul!(C::AbstractVecOrMat{<:Complex}, A, B, ::OpticalBLAS) = mul!(C, A, B)

function Backends._prepare_graph_rng(
    device::Backends.AcceleratorComputeDevice{Backends.CUDABackend},
    seed::UInt64,
)
    return Backends._prepare_counter_rng(device, seed)
end

function Backends.compute_device_availability(
    device::Backends.AcceleratorComputeDevice{Backends.CUDABackend},
)
    return Backends._accelerator_availability(CUDA.functional, CUDA.CuDevice,
        Backends.compute_device_identifier(device), 0)
end

@noinline function _require_cuda_device(
    device::Backends.AcceleratorComputeDevice{Backends.CUDABackend,I},
) where {I<:Integer}
    availability = Backends.compute_device_availability(device)
    Backends.compute_device_is_available(availability) ||
        Backends._throw_compute_device_error(
            :select,
            Backends.compute_device_unavailable_reason(availability),
            device,
            "CUDA cannot address the requested device ordinal",
        )
    return CUDA.CuDevice(Int(Backends.compute_device_identifier(device)))
end

@noinline function _require_cuda_device(
    device::Backends.AcceleratorComputeDevice{Backends.CUDABackend},
)
    Backends._throw_compute_device_error(
        :select,
        :invalid_device_identifier,
        device,
        "CUDA device identifiers must be integer ordinals",
    )
end

function Backends._with_compute_device(
    f::F,
    device::Backends.AcceleratorComputeDevice{Backends.CUDABackend},
) where {F}
    return CUDA.device!(f, _require_cuda_device(device))
end

struct CUDAPreparedDeviceExecutionContext{
    D<:Backends.AcceleratorComputeDevice{Backends.CUDABackend},
} <: Backends._AbstractPreparedDeviceExecutionContext
    device::CUDA.CuDevice
    context::CUDA.CuContext
    stream::CUDA.CuStream
    compute_device::D
end

# These graph kernels write a packed array and keep all managed storage in their
# arguments. Convert once with CUDA's reusable buffer so KA's argument-type
# discovery sees device views. Keep the host owners alive and use CUDA's normal
# ordered acquisition across the actual launch, including during graph capture.
const _PackedGraphKernel = Union{
    typeof(Calibration.combine_basis_kernel!),
    typeof(Backends._copy_packed_array_kernel!),
    typeof(Backends._scale_packed_array_kernel!),
    typeof(Optics.complex_hadamard_kernel!),
    typeof(Optics.fraunhofer_phase_copy_kernel!),
    typeof(Optics.intensity_kernel!),
    typeof(AlgorithmGraphs._detector_frame_layout_kernel!),
    typeof(Detectors._copy_scaled_frame_kernel!),
}

function Backends.launch_kernel_async!(
    style::Backends.AcceleratorStyle{CUDA.CUDABackend},
    kernel::K,
    destination::CUDA.CuArray,
    args::Vararg{Any,N};
    ndrange,
) where {K<:_PackedGraphKernel,N}
    return Backends._with_packed_arguments(destination, args...) do device_args...
        Backends.launch_kernel_async!(style, kernel, device_args...; ndrange)
    end
end

function Backends._with_packed_arguments(
    f::F, destination::CUDA.CuArray, args::Vararg{Any,N},
) where {F,N}
    tls, managed = CUDA.CUDACore.take_managed_buffer!()
    try
        GC.@preserve destination args begin
            device_args = map(arg -> CUDA.cudaconvert(arg, managed), (destination, args...))
            CUDA.CUDACore.with_ordered_managed(CUDA.CUDACore.locking_order!(managed)) do
                f(device_args...)
            end
        end
    finally
        CUDA.CUDACore.recycle_managed_buffer!(tls, managed)
    end
    return nothing
end

# cuFFT.jl obtains temporary work storage per execution when the transform
# needs it. A prepared optical workspace is single-writer and must keep that
# storage at a fixed address for the lifetime of a recorded graph.
struct PreparedInplaceCuFFT{P,W,S}
    plan::P
    workarea::W
    scale::S
end

function _prepare_cufft(plan, scale)
    isnothing(plan.perm) || throw(ArgumentError("prepared cuFFT requires a dense transform layout"))
    workarea = iszero(plan.workspace_size) ? nothing :
        CUDA.CuVector{UInt8,CUDA.DeviceMemory}(undef, plan.workspace_size)
    return PreparedInplaceCuFFT(plan, workarea, scale)
end

Backends._prepare_inplace_fft(plan::CUDA.cuFFT.CuFFTPlan{T,T,K,true}) where {T,K} =
    _prepare_cufft(plan, nothing)
function Backends._prepare_inplace_fft(plan::AbstractFFTs.ScaledPlan{T,P}) where
        {T,K,P<:CUDA.cuFFT.CuFFTPlan{T,T,K,true}}
    return _prepare_cufft(plan.p, plan.scale)
end

function Backends.enqueue_fft_plan!(buffer::CUDA.CuArray{T,N},
    prepared::PreparedInplaceCuFFT{P}) where {T,N,K,P<:CUDA.cuFFT.CuFFTPlan{T,T,K,true,N}}
    plan = prepared.plan
    if isnothing(prepared.workarea)
        mul!(buffer, plan, buffer)
    else
        fft = CUDA.cuFFT
        fft.assert_applicable(plan, buffer, buffer)
        # The execution call uses the pointer installed by the preceding call.
        GC.@preserve prepared buffer @lock plan.lock begin
            fft.cufftSetStream(plan, CUDA.stream())
            fft.cufftSetWorkArea(plan, prepared.workarea)
            fft.cufftXtExec(plan, buffer, buffer, K)
        end
    end
    if !isnothing(prepared.scale)
        _scale_cuda_array!(buffer, prepared.scale)
    end
    return buffer
end

@inline Detectors._copy_frame!(frame::CUDA.CuMatrix{T,CUDA.DeviceMemory},
    source::CUDA.CuMatrix{T,CUDA.DeviceMemory}) where {T<:Union{Float32,Float64}} =
    _copy_cuda_matrix!(frame, source)
@inline Optics._copy_fresnel_samples!(out::CUDA.CuMatrix{T,CUDA.DeviceMemory},
    input::CUDA.CuMatrix{T,CUDA.DeviceMemory}) where {T<:Union{ComplexF32,ComplexF64}} =
    _copy_cuda_matrix!(out, input)

@inline function _copy_cuda_matrix!(
    frame::CUDA.CuArray{T,2,CUDA.DeviceMemory},
    source::CUDA.CuArray{T,2,CUDA.DeviceMemory},
) where {T}
    size(frame) == size(source) && CUDA.context(frame) == CUDA.context(source) == CUDA.context() ||
        return copyto!(frame, source)
    isempty(frame) && return frame
    # Both pointers belong to the current context. CUDA retains normal managed
    # stream and capture ordering without querying the device for each pointer.
    GC.@preserve frame source CUDA.CUDACore.with_managed_arrays(frame, source) do
        CUDA.CUDACore.cuMemcpyAsync(CUDA.CUDACore.unmanaged_pointer(frame),
            CUDA.CUDACore.unmanaged_pointer(source), sizeof(source), CUDA.stream())
    end
    return frame
end

@inline function Detectors._scale_frame!(
    frame::CUDA.CuArray{T,2,CUDA.DeviceMemory}, scale::T,
) where {T<:Union{Float32,Float64}}
    return _scale_cuda_array!(frame, scale)
end

@inline function _scale_cuda_array!(frame, scale)
    CUDA.context(frame) == CUDA.context() || return (frame .*= scale)
    isempty(frame) && return frame
    Backends.launch_kernel_async!(Backends.execution_style(frame),
        Backends._scale_packed_array_kernel!, frame, scale, length(frame); ndrange=length(frame))
    return frame
end

@inline function Detectors._copy_scaled_frame!(
    frame::CUDA.CuArray{T,2,CUDA.DeviceMemory},
    source::CUDA.CuArray{T,2,CUDA.DeviceMemory},
    scale::T,
) where {T<:Union{Float32,Float64}}
    # A wrapped device pointer may be valid for a copy but not a kernel load.
    source_aligned = iszero(UInt(CUDA.CUDACore.unmanaged_pointer(source)) % sizeof(T))
    if size(frame) != size(source) ||
            CUDA.context(frame) != CUDA.context(source) ||
            CUDA.context(frame) != CUDA.context() ||
            !source_aligned ||
            Base.mightalias(frame, source)
        Detectors._copy_frame!(frame, source)
        return Detectors._scale_frame!(frame, scale)
    end
    isempty(frame) && return frame
    Backends.launch_kernel_async!(Backends.execution_style(frame),
        Detectors._copy_scaled_frame_kernel!, frame, source, scale, length(frame); ndrange=length(frame))
    return frame
end

@inline function AlgorithmGraphs.enqueue_graph_node!(
    owner::AlgorithmGraphs._PupilOPDCompositionOwner{U,<:CUDA.CuArray,<:CUDA.CuArray},
) where {U}
    values = Base.Broadcast.instantiate(
        Base.broadcasted(+, owner.uncompensated_opd, owner.surface_opd),
    )
    Backends.copyto_backend_async!(owner.pupil_opd, values)
    return nothing
end

# Mark the prepared stream only when a bounded frame trace was requested.
# Completion has synchronized this stream before reading either event.
struct _GraphTiming
    markers::NTuple{2,CUDA.CuEvent}
    stream::CUDA.CuStream
end

function AlgorithmGraphs.GraphCore._trace_events(context::CUDAPreparedDeviceExecutionContext)
    return Backends._with_prepared_device_execution_context(context) do
        _GraphTiming((CUDA.CuEvent(), CUDA.CuEvent()), context.stream)
    end
end
function AlgorithmGraphs.GraphCore._trace_marker!(events::_GraphTiming, i)
    CUDA.record(events.markers[i], events.stream)
    return nothing
end
function AlgorithmGraphs.GraphCore._trace_elapsed(events::_GraphTiming)
    return round(UInt64, CUDA.elapsed(events.markers...) * 1e9)
end

struct CUDAPreparedDeviceGraph{Graph,Executable,Workspace}
    graph::Graph
    executable::Executable
    # cuBLAS kernels recorded into the graph can retain this scratch address.
    workspace::Workspace
end

function Backends._prepare_device_execution_context(
    storage::CUDA.CuArray,
)
    device = CUDA.device(storage)
    stream = CUDA.device!(device) do
        CUDA.CuStream(; flags=CUDA.STREAM_NON_BLOCKING)
    end
    return CUDAPreparedDeviceExecutionContext(
        device,
        CUDA.context(device),
        stream,
        Backends.compute_device(storage),
    )
end

function Backends._prepare_device_execution_context(
    device::Backends.AcceleratorComputeDevice{Backends.CUDABackend},
)
    runtime_device = _require_cuda_device(device)
    stream = CUDA.device!(runtime_device) do
        CUDA.CuStream(; flags=CUDA.STREAM_NON_BLOCKING)
    end
    return CUDAPreparedDeviceExecutionContext(
        runtime_device,
        CUDA.context(runtime_device),
        stream,
        device,
    )
end

@inline Backends.compute_device(
    context::CUDAPreparedDeviceExecutionContext,
) = context.compute_device

@inline function Backends._with_prepared_device_execution_context(
    f::F,
    context::CUDAPreparedDeviceExecutionContext,
) where {F<:Function}
    # Retain the exact context that owns the stream. Resolving it from the
    # device again also enters CUDA's context cache on every execution.
    target_context = context.context
    CUDA.CUDACore.isvalid(target_context) || throw(
        AdaptiveOpticsSim.InvalidConfiguration(
            "the prepared CUDA context is no longer valid",
        ),
    )
    # Keep grouped lane submissions in their concrete stream scope. Enter the
    # context-switching callback only when CUDA needs to bind or restore a context.
    state = CUDA.CUDACore.task_local_state()
    if state !== nothing && state.context == target_context
        return CUDA.stream!(f, context.stream)
    end
    return CUDA.context!(target_context) do
        CUDA.stream!(f, context.stream)
    end
end

@inline Backends._with_prepared_device_execution_context(f, context::CUDAPreparedDeviceExecutionContext) =
    Backends._with_prepared_device_execution_context(() -> f(), context)

@inline function Backends._synchronize_context!(
    context::CUDAPreparedDeviceExecutionContext,
)
    CUDA.synchronize(context.stream)
    return nothing
end

@inline function Backends._current_device_execution_context(storage::CUDA.CuArray)
    CUDA.context() == CUDA.context(storage) || return nothing
    return CUDAPreparedDeviceExecutionContext(CUDA.device(), CUDA.context(),
        CUDA.stream(), Backends.compute_device(storage))
end

function Backends._copy_prepared_device_buffer!(
    context::CUDAPreparedDeviceExecutionContext,
    destination::Array{T,N}, source::CUDA.CuArray{T,N,CUDA.DeviceMemory},
) where {T,N}
    return _copy_prepared_cuda_host_buffer!(context, destination, source)
end

function Backends._copy_prepared_device_buffer!(
    context::CUDAPreparedDeviceExecutionContext,
    destination::CUDA.CuArray{T,N,CUDA.DeviceMemory}, source::Array{T,N},
) where {T,N}
    return _copy_prepared_cuda_host_buffer!(context, destination, source)
end

function _copy_prepared_cuda_host_buffer!(context, destination, source)
    isbitstype(eltype(source)) || return copyto!(destination, source)
    Backends._check_prepared_copy_shape(destination, source, "CUDA")
    isempty(source) && return destination
    # The caller retains both arrays through its final stream wait, including
    # pinned host sources. Pointer conversion tracks the CUDA array's stream use.
    GC.@preserve destination source begin
        unsafe_copyto!(pointer(destination), pointer(source), length(source);
            stream=context.stream, async=true)
    end
    return destination
end

# Observe completion cooperatively before the public synchronization call.
# CUDA.synchronize's completed-stream path preserves resource bookkeeping and
# kernel error checks without allocating.
# Keep safepoints while waiting; ordinary Julia GC remains enabled.
@inline function _wait_prepared_cuda_stream!(stream::CUDA.CuStream)
    while !CUDA.isdone(stream)
        GC.safepoint()
        yield()
    end
    CUDA.synchronize(stream; blocking=false)
    return nothing
end

@inline Backends._synchronize_context_blocking!(
    context::CUDAPreparedDeviceExecutionContext,
) = _wait_prepared_cuda_stream!(context.stream)

@inline AlgorithmGraphs._synchronize_external_response!(
    ::AlgorithmGraphs._PreparedStreamGraphExecution,
    context::CUDAPreparedDeviceExecutionContext,
) = _wait_prepared_cuda_stream!(context.stream)

@inline function AlgorithmGraphs._synchronize_graph!(
    ::AlgorithmGraphs._PreparedGroupedStreamGraphExecution,
    context::CUDAPreparedDeviceExecutionContext,
)
    # The primary stream already waits for the final group. Use the same
    # cooperative polling path for a pending grouped frame as for a captured one.
    return _wait_prepared_cuda_stream!(context.stream)
end

# A grouped lane has a fixed recording stream and a single submission owner.
# Store its changing epoch inline. CuEvent's general (source, epoch) field
# allocates a tuple each time an owned event is recorded.
mutable struct CUDAGroupedEvent
    const event::CUDA.CuEvent
    const source::CUDA.CUDACore.StreamOrder
    epoch::Union{Nothing,UInt64}
end

function Backends._prepare_device_execution_event(context::CUDAPreparedDeviceExecutionContext)
    return CUDAGroupedEvent(
        CUDA.CuEvent(CUDA.EVENT_DISABLE_TIMING), context.stream.order, nothing,
    )
end

@inline function Backends._record_prepared_device_execution_event!(
    event::CUDAGroupedEvent,
    context::CUDAPreparedDeviceExecutionContext,
)
    stream = context.stream
    CUDA.CUDACore.capture_submission(stream) do
        epoch = CUDA.CUDACore.is_capturing(stream) ? nothing :
            CUDA.CUDACore.close_epoch!(event.source)
        event.epoch = nothing
        CUDA.CUDACore.cuEventRecord(event.event, stream)
        event.epoch = epoch
    end
    return nothing
end

# CUDA's managed-array handoff consults this weak dictionary. Update an
# existing value under its lock without boxing the WeakRef's hash. Register
# new weak keys through WeakKeyDict so their finalizers still clean them up.
function _mark_grouped_stream_order!(order, source, epoch::UInt64)
    waited = order.waited
    Base.@lock waited begin
        index = Base.ht_keyindex(waited.ht, source)
        if index > 0
            waited.ht.vals[index] = max(waited.ht.vals[index], epoch)
        else
            waited[source] = epoch
        end
    end
    return nothing
end

@inline function Backends._wait_prepared_device_execution_event!(
    event::CUDAGroupedEvent,
    context::CUDAPreparedDeviceExecutionContext,
)
    stream = context.stream
    CUDA.CUDACore.capture_submission(stream) do
        CUDA.CUDACore.cuStreamWaitEvent(stream, event.event, 0)
        epoch = event.epoch
        if epoch !== nothing && !CUDA.CUDACore.is_capturing(stream)
            _mark_grouped_stream_order!(stream.order, event.source, epoch)
        end
    end
    return nothing
end

function _with_prepared_cublas_workspace(
    f::F,
    context::CUDAPreparedDeviceExecutionContext,
    workspace::CUDA.CuArray{UInt8,1,CUDA.DeviceMemory},
) where {F}
    # The caller has activated the prepared stream. Obtain its task-local
    # handle first: CUDA resets the workspace when updating a handle's stream.
    handle = CUDA.CUBLAS.handle()
    UInt(pointer(workspace)) % 256 == 0 || throw(
        AdaptiveOpticsSim.InvalidConfiguration(
            "captured cuBLAS workspace must be 256-byte aligned",
        ),
    )
    GC.@preserve workspace begin
        CUDA.CUBLAS.cublasSetWorkspace_v2(handle, pointer(workspace), sizeof(workspace))
        try
            return f()
        finally
            # Setting the stream restores cuBLAS's default workspace, even for
            # the same stream, without disturbing CUDA's task-local handle cache.
            CUDA.CUBLAS.cublasSetStream_v2(handle, context.stream)
        end
    end
end

function _require_cuda_graph_fixed_storage(graph)
    driver = CUDA.CUDACore
    count = Ref{Csize_t}(0)
    driver.cuGraphGetNodes(graph, C_NULL, count)
    iszero(count[]) && return graph
    nodes = Vector{driver.CUgraphNode}(undef, count[])
    driver.cuGraphGetNodes(graph, nodes, count)
    for node in nodes
        kind = Ref{driver.CUgraphNodeType}()
        driver.cuGraphNodeGetType(node, kind)
        if kind[] == driver.CU_GRAPH_NODE_TYPE_MEM_ALLOC ||
                kind[] == driver.CU_GRAPH_NODE_TYPE_MEM_FREE
            throw(AdaptiveOpticsSim.InvalidConfiguration(
                "captured CUDA graph contains a device allocation or free node",
            ))
        elseif kind[] == driver.CU_GRAPH_NODE_TYPE_GRAPH
            child = Ref{driver.CUgraph}(C_NULL)
            driver.cuGraphChildGraphNodeGetGraph(node, child)
            _require_cuda_graph_fixed_storage(child[])
        end
    end
    return graph
end

function Backends._capture_prepared_device_graph(
    f::F,
    context::CUDAPreparedDeviceExecutionContext,
) where {F}
    # Keep capture-only scratch with the executable, so ordinary stream owners
    # do not pay this cold storage cost. Each executable has independent storage.
    # Size follows cuBLAS guidance: 4 MiB before sm90, 32 MiB from sm90 onward.
    workspace = CUDA.CuArray{UInt8,1,CUDA.DeviceMemory}(
        undef, CUDA.capability(context.device) >= v"9.0" ? 32 << 20 : 4 << 20,
    )
    graph = _with_prepared_cublas_workspace(context, workspace) do
        # Keep capture on the stream whose cuBLAS handle owns the workspace.
        CUDA.capture(f; stream=context.stream)
    end
    _require_cuda_graph_fixed_storage(graph)
    executable = CUDA.instantiate(graph)
    return CUDAPreparedDeviceGraph(graph, executable, workspace)
end

@inline function Backends._launch_prepared_device_graph!(
    captured::CUDAPreparedDeviceGraph,
    context::CUDAPreparedDeviceExecutionContext,
)
    CUDA.launch(captured.executable, context.stream)
    return nothing
end

function _capture_prepared_cuda_graph_without_workspace(
    f::F, context::CUDAPreparedDeviceExecutionContext,
) where {F}
    graph = CUDA.capture(f; stream=context.stream)
    _require_cuda_graph_fixed_storage(graph)
    return CUDAPreparedDeviceGraph(graph, CUDA.instantiate(graph), nothing)
end

Backends._capture_prepared_device_kernel_graph(
    f, context::CUDAPreparedDeviceExecutionContext,
) = _capture_prepared_cuda_graph_without_workspace(f, context)

function Backends._launch_prepared_device_graph!(captured::CUDAPreparedDeviceGraph,
        context::CUDAPreparedDeviceExecutionContext,arrays::Tuple)
    GC.@preserve arrays begin
        # CUDA.launch transfers ownership of the memory captured with the kernel.
        Backends._launch_prepared_device_graph!(captured,context)
    end
    return nothing
end

include("cuda_fft_tuning.jl")
include("cuda_graph_fft.jl")
include("cuda_plane_fft.jl")
include("cuda_pyramid_store.jl")
include("cuda_pyramid_fft.jl")
include("cuda_conditional_graph.jl")

struct CUDAOutputSnapshot{D,H,V,C,S,T}
    device_values::D
    host_owner::H
    values::V
    source_context::C
    transfer_context::C
    snapshot_graph::S
    transfer_graph::T
    ready::CUDA.CuEvent
end

function _capture_output_copy(destination, source, context)
    return Backends._with_prepared_device_execution_context(context) do
        # Establish and compile the exact storage bindings before capture.
        copyto!(destination, source)
        Backends._synchronize_context!(context)
        _capture_prepared_cuda_graph_without_workspace(context) do
            copyto!(destination, source)
            nothing
        end
    end
end

function Backends._prepare_output_snapshot(source::CUDA.CuArray{T,N},
    source_context::CUDAPreparedDeviceExecutionContext) where {T,N}
    return Backends._with_prepared_device_execution_context(source_context) do
        device_values = similar(source)
        # Only these two streams access this private buffer. The ready event
        # orders the read, and the slot is released only after that read finishes.
        # An implicit handoff at poll time could also wait for later plant work.
        CUDA.enable_synchronization!(device_values, false)
        host_owner = CUDA.CuArray{T,N,CUDA.HostMemory}(undef, size(source))
        # This public array-to-array wrap creates a host view without exposing
        # addresses. The retained host_owner must outlive every view reader.
        values = Base.unsafe_wrap(Array, host_owner)
        fill!(values, zero(T))
        transfer_context = Backends._prepare_device_execution_context(
            source_context.compute_device)
        ready = CUDA.CuEvent(CUDA.EVENT_DISABLE_TIMING)
        snapshot_graph = _capture_output_copy(device_values, source, source_context)
        transfer_graph = _capture_output_copy(host_owner, device_values, transfer_context)
        CUDAOutputSnapshot(device_values, host_owner, values, source_context,
            transfer_context, snapshot_graph, transfer_graph, ready)
    end
end

@inline function _with_snapshot_context(f::F, context::CUDAPreparedDeviceExecutionContext) where {F}
    # Each participant keeps its own CUDA task state after first use. A scoped
    # context! on an uninitialized task discards that state on every exit.
    CUDA.context()
    return Backends._with_prepared_device_execution_context(f, context)
end

@inline function Backends._submit_output_snapshot!(transfer::CUDAOutputSnapshot, source)
    _with_snapshot_context(transfer.source_context) do
        Backends._launch_prepared_device_graph!(transfer.snapshot_graph, transfer.source_context)
        # This event orders only our private copies. Record the driver event
        # directly so CUDA.jl need not store a managed-memory epoch per sample.
        CUDA.CUDACore.cuEventRecord(transfer.ready, transfer.source_context.stream)
    end
    return nothing
end

@inline function Backends._start_output_snapshot_transfer!(transfer::CUDAOutputSnapshot)
    _with_snapshot_context(transfer.transfer_context) do
        CUDA.wait(transfer.ready, transfer.transfer_context.stream)
        Backends._launch_prepared_device_graph!(transfer.transfer_graph, transfer.transfer_context)
    end
    return nothing
end

@inline function Backends._poll_output_snapshot_transfer!(transfer::CUDAOutputSnapshot)
    return _with_snapshot_context(transfer.transfer_context) do
        # This stream has exactly one consumer and one host copy in flight.
        CUDA.isdone(transfer.transfer_context.stream)
    end
end

function Backends._drain_output_snapshot!(transfer::CUDAOutputSnapshot)
    # Cold shutdown/reset only, after joining the consumer. Drain both streams
    # even when submission failed before recording readiness or starting the copy.
    try
        Backends._with_prepared_device_execution_context(transfer.source_context) do
            Backends._synchronize_context_blocking!(
                transfer.source_context)
        end
    finally
        Backends._with_prepared_device_execution_context(transfer.transfer_context) do
            Backends._synchronize_context_blocking!(
                transfer.transfer_context)
        end
    end
    return nothing
end

end
