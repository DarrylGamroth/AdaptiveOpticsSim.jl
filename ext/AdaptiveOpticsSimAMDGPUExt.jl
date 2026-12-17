module AdaptiveOpticsSimAMDGPUExt

import AdaptiveOpticsSim
import AdaptiveOpticsSim.AlgorithmGraphs as AOG
import AdaptiveOpticsSim: Backends, Calibration, Optics, Tomography,
    WavefrontSensors
using AMDGPU
using AbstractFFTs
using KernelAbstractions
using LinearAlgebra
using Random

#
# AMDGPU backend extension
#
# This extension supplies backend-native dense linear algebra and FFT plumbing
# for the maintained ROCArray execution paths. The main mathematical surfaces
# implemented here are:
#
# - stable Hermitian right division used by tomography/calibration
# - normal-equation solves and SVD fallback for LiFT
#
# The key rule is that the algorithms match the core implementation, while the
# execution is specialized to rocBLAS / rocSOLVER / rocFFT where that improves
# performance or avoids host fallback.
#
Backends.gpu_backend_loaded(::Type{Backends.AMDGPUBackendTag}) = true
Backends.gpu_backend_array_type(::Type{Backends.AMDGPUBackendTag}) = AMDGPU.ROCArray
Backends.gpu_backend_name(::Type{Backends.AMDGPUBackendTag}) = :amdgpu
Backends.gpu_backend_name(::Type{<:AMDGPU.ROCArray}) = :amdgpu
Backends.array_backend_selector(::Type{<:AMDGPU.ROCArray}) = Backends.AMDGPUBackend()
Backends.disable_scalar_backend!(::Type{Backends.AMDGPUBackendTag}) = AMDGPU.allowscalar(false)
Backends.backend_rand(::Type{Backends.AMDGPUBackendTag}, ::Type{T}, dims::Vararg{Int}) where {T} = AMDGPU.rand(T, dims...)
Backends.backend_randn(::Type{Backends.AMDGPUBackendTag}, ::Type{T}, dims::Vararg{Int}) where {T} = AMDGPU.randn(T, dims...)
Backends.backend_zeros(::Type{Backends.AMDGPUBackendTag}, ::Type{T}, dims::Vararg{Int}) where {T} = AMDGPU.zeros(T, dims...)
Backends.backend_fill(::Type{Backends.AMDGPUBackendTag}, value, dims::Vararg{Int}) = AMDGPU.fill(value, dims...)
Backends.compute_device_identifier(array::AMDGPU.ROCArray) =
    AMDGPU.device_id(AMDGPU.device(array))

function Optics._compiled_paths_edge_cache_enabled(
    ::Backends.AcceleratorComputeDevice{Backends.AMDGPUBackend},
    field::AMDGPU.ROCMatrix{ComplexF32},
)
    # The shared preparer also verifies that every edge uses the same
    # real, reflection-symmetric multiplier before retaining its quadrant.
    return size(field) == (512, 512)
end

function Optics._optical_train_cache(
    ::Backends.AcceleratorComputeDevice{Backends.AMDGPUBackend},
    field::AMDGPU.ROCMatrix{ComplexF32},
)
    side = size(field, 1)
    side == size(field, 2) && side in (1024, 3072, 4096) || return nothing
    # Cache fixed surfaces on the smaller grid. A single dense mask on
    # the larger grids can exhaust the train's storage budget.
    return (; phases=Val(:axes), masks=side == 1024)
end

function Backends._prepare_graph_rng(
    device::Backends.AcceleratorComputeDevice{Backends.AMDGPUBackend},
    seed::UInt64,
)
    return Backends._prepare_counter_rng(device, seed)
end

function Backends.compute_device_availability(
    device::Backends.AcceleratorComputeDevice{Backends.AMDGPUBackend,I},
) where {I<:Integer}
    identifier = try
        Int(Backends.compute_device_identifier(device))
    catch
        return Backends.ComputeDeviceUnavailable(:invalid_device_identifier)
    end
    identifier >= 1 || return Backends.ComputeDeviceUnavailable(
        :invalid_device_identifier)
    AMDGPU.functional() || return Backends.ComputeDeviceUnavailable(
        :backend_runtime_unavailable)
    try
        AMDGPU.HIPDevice(identifier)
    catch
        return Backends.ComputeDeviceUnavailable(:device_unavailable)
    end
    return Backends.ComputeDeviceAvailable()
end

Backends.compute_device_availability(
    ::Backends.AcceleratorComputeDevice{Backends.AMDGPUBackend},
) = Backends.ComputeDeviceUnavailable(:invalid_device_identifier)

@noinline function _require_amdgpu_device(
    device::Backends.AcceleratorComputeDevice{Backends.AMDGPUBackend,I},
) where {I<:Integer}
    availability = Backends.compute_device_availability(device)
    Backends.compute_device_is_available(availability) ||
        Backends._throw_compute_device_error(
            :select,
            Backends.compute_device_unavailable_reason(availability),
            device,
            "AMDGPU cannot address the requested device identifier",
        )
    return AMDGPU.HIPDevice(Int(Backends.compute_device_identifier(device)))
end

@noinline function _require_amdgpu_device(
    device::Backends.AcceleratorComputeDevice{Backends.AMDGPUBackend},
)
    Backends._throw_compute_device_error(
        :select,
        :invalid_device_identifier,
        device,
        "AMDGPU device identifiers must be positive integer identifiers",
    )
end

function Backends._with_compute_device(
    f::F,
    device::Backends.AcceleratorComputeDevice{Backends.AMDGPUBackend},
) where {F}
    return AMDGPU.device!(f, _require_amdgpu_device(device))
end

function Optics._with_optical_device(f::F, storage::AMDGPU.ROCArray) where {F}
    target = AMDGPU.device(storage)
    AMDGPU.device() == target && return f()
    return AMDGPU.device!(f, target)
end

struct AMDGPUPreparedDeviceExecutionContext{
    D<:Backends.AcceleratorComputeDevice{Backends.AMDGPUBackend},
} <: Backends._AbstractPreparedDeviceExecutionContext
    device::AMDGPU.HIPDevice
    stream::AMDGPU.HIPStream
    compute_device::D
end

struct AMDGPUPreparedDeviceGraph{Graph,Executable}
    graph::Graph
    executable::Executable
end

function Backends._prepare_device_execution_context(
    storage::AMDGPU.ROCArray,
)
    device = AMDGPU.device(storage)
    stream = AMDGPU.device!(device) do
        AMDGPU.HIPStream()
    end
    return AMDGPUPreparedDeviceExecutionContext(
        device,
        stream,
        Backends.compute_device(storage),
    )
end

function Backends._prepare_device_execution_context(
    device::Backends.AcceleratorComputeDevice{Backends.AMDGPUBackend},
)
    runtime_device = _require_amdgpu_device(device)
    stream = AMDGPU.device!(runtime_device) do
        AMDGPU.HIPStream()
    end
    return AMDGPUPreparedDeviceExecutionContext(
        runtime_device,
        stream,
        device,
    )
end

@inline Backends.compute_device(
    context::AMDGPUPreparedDeviceExecutionContext,
) = context.compute_device

@inline function Backends._with_prepared_device_execution_context(
    f::F,
    context::AMDGPUPreparedDeviceExecutionContext,
) where {F}
    old_device = AMDGPU.device()
    switched_device = old_device != context.device
    switched_device && AMDGPU.device!(context.device)
    old_stream = AMDGPU.stream()
    AMDGPU.stream!(context.stream)
    try
        return f()
    finally
        AMDGPU.stream!(old_stream)
        switched_device && AMDGPU.device!(old_device)
    end
end

@inline function Backends._synchronize_context!(
    context::AMDGPUPreparedDeviceExecutionContext,
)
    AMDGPU.synchronize(context.stream)
    return nothing
end

function Backends._copy_prepared_device_buffer!(
    context::AMDGPUPreparedDeviceExecutionContext,
    destination::AMDGPU.ROCArray{T,N,AMDGPU.Mem.HIPBuffer}, source::Array{T,N},
) where {T,N}
    return _copy_prepared_hip_host_buffer!(context, destination, source, AMDGPU.HIP.hipMemcpyHostToDevice)
end

function Backends._copy_prepared_device_buffer!(
    context::AMDGPUPreparedDeviceExecutionContext,
    destination::Array{T,N}, source::AMDGPU.ROCArray{T,N,AMDGPU.Mem.HIPBuffer},
) where {T,N}
    return _copy_prepared_hip_host_buffer!(context, destination, source, AMDGPU.HIP.hipMemcpyDeviceToHost)
end

function _copy_prepared_hip_host_buffer!(context, destination, source, kind)
    isbitstype(eltype(source)) || return copyto!(destination, source)
    size(destination) == size(source) || throw(AdaptiveOpticsSim.DimensionMismatchError(
        "prepared AMDGPU host copies require equal array shapes",
    ))
    bytes = sizeof(source)
    iszero(bytes) && return destination
    # Acquire the ROCArray pointer on the retained stream. HIP can stage
    # pageable host memory synchronously; the caller owns completion in either case.
    GC.@preserve destination source AMDGPU.HIP.hipMemcpyAsync(
        pointer(destination), pointer(source), bytes, kind, context.stream,
    )
    return destination
end

# AMDGPU's blocking wait avoids event/task allocation but is incompatible with
# active HostCalls. AlgorithmGraphs selects this method only for native captured
# execution, whose admission contract excludes host callbacks.
@inline function Backends._synchronize_context_blocking!(
    context::AMDGPUPreparedDeviceExecutionContext,
)
    AMDGPU.synchronize(context.stream; blocking=true)
    return nothing
end

@inline function Backends._prepare_device_execution_event(
    context::AMDGPUPreparedDeviceExecutionContext,
)
    return AMDGPU.HIP.HIPEvent(
        context.stream;
        do_record=false,
        timing=false,
    )
end

@inline function Backends._record_prepared_device_execution_event!(
    event::AMDGPU.HIP.HIPEvent,
    ::AMDGPUPreparedDeviceExecutionContext,
)
    AMDGPU.HIP.record(event)
    return nothing
end

@inline function Backends._wait_prepared_device_execution_event!(
    event::AMDGPU.HIP.HIPEvent,
    context::AMDGPUPreparedDeviceExecutionContext,
)
    AMDGPU.HIP.hipStreamWaitEvent(
        context.stream,
        event,
        AMDGPU.HIP.hipEventWaitDefault,
    )
    return nothing
end

function Backends._capture_prepared_device_graph(
    f::F,
    context::AMDGPUPreparedDeviceExecutionContext,
) where {F}
    graph = try
        AMDGPU.HIP.capture(f)
    catch
        # A rejected capture leaves a sticky HIP error on some ROCm releases.
        # Consume it so cold preparation failure does not poison later cleanup
        # or replace the original capture exception in the caller's boundary.
        AMDGPU.HIP.clear_last_error()
        rethrow()
    end
    executable = AMDGPU.HIP.instantiate(graph)
    return AMDGPUPreparedDeviceGraph(graph, executable)
end

function Backends._launch_prepared_device_graph!(captured::AMDGPUPreparedDeviceGraph,
        context::AMDGPUPreparedDeviceExecutionContext,arrays::Tuple)
    # ROCArray's public pointer operation preserves its documented implicit
    # stream ordering. Submission and callbacks share one serialized owner.
    GC.@preserve arrays begin
        foreach(pointer,arrays)
        Backends._launch_prepared_device_graph!(captured,context)
    end
    return nothing
end

@inline function Backends._launch_prepared_device_graph!(
    captured::AMDGPUPreparedDeviceGraph,
    context::AMDGPUPreparedDeviceExecutionContext,
)
    AMDGPU.HIP.launch(captured.executable, context.stream)
    return nothing
end

# Query rocFFT at preparation without allocating the candidate work buffers.
# create_plan returns an uncached handle and its required byte count. Only
# the selected layout gets Julia plans and persistent device storage.
function _fft_work_bytes(stack, direction, axes)
    handle, bytes = AMDGPU.rocFFT.create_plan(direction, size(stack), eltype(stack), true, axes)
    AMDGPU.rocFFT.rocfft_plan_destroy(handle)
    return bytes
end

Optics._prefer_separable_fresnel(::AMDGPU.ROCArray{ComplexF32,2}) = true

function Backends._prefer_transposed_fft(values::AMDGPU.ROCArray{T,N}) where {T<:Union{ComplexF32,ComplexF64},N}
    N in (2, 3) && size(values, 1) == size(values, 2) || return false
    fft = AMDGPU.rocFFT
    isdefined(fft, :create_plan) || return false
    fft.rocfft_setup_once()
    directions = (fft.rocfft_transform_type_complex_forward, fft.rocfft_transform_type_complex_inverse)
    # One transposed buffer replaces the full-plane work buffers of both
    # native plans. Query on the actual device before allocating any of them.
    return all(d -> _fft_work_bytes(values, d, (1, 2)) >= sizeof(values), directions) &&
        all(d -> iszero(_fft_work_bytes(values, d, (1,))), directions)
end

function WavefrontSensors._sh_fourier_rows_per_thread(
    ::Backends.AcceleratorStyle{AMDGPU.ROCBackend}, weights::AbstractMatrix{Float32},
)
    # Bound the accumulator tuple and choose a divisor so no thread has a
    # partial group. Prime widths above the bound retain one row per thread.
    rows = size(weights, 1)
    for n in min(rows, 16):-1:2
        iszero(rem(rows, n)) && return Val(n)
    end
    return Val(1)
end

# At this size rocFFT needs no native work buffer. Two 16-plane stacks
# use the same storage as the native 32-plane stack. Qualify the split
# only when at least half the first-axis transforms can be omitted.
_split_pyramid_batch(field, points, resolution) = size(field, 1) == size(field, 2) == 512 &&
    points == 96 && resolution <= 256

function WavefrontSensors._pyramid_modulation_batch_limit(
    ::Backends.AcceleratorStyle{AMDGPU.ROCBackend},
    field::AbstractMatrix{ComplexF32}, points::Int, ::Int, resolution::Int,
)
    return _split_pyramid_batch(field, points, resolution) ? 16 :
        WavefrontSensors._PYRAMID_ACCELERATOR_MODULATION_BATCH_LIMIT
end

function WavefrontSensors._prepare_pyramid_modulation_fft(
    ::Backends.AcceleratorStyle{AMDGPU.ROCBackend},
    stack::AMDGPU.ROCArray{ComplexF32,3}, points::Int, resolution::Int,
)
    transpose = _split_pyramid_batch(stack, points, resolution) || Backends._prefer_transposed_fft(stack)
    return transpose ?
        _prepare_roc_pyramid_fft(stack, resolution) :
        WavefrontSensors._prepare_pyramid_native_fft(stack)
end

function Backends.execute_fft_plan!(buffer::AMDGPU.ROCArray, plan::AMDGPU.rocFFT.ROCFFTPlan)
    plan * buffer
    AMDGPU.synchronize()
    return buffer
end
function Backends.execute_fft_plan!(buffer::AMDGPU.ROCArray, plan::AbstractFFTs.ScaledPlan)
    plan * buffer
    AMDGPU.synchronize()
    return buffer
end
function Backends.enqueue_fft_plan!(
    buffer::AMDGPU.ROCArray,
    plan::AMDGPU.rocFFT.ROCFFTPlan,
)
    plan * buffer
    return buffer
end
function Backends.enqueue_fft_plan!(
    buffer::AMDGPU.ROCArray,
    plan::AbstractFFTs.ScaledPlan,
)
    plan * buffer
    return buffer
end

# Single-writer propagation workspaces retain rocFFT's execution info and its
# one-element input pointer table. Refresh pointers and the current task's
# stream on submission, including after a task switches streams or threads.
mutable struct PreparedInplaceROCFFT{P,W,S}
    const plan::P
    const workarea::W
    const scale::S
    const input::Base.RefValue{Ptr{Cvoid}}
    const info::AMDGPU.rocFFT.rocfft_execution_info
end

function _prepare_rocfft(plan, scale)
    fft = AMDGPU.rocFFT
    input = Ref{Ptr{Cvoid}}(C_NULL)
    info = Ref{fft.rocfft_execution_info}()
    fft.rocfft_execution_info_create(info)
    prepared = PreparedInplaceROCFFT(plan, plan.workarea, scale, input, info[])
    return finalizer(prepared) do p
        AMDGPU.rocFFT.rocfft_execution_info_destroy(p.info)
    end
end

Backends._prepare_inplace_fft(plan::AMDGPU.rocFFT.cROCFFTPlan{T,K,true}) where {T,K} =
    _prepare_rocfft(plan, nothing)
function Backends._prepare_inplace_fft(plan::AbstractFFTs.ScaledPlan{Complex{T},P,T}) where
        {T,K,P<:AMDGPU.rocFFT.cROCFFTPlan{Complex{T},K,true}}
    return _prepare_rocfft(plan.p, plan.scale)
end

# The AMDGPU cache key omits scaling and callbacks. rocFFT can retain a
# callback on the native plan even with fresh execution info. Destroy these
# handles in their own context instead of returning them to that cache.
struct PrivateROCFFTAxis{T,N,W}
    handle::AMDGPU.rocFFT.rocfft_plan
    sz::Dims{N}
    workarea::W
end

function Optics._fresnel_backward_axis!(values::AMDGPU.ROCArray{Complex{T},2},
        dims) where {T<:Union{Float32,Float64}}
    scale = one(T) / length(values)
    dims == (1,) || return scale * Backends.plan_bfft_backend!(values, dims)
    fft = AMDGPU.rocFFT
    fft.rocfft_setup_once()
    precision = T === Float32 ? fft.rocfft_precision_single : fft.rocfft_precision_double
    handle = Ref{fft.rocfft_plan}()
    description = Ref{fft.rocfft_plan_description}()
    fft.rocfft_plan_description_create(description)
    try
        fft.rocfft_plan_description_set_scale_factor(description[], scale)
        fft.rocfft_plan_create(handle, fft.rocfft_placement_inplace,
            fft.rocfft_transform_type_complex_inverse, precision,
            1, Csize_t[size(values, 1)], size(values, 2), description[])
    finally
        fft.rocfft_plan_description_destroy(description[])
    end
    return _private_rocfft_axis(values, handle[])
end

function _private_rocfft_axis(values::AMDGPU.ROCArray{Complex{T},N}, handle) where {T,N}
    fft = AMDGPU.rocFFT
    ctx = AMDGPU.context()
    try
        bytes = Ref{Csize_t}()
        fft.rocfft_plan_get_work_buffer_size(handle, bytes)
        work = AMDGPU.ROCVector{Int8}(undef, Int(bytes[]))
        plan = PrivateROCFFTAxis{T,N,typeof(work)}(handle, size(values), work)
        prepared = _prepare_rocfft(plan, nothing)
        return finalizer(prepared) do p
            AMDGPU.context!(() -> fft.rocfft_plan_destroy(p.plan.handle), ctx)
        end
    catch
        fft.rocfft_plan_destroy(handle)
        rethrow()
    end
end

function Backends.enqueue_fft_plan!(buffer::AMDGPU.ROCArray{Complex{T},N},
        prepared::PreparedInplaceROCFFT{<:PrivateROCFFTAxis{T,N}}) where {T,N}
    size(buffer) == prepared.plan.sz || throw(DimensionMismatch("incorrect rocFFT axis grid"))
    return _enqueue_rocfft!(buffer, prepared)
end

function Backends.enqueue_fft_plan!(buffer::AMDGPU.ROCArray{T,N},
    prepared::PreparedInplaceROCFFT{P}) where {T,K,N,P<:AMDGPU.rocFFT.cROCFFTPlan{T,K,true,N}}
    AMDGPU.rocFFT.assert_applicable(prepared.plan, buffer)
    return _enqueue_rocfft!(buffer, prepared)
end

function _enqueue_rocfft!(buffer, prepared)
    fft = AMDGPU.rocFFT
    GC.@preserve buffer prepared begin
        prepared.input[] = pointer(buffer)
        if !isempty(prepared.workarea)
            fft.rocfft_execution_info_set_work_buffer(prepared.info,
                pointer(prepared.workarea), sizeof(prepared.workarea))
        end
        # A pointer acquisition may wait on another stream. Bind only after
        # those waits so rocFFT sets and uses its stream on the same OS thread.
        fft.rocfft_execution_info_set_stream(prepared.info, AMDGPU.stream())
        fft.rocfft_execute(prepared.plan.handle, prepared.input, C_NULL, prepared.info)
    end
    if !isnothing(prepared.scale)
        buffer .*= prepared.scale
    end
    return buffer
end

include("amdgpu/hiprtc.jl")
include("amdgpu/pyramid_fft.jl")

Calibration.default_build_backend(::AMDGPU.ROCArray) =
    Calibration.GPUArrayBuildBackend(Backends.AMDGPUBackendTag)
Calibration.prepare_build_matrix(
    ::Calibration.GPUArrayBuildBackend{Backends.AMDGPUBackendTag},
    A::AbstractMatrix,
) = Matrix(A)
WavefrontSensors.grouped_accumulation_strategy(
    ::Type{<:Backends.AcceleratorStyle{<:AMDGPU.ROCBackend}},
    ::Type{<:WavefrontSensors.PyramidWFS},
) = WavefrontSensors.GroupedStaged2DStrategy()
WavefrontSensors.grouped_accumulation_strategy(
    ::Type{<:Backends.AcceleratorStyle{<:AMDGPU.ROCBackend}},
    ::Type{<:WavefrontSensors.BiOEdgeWFS},
) = WavefrontSensors.GroupedStaged2DStrategy()
AdaptiveOpticsSim.Detectors.detector_execution_strategy(
    ::Type{<:Backends.AcceleratorStyle{<:AMDGPU.ROCBackend}},
    ::Type{<:AdaptiveOpticsSim.Detectors.Detector},
) = AdaptiveOpticsSim.Detectors.DetectorHostMirrorStrategy()
AdaptiveOpticsSim.Detectors._detector_value_strategy(
    strategy::AdaptiveOpticsSim.Detectors.DetectorHostMirrorStrategy,
    ::Backends.AcceleratorStyle{<:AMDGPU.ROCBackend},
) = strategy
AdaptiveOpticsSim.Detectors.can_apply_device_readout_correction(
    ::Backends.AcceleratorStyle{<:AMDGPU.ROCBackend},
    ::AdaptiveOpticsSim.Detectors.AbstractFrameReadoutCorrectionModel,
) = false
AdaptiveOpticsSim.Detectors.counting_output_execution_strategy(
    ::Type{<:Backends.AcceleratorStyle{<:AMDGPU.ROCBackend}},
    ::Type{<:AdaptiveOpticsSim.Detectors.AbstractCountingDetector},
    ::Type{<:AMDGPU.ROCArray{T,2}},
) where {T<:Integer} = AdaptiveOpticsSim.Detectors.DetectorHostMirrorStrategy()
Backends.reduction_execution_strategy(
    ::Backends.AcceleratorStyle{<:AMDGPU.ROCBackend},
    ::AMDGPU.ROCArray,
) = Backends.HostMirrorReductionStrategy()
Backends.randn_backend_async!(::Backends.AcceleratorStyle, rng::AbstractRNG, out::AMDGPU.ROCArray) = (Random.randn!(rng, out); out)
Backends._randn_backend!(::Backends.AcceleratorStyle, rng::AbstractRNG, out::AMDGPU.ROCArray) = (Random.randn!(rng, out); out)
function Backends.randn_backend_async!(
    style::Backends.AcceleratorStyle{<:AMDGPU.ROCBackend},
    rng::Backends._PreparedCounterRNG,
    out::AMDGPU.ROCArray{T},
) where {T<:AbstractFloat}
    return Backends._counter_randn_backend_async!(style, rng, out)
end
function Backends._randn_backend!(
    style::Backends.AcceleratorStyle{<:AMDGPU.ROCBackend},
    rng::Backends._PreparedCounterRNG,
    out::AMDGPU.ROCArray{T},
) where {T<:AbstractFloat}
    Backends._counter_randn_backend_async!(style, rng, out)
    AMDGPU.synchronize()
    return out
end
@inline function _prepared_randn_frame_noise!(
    rng::Backends._PreparedCounterRNG,
    out::AMDGPU.ROCArray{T,N},
) where {T<:AbstractFloat,N}
    Backends.randn_backend_async!(Backends.execution_style(out), rng, out)
    return out
end
function AdaptiveOpticsSim.Detectors._randn_frame_noise!(
    ::AdaptiveOpticsSim.Detectors.DetectorHostMirrorStrategy,
    det::AdaptiveOpticsSim.Detectors.Detector,
    rng::Backends._PreparedCounterRNG,
    out::AMDGPU.ROCArray{T,2},
) where {T<:AbstractFloat}
    return _prepared_randn_frame_noise!(rng, out)
end
function AdaptiveOpticsSim.Detectors._randn_frame_noise!(
    ::AdaptiveOpticsSim.Detectors.DetectorHostMirrorStrategy,
    det::AdaptiveOpticsSim.Detectors.Detector,
    rng::Backends._PreparedCounterRNG,
    out::AMDGPU.ROCArray{T,3},
) where {T<:AbstractFloat}
    return _prepared_randn_frame_noise!(rng, out)
end
function AdaptiveOpticsSim.Detectors._randn_frame_noise!(
    ::AdaptiveOpticsSim.Detectors.DetectorHostMirrorStrategy,
    det::AdaptiveOpticsSim.Detectors.Detector,
    rng::AbstractRNG,
    out::AMDGPU.ROCArray{T,2},
) where {T<:AbstractFloat}
    Backends.randn_backend!(rng, out)
    return out
end
function AdaptiveOpticsSim.Detectors._randn_frame_noise!(
    ::AdaptiveOpticsSim.Detectors.DetectorHostMirrorStrategy,
    det::AdaptiveOpticsSim.Detectors.Detector,
    rng::AbstractRNG,
    cube::AMDGPU.ROCArray{T,3},
) where {T<:AbstractFloat}
    Backends.randn_backend!(rng, cube)
    return cube
end
function AdaptiveOpticsSim.Detectors._poisson_noise_frame!(
    ::AdaptiveOpticsSim.Detectors.DetectorHostMirrorStrategy,
    det::AdaptiveOpticsSim.Detectors.Detector,
    rng::AbstractRNG,
    img::AMDGPU.ROCArray{T,2},
) where {T<:AbstractFloat}
    host = AdaptiveOpticsSim.Detectors.detector_host_frame!(det, img)
    Backends._poisson_noise!(Backends.ScalarCPUStyle(), rng, host)
    copyto!(img, host)
    return img
end
@inline function _prepared_poisson_noise_frame!(
    rng::Backends._PreparedCounterRNG,
    img::AMDGPU.ROCArray{T,N},
) where {T<:AbstractFloat,N}
    Backends.poisson_noise_async!(Backends.execution_style(img), rng, img)
    return img
end
function AdaptiveOpticsSim.Detectors._poisson_noise_frame!(
    ::AdaptiveOpticsSim.Detectors.DetectorHostMirrorStrategy,
    det::AdaptiveOpticsSim.Detectors.Detector,
    rng::Backends._PreparedCounterRNG,
    img::AMDGPU.ROCArray{T,2},
) where {T<:AbstractFloat}
    return _prepared_poisson_noise_frame!(rng, img)
end
function AdaptiveOpticsSim.Detectors._poisson_noise_frame!(
    ::AdaptiveOpticsSim.Detectors.DetectorHostMirrorStrategy,
    det::AdaptiveOpticsSim.Detectors.Detector,
    rng::AbstractRNG,
    cube::AMDGPU.ROCArray{T,3},
) where {T<:AbstractFloat}
    host = AdaptiveOpticsSim.Detectors.detector_host_cube!(det, cube)
    Backends._poisson_noise!(Backends.ScalarCPUStyle(), rng, host)
    copyto!(cube, host)
    return cube
end
function AdaptiveOpticsSim.Detectors._poisson_noise_frame!(
    ::AdaptiveOpticsSim.Detectors.DetectorHostMirrorStrategy,
    det::AdaptiveOpticsSim.Detectors.Detector,
    rng::Backends._PreparedCounterRNG,
    img::AMDGPU.ROCArray{T,3},
) where {T<:AbstractFloat}
    return _prepared_poisson_noise_frame!(rng, img)
end
function AdaptiveOpticsSim.Atmospheres.randn_phase_noise!(rng::AbstractRNG, out::AMDGPU.ROCArray{T,2}, host::Matrix{T}) where {T<:AbstractFloat}
    if size(host) != size(out)
        host = Matrix{T}(undef, size(out)...)
    end
    randn!(rng, host)
    copyto!(out, host)
    return host
end
function AdaptiveOpticsSim.Atmospheres.randn_phase_noise!(
    rng::Backends._PreparedCounterRNG,
    out::AMDGPU.ROCArray{T,2},
    host::Matrix{T},
) where {T<:AbstractFloat}
    Backends.randn_backend_async!(Backends.execution_style(out), rng, out)
    return host
end
function AdaptiveOpticsSim.Atmospheres._fill_phase_psd!(
    ::Backends.AcceleratorStyle{<:AMDGPU.ROCBackend},
    psd::AMDGPU.ROCArray{T,2},
    freqs::AMDGPU.ROCArray{T,1},
    coeff::T,
    inv_L0_sq::T,
    exponent::T,
    inv_fm_sq::T,
    n::Int,
) where {T<:AbstractFloat}
    host_psd = Matrix{T}(undef, size(psd))
    AdaptiveOpticsSim.Atmospheres._fill_phase_psd!(Backends.ScalarCPUStyle(), host_psd,
        Array(freqs), coeff, inv_L0_sq, exponent, inv_fm_sq, n)
    copyto!(psd, host_psd)
    return psd
end

# AMDGPU 2.7/GPUCompiler currently fails IR validation for the variable-trip
# KernelAbstractions slope kernels on gfx1030. Keep these backend-specific
# fallbacks explicit so other accelerator backends retain the device kernels.
function WavefrontSensors._geometric_slopes!(
    ::Backends.AcceleratorStyle{<:AMDGPU.ROCBackend},
    slopes::AMDGPU.ROCArray{T,1},
    opd::AMDGPU.ROCArray{T,2},
    valid_mask::AMDGPU.ROCArray{Bool,2},
    sub::Int,
    n_sub::Int,
    offset::Int,
) where {T<:AbstractFloat}
    host_slopes = Vector{T}(undef, length(slopes))
    WavefrontSensors._geometric_slopes!(Backends.ScalarCPUStyle(),
        host_slopes, Array(opd), Array(valid_mask), sub, n_sub, offset)
    copyto!(slopes, host_slopes)
    return slopes
end

function WavefrontSensors._edge_geometric_slopes!(
    ::Backends.AcceleratorStyle{<:AMDGPU.ROCBackend},
    slopes::AMDGPU.ROCArray{T,1},
    opd::AMDGPU.ROCArray{T,2},
    valid_mask::AMDGPU.ROCArray{Bool,2},
    edge_mask::AMDGPU.ROCArray{Bool,2},
    sub::Int,
    n_sub::Int,
    offset::Int,
) where {T<:AbstractFloat}
    host_slopes = Vector{T}(undef, length(slopes))
    WavefrontSensors._edge_geometric_slopes!(Backends.ScalarCPUStyle(),
        host_slopes, Array(opd), Array(valid_mask), Array(edge_mask), sub,
        n_sub, offset)
    copyto!(slopes, host_slopes)
    return slopes
end

Backends.backend_matmul(A::AMDGPU.ROCArray{T,2}, B::AMDGPU.ROCArray{T,2}) where {T<:AbstractFloat} =
    AMDGPU.rocBLAS.gemm('N', 'N', A, B)
Backends.backend_matmul_transpose_right(A::AMDGPU.ROCArray{T,2}, B::AMDGPU.ROCArray{T,2}) where {T<:AbstractFloat} =
    AMDGPU.rocBLAS.gemm('N', 'T', A, B)

function dense_copy_to_roc(A::AbstractMatrix{T}) where {T<:AbstractFloat}
    out = AMDGPU.ROCArray{T}(undef, size(A)...)
    copyto!(out, A)
    return out
end

function dense_host_matrix(A::SubArray{T,2,<:AMDGPU.ROCArray}) where {T<:AbstractFloat}
    host_parent = Array(parent(A))
    return Matrix(@view host_parent[parentindices(A)...])
end

dense_copy_to_roc(A::SubArray{T,2,<:AMDGPU.ROCArray}) where {T<:AbstractFloat} =
    AMDGPU.ROCArray(dense_host_matrix(A))

copy_dense_to_roc!(dest::AMDGPU.ROCArray, src::AMDGPU.ROCArray) = copyto!(dest, src)
copy_dense_to_roc!(dest::AMDGPU.ROCArray, src::SubArray{T,2,<:AMDGPU.ROCArray}) where {T<:AbstractFloat} =
    copyto!(dest, dense_host_matrix(src))
copy_dense_to_roc!(dest::AMDGPU.ROCArray, src::AbstractMatrix) = copyto!(dest, src)

function roc_svd(A::AMDGPU.ROCArray{T,2}) where {T<:AbstractFloat}
    F = copy(A)
    U, S, Vt = AMDGPU.rocSOLVER.gesvd!('S', 'S', F)
    return (; U, S, Vt, s_host=Calibration.singular_values_host(S))
end

# Compile host preparation by buffer type. The declarations below contain
# only scalar settings. No device, FFT plan or live graph is needed.
if Base.generating_output()
    let plane = Base.promote_op(AMDGPU.ROCMatrix{Float32}, UndefInitializer, Int, Int)
        if isconcretetype(plane)
            target = Backends.AcceleratorComputeDevice{Backends.AMDGPUBackend,Int}
            atmosphere = AOG.multilayer_atmosphere_opd_node(:screen;
                resolution=32, telescope_diameter_m=1, r0=0.15,
                reference_wavelength_m=5e-7, fractional_cn2=(1.0,), wind_speed=(5.0,),
                wind_direction_deg=(0.0,), altitude=(0.0,), layer_ids=(:ground,),
                atmosphere_step=0.001, rng_seed=1, atmosphere_opd_schema="opd")
            pyramid = AOG.pyramid_rate_node(:sensor; resolution=32,
                telescope_diameter_m=1, pupil_samples=8, source_wavelength_m=5e-7,
                source_photon_irradiance_m2_s=1, opd_schema="opd", photon_rate_schema="rate")
            detector = AOG.emccd_acquisition_node(:camera; rows=32, columns=32,
                normalized_pupil_sampling=1/8, wavelength_m=5e-7, exposure_duration_s=0.001,
                quantum_efficiency=0.8, rng_seed=2, readout_noise=true, readout_noise_e=1,
                photon_rate_schema="rate", frame_schema="frame")
            rate = NamedTuple{(:photon_rate,),Tuple{plane}}
            for (node, inputs, outputs) in (
                (atmosphere, NamedTuple{(),Tuple{}}, NamedTuple{(:atmosphere_opd,),Tuple{plane}}),
                (pyramid, NamedTuple{(:opd,),Tuple{plane}}, rate),
                (detector, rate, NamedTuple{(:frame,),Tuple{plane}}),
            )
                precompile(AOG.prepare_graph_node, (Type{AOG._node_type(node)},
                    typeof(node.config), typeof(node.props), inputs, outputs, typeof((;)), target))
            end
        end
    end
end

end
