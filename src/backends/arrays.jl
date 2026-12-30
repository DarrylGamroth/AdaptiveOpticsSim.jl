# Array-backend, compute-device, FFT, and kernel-execution implementation.
abstract type AbstractExecutionStyle end

"""
Base type for array backend selectors. A selector describes a family of arrays, not a
particular device.
"""
abstract type AbstractArrayBackend end
abstract type AbstractGPUBackendTag end
abstract type AbstractGPUPrecisionPolicy end

"""Select host arrays and CPU execution."""
struct CPUBackend <: AbstractArrayBackend end
"""Select CUDA array operations. Load CUDA.jl to activate the extension."""
struct CUDABackend <: AbstractArrayBackend end
"""Select Metal array operations for supported kernels through Metal.jl."""
struct MetalBackend <: AbstractArrayBackend end
"""Select AMDGPU array operations. Load AMDGPU.jl to activate the extension."""
struct AMDGPUBackend <: AbstractArrayBackend end

struct CUDABackendTag <: AbstractGPUBackendTag end
struct MetalBackendTag <: AbstractGPUBackendTag end
struct AMDGPUBackendTag <: AbstractGPUBackendTag end

struct UnifiedGPUPrecision{T<:AbstractFloat} <: AbstractGPUPrecisionPolicy end
struct SplitGPUPrecision{RT<:AbstractFloat,BT<:AbstractFloat} <: AbstractGPUPrecisionPolicy end

UnifiedGPUPrecision(::Type{T}) where {T<:AbstractFloat} = UnifiedGPUPrecision{T}()
SplitGPUPrecision(::Type{RT}, ::Type{BT}) where {RT<:AbstractFloat,BT<:AbstractFloat} = SplitGPUPrecision{RT,BT}()

struct ScalarCPUStyle <: AbstractExecutionStyle end

struct AcceleratorStyle{B<:KernelAbstractions.Backend} <: AbstractExecutionStyle
    backend::B
end

struct KernelLaunchPhase{S<:AbstractExecutionStyle}
    style::S
end

#
# Prepared single-owner execution contexts
#
"""
    _AbstractPreparedDeviceExecutionContext

Internal extension interface for one prepared owner's exact compute-device and
stream context. Implementations define
`compute_device`,
`_with_prepared_device_execution_context`, and
`_synchronize_context!`. Context entry must restore
the caller's prior device and stream after normal return or failure. One
context is externally serialized; nested entry may be supported, but concurrent
ownership is not promised. Unsupported devices fail with a structured
`ComputeDeviceError` or `InvalidConfiguration` during preparation.
"""
abstract type _AbstractPreparedDeviceExecutionContext end

# The public default-storage alias selects host storage across Julia versions.
# DenseVector alone is insufficient: it also admits accelerator arrays.
const _HostFixedSizeArray = Union{
    FixedSizeArrayDefault,
    FixedSizeArray{T,N,Vector{T}} where {T,N},
}

execution_style(::BitArray) = ScalarCPUStyle()
execution_style(A::AbstractArray) = execution_style(KernelAbstractions.get_backend(A))
execution_style(::_HostFixedSizeArray) = ScalarCPUStyle()
execution_style(::KernelAbstractions.CPU) = ScalarCPUStyle()
execution_style(backend::KernelAbstractions.Backend) = AcceleratorStyle(backend)
@inline use_host_build_algebra(::ScalarCPUStyle) = true
@inline use_host_build_algebra(::AcceleratorStyle) = false
host_array(A::AbstractArray) = host_array(execution_style(A), A)
host_array(::ScalarCPUStyle, A::AbstractArray) = A
host_array(::AcceleratorStyle, A::AbstractArray) = Array(A)

gpu_backend_loaded(::Type{<:AbstractGPUBackendTag}) = false

gpu_backend_array_type(::Type{<:AbstractGPUBackendTag}) = nothing

gpu_backend_name(::Type) = nothing

array_backend_type(::CPUBackend) = Array

function _require_gpu_array_backend(::Type{B}, label::AbstractString) where {B<:AbstractGPUBackendTag}
    backend = gpu_backend_array_type(B)
    isnothing(backend) && throw(InvalidConfiguration("$(label) is unavailable because the corresponding GPU backend extension is not loaded"))
    return backend
end

array_backend_type(::CUDABackend) = _require_gpu_array_backend(CUDABackendTag, "CUDABackend()")
array_backend_type(::MetalBackend) = _require_gpu_array_backend(MetalBackendTag, "MetalBackend()")
array_backend_type(::AMDGPUBackend) = _require_gpu_array_backend(AMDGPUBackendTag, "AMDGPUBackend()")
resolve_array_backend(backend::AbstractArrayBackend) = array_backend_type(backend)

array_backend_selector(::Type{<:Array}) = CPUBackend()
array_backend_selector(::Type{<:BitArray}) = CPUBackend()
array_backend_selector(::Type{<:_HostFixedSizeArray}) = CPUBackend()
@inline array_backend_selector(
    ::Type{<:SubArray{T,N,P}}) where {T,N,P<:AbstractArray} =
    array_backend_selector(P)
@inline array_backend_selector(
    ::Type{<:Base.ReshapedArray{T,N,P}}) where {T,N,P<:AbstractArray} =
    array_backend_selector(P)
@inline array_backend_selector(
    ::Type{<:Base.ReinterpretArray{T,N,S,P}}) where {
        T,N,S,P<:AbstractArray,
    } = array_backend_selector(P)
@inline array_backend_selector(
    ::Type{<:PermutedDimsArray{T,N,Perm,IPerm,P}}) where {
        T,N,Perm,IPerm,P<:AbstractArray,
    } = array_backend_selector(P)
@inline array_backend_selector(
    ::Type{<:Transpose{T,P}}) where {T,P<:AbstractArray} =
    array_backend_selector(P)
@inline array_backend_selector(
    ::Type{<:Adjoint{T,P}}) where {T,P<:AbstractArray} =
    array_backend_selector(P)
array_backend_selector(::Type{<:AbstractArray}) =
    throw(InvalidConfiguration("no semantic backend selector is registered for the array storage type"))

# Internal normalization helpers used by constructor chaining after a backend has
# already been resolved to a semantic selector or array container type. Public
# API should prefer the semantic selector surface and call `resolve_array_backend`
# directly.
_resolve_backend_selector(backend::AbstractArrayBackend) = backend
_resolve_backend_selector(backend::Type{<:AbstractArray}) = array_backend_selector(backend)
_resolve_array_backend(backend::AbstractArrayBackend) = array_backend_type(backend)
_resolve_array_backend(backend::Type{<:AbstractArray}) = backend

"""
Return the array backend selector of a supported array or simulation object. Use
`compute_device` when device identity also matters.
"""
backend(backend::AbstractArrayBackend) = backend
backend(A::AbstractArray) = array_backend_selector(typeof(A))
backend(::_HostFixedSizeArray) = CPUBackend()
@inline backend(A::SubArray) = backend(parent(A))
@inline backend(A::Base.ReshapedArray) = backend(parent(A))
@inline backend(A::Base.ReinterpretArray) = backend(parent(A))
@inline backend(A::PermutedDimsArray) = backend(parent(A))
@inline backend(A::Transpose) = backend(parent(A))
@inline backend(A::Adjoint) = backend(parent(A))
backend_type(x) = typeof(backend(x))

"""
Concrete compute-device identity for array storage.

This is distinct from `AbstractArrayBackend`, which identifies a software
backend family rather than one host or accelerator device.
"""
abstract type AbstractComputeDevice end

"""Failure to inspect, select, or allocate on one exact compute device."""
struct ComputeDeviceError{D<:AbstractComputeDevice} <:
    AbstractAdaptiveOpticsSimError
    operation::Symbol
    reason::Symbol
    device::D
    msg::String
end

"""Cold runtime-availability result for one exact compute device."""
abstract type AbstractComputeDeviceAvailability end

"""The backend runtime can currently address the exact compute device."""
struct ComputeDeviceAvailable <: AbstractComputeDeviceAvailability end

"""The exact compute device is unavailable for the structured `reason`."""
struct ComputeDeviceUnavailable <: AbstractComputeDeviceAvailability
    reason::Symbol
end

"""The host compute device used by ordinary CPU array storage."""
struct HostComputeDevice <: AbstractComputeDevice end

struct _HostPreparedDeviceExecutionContext <:
    _AbstractPreparedDeviceExecutionContext
    device::HostComputeDevice
end

@inline _require_accelerator_backend(backend::AbstractArrayBackend) = backend
function _require_accelerator_backend(::CPUBackend)
    throw(InvalidConfiguration(
        "an accelerator compute device cannot use the CPU backend family"))
end

"""
One concrete accelerator, qualified by its semantic array-backend family.

`identifier` is supplied by the owning backend extension and is meaningful
within that backend runtime. It must distinguish simultaneously addressable
devices in one process.
"""
struct AcceleratorComputeDevice{
    B<:AbstractArrayBackend,I,
} <: AbstractComputeDevice
    backend::B
    identifier::I

    @inline function AcceleratorComputeDevice(
        backend::B,
        identifier::I,
    ) where {B<:AbstractArrayBackend,I}
        _require_accelerator_backend(backend)
        isnothing(identifier) && throw(InvalidConfiguration(
            "an accelerator compute device requires a concrete identifier"))
        isbitstype(I) || throw(InvalidConfiguration(
            "an accelerator compute-device identifier must be an isbits value"))
        return new{B,I}(backend, identifier)
    end
end

"""
Return the execution device associated with storage or a prepared graph. This query
does not copy data.
"""
@inline compute_device(storage::AbstractArray) =
    compute_device(execution_style(storage), storage)
@inline compute_device(::_HostFixedSizeArray) = HostComputeDevice()
@inline compute_device(storage::SubArray) =
    compute_device(parent(storage))
@inline compute_device(storage::Base.ReshapedArray) =
    compute_device(parent(storage))
@inline compute_device(storage::Base.ReinterpretArray) =
    compute_device(parent(storage))
@inline compute_device(storage::PermutedDimsArray) =
    compute_device(parent(storage))
@inline compute_device(storage::Transpose) =
    compute_device(parent(storage))
@inline compute_device(storage::Adjoint) =
    compute_device(parent(storage))
"""Return the backend-specific device identifier, or `nothing` for host storage."""
@inline compute_device_identifier(::AbstractArray) = nothing
@inline compute_device_identifier(::_HostFixedSizeArray) = nothing
@inline compute_device_identifier(storage::SubArray) =
    compute_device_identifier(parent(storage))
@inline compute_device_identifier(storage::Base.ReshapedArray) =
    compute_device_identifier(parent(storage))
@inline compute_device_identifier(storage::Base.ReinterpretArray) =
    compute_device_identifier(parent(storage))
@inline compute_device_identifier(storage::PermutedDimsArray) =
    compute_device_identifier(parent(storage))
@inline compute_device_identifier(storage::Transpose) =
    compute_device_identifier(parent(storage))
@inline compute_device_identifier(storage::Adjoint) =
    compute_device_identifier(parent(storage))
@inline compute_device(::ScalarCPUStyle, ::AbstractArray) = HostComputeDevice()
@inline compute_device(::AcceleratorStyle, storage::AbstractArray) =
    AcceleratorComputeDevice(backend(storage),
        compute_device_identifier(storage))
"""Return the array backend selector associated with a compute device."""
@inline compute_device_backend(::HostComputeDevice) = CPUBackend()
@inline compute_device_backend(device::AcceleratorComputeDevice) =
    device.backend
@inline compute_device_identifier(::HostComputeDevice) = nothing
@inline compute_device_identifier(device::AcceleratorComputeDevice) =
    device.identifier

"""
Query whether a compute device is available and return a status for
`compute_device_is_available` and `compute_device_unavailable_reason`.
"""
@inline compute_device_availability(::HostComputeDevice) =
    ComputeDeviceAvailable()
@inline compute_device_availability(::AcceleratorComputeDevice) =
    ComputeDeviceUnavailable(:exact_device_selection_unavailable)

function _accelerator_availability(functional, device, id::Integer, first_id)
    identifier = try
        Int(id)
    catch
        return ComputeDeviceUnavailable(:invalid_device_identifier)
    end
    identifier >= first_id || return ComputeDeviceUnavailable(:invalid_device_identifier)
    functional() || return ComputeDeviceUnavailable(:backend_runtime_unavailable)
    try
        device(identifier)
    catch
        return ComputeDeviceUnavailable(:device_unavailable)
    end
    return ComputeDeviceAvailable()
end

_accelerator_availability(functional, device, id, first_id) =
    ComputeDeviceUnavailable(:invalid_device_identifier)

"""
Return whether the result of `compute_device_availability` indicates an available
device.
"""
function compute_device_is_available(::ComputeDeviceAvailable)
    return true
end

function compute_device_is_available(::ComputeDeviceUnavailable)
    return false
end
"""Return the reason recorded by a device availability check, or `nothing` on success."""
@inline compute_device_unavailable_reason(::ComputeDeviceAvailable) = nothing
@inline compute_device_unavailable_reason(
    availability::ComputeDeviceUnavailable,
) = availability.reason

@noinline function _throw_compute_device_error(
    operation::Symbol,
    reason::Symbol,
    device::D,
    detail::AbstractString,
) where {D<:AbstractComputeDevice}
    throw(ComputeDeviceError(
        operation,
        reason,
        device,
        "cannot $(operation) exact compute device $(device): $(detail)",
    ))
end

@inline _with_compute_device(f::F, ::HostComputeDevice) where {F} = f()

function _with_compute_device(
    ::F,
    device::AcceleratorComputeDevice,
) where {F}
    _throw_compute_device_error(
        :select,
        :exact_device_selection_unavailable,
        device,
        "the owning backend extension does not provide exact device selection",
    )
end

@inline function _prepare_device_execution_context(storage::AbstractArray)
    return _prepare_device_execution_context(execution_style(storage),
        storage)
end

@inline _prepare_device_execution_context(device::HostComputeDevice) =
    _HostPreparedDeviceExecutionContext(device)

function _prepare_device_execution_context(
    device::AcceleratorComputeDevice,
)
    _throw_compute_device_error(
        :prepare_context,
        :exact_device_selection_unavailable,
        device,
        "the owning backend extension does not provide an exact-device context",
    )
end

@inline function _prepare_device_execution_context(
    ::ScalarCPUStyle,
    storage::AbstractArray,
)
    return _HostPreparedDeviceExecutionContext(compute_device(storage))
end

function _prepare_device_execution_context(
    ::AcceleratorStyle,
    storage::AbstractArray,
)
    throw(InvalidConfiguration(
        "the accelerator storage type $(typeof(storage)) does not provide " *
        "a prepared device execution context"))
end

@inline compute_device(
    context::_HostPreparedDeviceExecutionContext,
) = context.device

@inline function _with_prepared_device_execution_context(
    f::F,
    ::_HostPreparedDeviceExecutionContext,
) where {F}
    return f()
end

@inline _synchronize_context!(
    ::_HostPreparedDeviceExecutionContext,
) = nothing

@inline function _check_prepared_copy_shape(destination, source, backend_name)
    size(destination) == size(source) || throw(DimensionMismatchError(
        "prepared $backend_name host copies require equal array shapes"))
    return nothing
end

# The caller enters the prepared context and owns completion and buffer lifetime.
# Backends may enqueue a copy without the array API's additional host waits.
@inline function _copy_prepared_device_buffer!(
    ::_AbstractPreparedDeviceExecutionContext, destination, source,
)
    return copyto!(destination, source)
end

# Backends may retain the stream on which a prepared node owns its output.
_current_device_execution_context(storage) = nothing

_read_prepared_device_buffer!(::Nothing, destination, source) = copyto!(destination, source)

function _read_prepared_device_buffer!(context::_AbstractPreparedDeviceExecutionContext,
        destination, source)
    GC.@preserve destination source begin
        _with_prepared_device_execution_context(context) do
            try
                _copy_prepared_device_buffer!(context, destination, source)
            finally
                _synchronize_context_blocking!(context)
            end
        end
    end
    return destination
end

# Captured execution may select a backend completion path that avoids host-side
# event/task bookkeeping. The default preserves ordinary stream semantics;
# accelerator extensions may specialize this only for capture-qualified work,
# which cannot depend on device host callbacks.
@inline function _synchronize_context_blocking!(
    context::_AbstractPreparedDeviceExecutionContext,
)
    _synchronize_context!(context)
    return nothing
end

#
# Prepared same-device stream dependencies
#
# A prepared event is an accelerator command-ordering primitive, not a host
# completion notification. Recording publishes all earlier work on one retained
# context stream. Waiting inserts a dependency into another retained context
# stream on the same exact device without blocking the host. Implementations
# must allocate their event storage during preparation and reuse it on every
# graph step.
#
struct _HostPreparedDeviceExecutionEvent end

@inline _prepare_device_execution_event(
    ::_HostPreparedDeviceExecutionContext,
) = _HostPreparedDeviceExecutionEvent()

@inline _record_prepared_device_execution_event!(
    ::_HostPreparedDeviceExecutionEvent,
    ::_HostPreparedDeviceExecutionContext,
) = nothing

@inline _wait_prepared_device_execution_event!(
    ::_HostPreparedDeviceExecutionEvent,
    ::_HostPreparedDeviceExecutionContext,
) = nothing

function _prepare_device_execution_event(
    context::_AbstractPreparedDeviceExecutionContext,
)
    throw(InvalidConfiguration(
        "prepared execution context $(typeof(context)) does not support " *
        "same-device stream dependency events",
    ))
end

function _record_prepared_device_execution_event!(event, context)
    throw(InvalidConfiguration(
        "prepared execution event $(typeof(event)) cannot be recorded on " *
        "context $(typeof(context))",
    ))
end

function _wait_prepared_device_execution_event!(event, context)
    throw(InvalidConfiguration(
        "prepared execution context $(typeof(context)) cannot wait on " *
        "event $(typeof(event))",
    ))
end

#
# Prepared accelerator command graphs
#
# Device-command-graph capture is deliberately an opt-in extension seam. The
# callback must enqueue only fixed-address work on the retained context stream;
# it must not synchronize, allocate dynamic execution storage, query device
# results, or mutate host-side scientific state. Julia compilation and backend
# recording are cold work and may allocate host bookkeeping. Backend extensions
# retain both the native graph and executable handles in one concrete owner.
#
# Compose fixed-storage captures. Each stage runs its checks, then selects
# one of two child sequences from the bitwise OR of the device flags.
_supports_conditional_graphs(context) = false
function _capture_conditional_graph end

function _capture_prepared_device_graph(
    ::F,
    context::_AbstractPreparedDeviceExecutionContext,
) where {F}
    throw(InvalidConfiguration(
        "prepared execution context $(typeof(context)) does not support " *
        "device-command-graph capture",
    ))
end

# Kernel-only helpers need no library handle or cuBLAS workspace. Backends may
# specialize this cold capture seam while retaining the same launch protocol.
_capture_prepared_device_kernel_graph(f, context) =
    _capture_prepared_device_graph(f, context)

# Captured helper commands retain raw device addresses. Backends must restore
# their public array stream-ownership protocol before replaying those commands.
function _launch_prepared_device_graph!(captured,
        context::_AbstractPreparedDeviceExecutionContext,arrays::Tuple)
    throw(InvalidConfiguration("prepared device graph array ownership is unsupported for $(typeof(context))"))
end

function _launch_prepared_device_graph!(
    captured,
    context::_AbstractPreparedDeviceExecutionContext,
)
    throw(InvalidConfiguration(
        "captured device graph $(typeof(captured)) cannot launch on " *
        "prepared execution context $(typeof(context))",
    ))
end

@inline function same_backend(x, y)
    return backend_type(x) === backend_type(y)
end

@inline function same_backend(x, y, z, rest...)
    return same_backend(x, y) && same_backend(x, z) && all(arg -> same_backend(x, arg), rest)
end

@inline _first_composed_backend(::Tuple{}) = nothing

@inline function _first_composed_backend(xs::Tuple)
    value = first(xs)
    return isnothing(value) ? _first_composed_backend(Base.tail(xs)) :
        backend(value)
end

@inline _require_backend_matches!(ref, ::Tuple{}) = ref

@inline function _require_backend_matches!(ref, xs::Tuple)
    value = first(xs)
    if !isnothing(value)
        candidate = backend(value)
        typeof(candidate) === typeof(ref) || throw(InvalidConfiguration(
            "all composed objects in a simulation path must share the same backend; got $(typeof(ref)) and $(typeof(candidate))"))
    end
    return _require_backend_matches!(ref, Base.tail(xs))
end

@inline function require_same_backend(xs...)
    values = xs
    ref = _first_composed_backend(values)
    isnothing(ref) && return CPUBackend()
    return _require_backend_matches!(ref, values)
end

gpu_runtime_type(::UnifiedGPUPrecision{T}) where {T<:AbstractFloat} = T
gpu_build_type(::UnifiedGPUPrecision{T}) where {T<:AbstractFloat} = T
gpu_runtime_type(::SplitGPUPrecision{RT,BT}) where {RT<:AbstractFloat,BT<:AbstractFloat} = RT
gpu_build_type(::SplitGPUPrecision{RT,BT}) where {RT<:AbstractFloat,BT<:AbstractFloat} = BT

default_gpu_precision_policy(::Type{<:AbstractGPUBackendTag}) = SplitGPUPrecision(Float32, Float32)
high_accuracy_gpu_precision_policy(::Type{<:AbstractGPUBackendTag}) = SplitGPUPrecision(Float32, Float64)

disable_scalar_backend!(::Type{<:AbstractGPUBackendTag}) = nothing
backend_rand(::Type{<:AbstractGPUBackendTag}, ::Type, dims::Vararg{Int}) = error("GPU backend random generation is not available")
backend_randn(::Type{<:AbstractGPUBackendTag}, ::Type, dims::Vararg{Int}) = error("GPU backend normal random generation is not available")
backend_zeros(::Type{<:AbstractGPUBackendTag}, ::Type, dims::Vararg{Int}) = error("GPU backend zeros allocation is not available")
backend_fill(::Type{<:AbstractGPUBackendTag}, value, dims::Vararg{Int}) = error("GPU backend fill allocation is not available")

function available_gpu_backends()
    out = DataType[]
    gpu_backend_loaded(CUDABackendTag) && push!(out, CUDABackendTag)
    gpu_backend_loaded(MetalBackendTag) && push!(out, MetalBackendTag)
    gpu_backend_loaded(AMDGPUBackendTag) && push!(out, AMDGPUBackendTag)
    return Tuple(out)
end

allocate_array(backend, ::Type{T}, dims::Vararg{Int,N}) where {T,N} =
    _resolve_array_backend(backend){T}(undef, dims...)

"""
Allocate uninitialized array storage on one exact compute device.

This is a preparation-time backend extension seam. The owning extension must
select the requested device, restore the caller's previous device context, and
return storage whose reported `compute_device` exactly matches `device`.
"""
function allocate_device_array(
    device::AbstractComputeDevice,
    ::Type{T},
    dims::Vararg{Int,N},
) where {T,N}
    return _with_compute_device(device) do
        storage = allocate_array(compute_device_backend(device), T, dims...)
        actual = compute_device(storage)
        actual == device || _throw_compute_device_error(
            :allocate,
            :wrong_device,
            device,
            "backend allocation returned storage on $(actual)",
        )
        return storage
    end
end

const _measure_ffts = ScopedValue(false)

"""
    Backends.with_measured_ffts(f; wisdom_path=nothing)

Run `f()` with measured planning for newly prepared AOS dense complex CPU
FFTs on non-Apple FFTW hosts. Wrap preparation of a reusable model or graph.
This includes propagating Proper optical trains. Plans remain usable outside
the scope. Tasks created inside inherit the
setting. Existing plans, other providers and FFTW thread counts are unchanged.

Supply a trusted local file path to import FFTW.jl wisdom before preparation
and save both precisions after success. A missing file starts a new cache.
The parent directory must exist. Import and write errors propagate. Use one
writer per file and serialize preparation. Imported wisdom affects the whole
process even if preparation fails. Omit the path to avoid file access.

Search uses temporary storage and can be expensive. FFTW retains its usual
process-wide wisdom, so later estimates may reuse measured decompositions.
Neither bitwise reproducibility nor faster execution is guaranteed.
"""
function with_measured_ffts(f; wisdom_path::Union{Nothing,AbstractString}=nothing)
    isnothing(wisdom_path) && return with(f, _measure_ffts => true)
    _native_fftw() || throw(ArgumentError("wisdom requires non-Apple CPU FFTW"))
    path = abspath(wisdom_path)
    if islink(path) || (ispath(path) && !isfile(path))
        throw(ArgumentError("expected a regular wisdom file at $path"))
    end
    isfile(path) && _import_fft_wisdom(path)
    result = with(f, _measure_ffts => true)
    mktemp(dirname(path)) do temp, io
        close(io)
        FFTW.export_wisdom(temp)
        # FFTW.jl's exporter does not report short writes. Check both
        # precisions before replacing the last usable snapshot.
        _import_fft_wisdom(temp)
        Base.rename(temp, path)
    end
    return result
end

_native_fftw() = !Sys.isapple() && FFTW.fftw_provider == "fftw"
_measured_ffts_enabled() = _native_fftw() && _measure_ffts[]

# FFTW.jl 1.10.0 skips fclose on a failed import. Read its two-precision
# format under the same planner lock, with explicit stream ownership.
function _import_fft_wisdom(path)
    open(path, "r") do io
        file = Base.Libc.FILE(io)
        try
            FFTW.@exclusive begin
                double = ccall((:fftw_import_wisdom_from_file, FFTW.libfftw3),
                    Cint, (Ptr{Base.Libc.FILE},), file)
                single = ccall((:fftwf_import_wisdom_from_file, FFTW.libfftw3f),
                    Cint, (Ptr{Base.Libc.FILE},), file)
                double == single == 1 ||
                    throw(ArgumentError("cannot import FFTW wisdom from $path"))
            end
        finally
            close(file)
        end
    end
    return nothing
end

# MEASURE can destroy its input. Plan on disposable storage only when the
# execution array has the same alignment class (including wrapped arrays).
function _plan_cpu_fft!(estimate, measure, buffer, dims)
    _bind_fftw_threading!()
    if _measured_ffts_enabled()
        scratch = similar(buffer)
        if FFTW.alignment_of(scratch) == FFTW.alignment_of(buffer)
            return measure(scratch, dims)
        end
    end
    return estimate(buffer, dims)
end

# Keep the default CPU FFT provider explicit. Optional provider extensions may
# add more-specific methods for ordinary Arrays; accelerator arrays continue to
# use their backend's AbstractFFTs dispatch.
@inline function _plan_fftw_fft!(buffer::StridedArray{T,N}, dims) where {
    T<:Union{ComplexF32,ComplexF64},N}
    return invoke(plan_fft!, Tuple{StridedArray{T,N},Any}, buffer, dims)
end

@inline function _plan_fftw_bfft!(buffer::StridedArray{T,N}, dims) where {
    T<:Union{ComplexF32,ComplexF64},N}
    return invoke(plan_bfft!, Tuple{StridedArray{T,N},Any}, buffer, dims)
end

@inline _fft_region_length(buffer, dim::Integer) = size(buffer, dim)
@inline _fft_region_length(buffer, dims) = prod(size(buffer, dim) for dim in dims)

function plan_fft_backend!(buffer::Array{T,N}) where {
    T<:Union{ComplexF32,ComplexF64},N}
    return plan_fft_backend!(buffer, ntuple(identity, N))
end

function plan_fft_backend!(buffer::Array{T,N}, dims) where {
    T<:Union{ComplexF32,ComplexF64},N}
    return _plan_cpu_fft!(_plan_fftw_fft!, plan_repeated_fft_backend!, buffer, dims)
end

function plan_ifft_backend!(buffer::Array{T,N}) where {
    T<:Union{ComplexF32,ComplexF64},N}
    return plan_ifft_backend!(buffer, ntuple(identity, N))
end

function plan_ifft_backend!(buffer::Array{T,N}, dims) where {
    T<:Union{ComplexF32,ComplexF64},N}
    scale = one(real(T)) / _fft_region_length(buffer, dims)
    return scale * _plan_cpu_fft!(_plan_fftw_bfft!, plan_repeated_bfft_backend!, buffer, dims)
end

function plan_bfft_backend!(buffer::Array{T,N}) where {
    T<:Union{ComplexF32,ComplexF64},N}
    return plan_bfft_backend!(buffer, ntuple(identity, N))
end

function plan_bfft_backend!(buffer::Array{T,N}, dims) where {
    T<:Union{ComplexF32,ComplexF64},N}
    return _plan_cpu_fft!(_plan_fftw_bfft!, plan_repeated_bfft_backend!, buffer, dims)
end

plan_fft_backend!(buffer) = plan_fft!(buffer)
plan_fft_backend!(buffer, dims) = plan_fft!(buffer, dims)
plan_ifft_backend!(buffer) = plan_ifft!(buffer)
plan_ifft_backend!(buffer, dims) = plan_ifft!(buffer, dims)
plan_bfft_backend!(buffer) = plan_bfft!(buffer)
plan_bfft_backend!(buffer, dims) = plan_bfft!(buffer, dims)

# Optical workspaces execute these transforms once or more per simulated
# frame, so the one-time FFTW search cost is repaid over a prepared run. Keep
# this separate from the general planning seam: setup and diagnostic
# transforms should not unexpectedly pay a measured-planning cost. Optional
# Apple and accelerator providers retain their native planning behavior.
function plan_repeated_fft_backend!(buffer::Array{T,N}) where {
    T<:Union{ComplexF32,ComplexF64},N}
    return plan_repeated_fft_backend!(buffer, ntuple(identity, N))
end

function plan_repeated_fft_backend!(
    buffer::Union{Array{T,N},SubArray{T,N,<:Array,<:Tuple,true}}, dims) where {
    T<:Union{ComplexF32,ComplexF64},N}
    Sys.isapple() && return plan_fft_backend!(buffer, dims)
    _bind_fftw_threading!()
    return FFTW.plan_fft!(buffer, dims; flags=FFTW.MEASURE)
end

function plan_repeated_ifft_backend!(buffer::Array{T,N}) where {
    T<:Union{ComplexF32,ComplexF64},N}
    return plan_repeated_ifft_backend!(buffer, ntuple(identity, N))
end

function plan_repeated_ifft_backend!(buffer::Array{T,N}, dims) where {
    T<:Union{ComplexF32,ComplexF64},N}
    Sys.isapple() && return plan_ifft_backend!(buffer, dims)
    _bind_fftw_threading!()
    return FFTW.plan_ifft!(buffer, dims; flags=FFTW.MEASURE)
end

function plan_repeated_bfft_backend!(buffer::Array{T,N}) where {
    T<:Union{ComplexF32,ComplexF64},N}
    return plan_repeated_bfft_backend!(buffer, ntuple(identity, N))
end

function plan_repeated_bfft_backend!(buffer::Array{T,N}, dims) where {
    T<:Union{ComplexF32,ComplexF64},N}
    Sys.isapple() && return plan_bfft_backend!(buffer, dims)
    _bind_fftw_threading!()
    return FFTW.plan_bfft!(buffer, dims; flags=FFTW.MEASURE)
end

plan_repeated_fft_backend!(buffer) = plan_fft_backend!(buffer)
plan_repeated_fft_backend!(buffer, dims) = plan_fft_backend!(buffer, dims)
plan_repeated_ifft_backend!(buffer) = plan_ifft_backend!(buffer)
plan_repeated_ifft_backend!(buffer, dims) = plan_ifft_backend!(buffer, dims)
plan_repeated_bfft_backend!(buffer) = plan_bfft_backend!(buffer)
plan_repeated_bfft_backend!(buffer, dims) = plan_bfft_backend!(buffer, dims)

set_fft_provider_threads!(n::Integer) = FFTW.set_num_threads(n)
execute_fft_plan!(buffer, plan) = (mul!(buffer, plan, buffer); buffer)

# A single-writer workspace may retain backend FFT submission resources.
_prepare_inplace_fft(plan) = plan

"""
    enqueue_fft_plan!(buffer, plan)

Enqueue one prepared in-place FFT on the current backend stream without adding
a completion boundary. The caller owns stream ordering and the eventual
synchronization. Backend extensions may specialize this seam when their
in-place plan API differs from `mul!`.
"""
enqueue_fft_plan!(buffer, plan) = (mul!(buffer, plan, buffer); buffer)

"""
Prepare owned multiplication coefficients `alpha=1`, `beta=0` for one output.
Accelerator extensions may retain device references to these constants so
repeated submission, including graph capture, creates no transient device
storage. The caller retains this concrete owner for the execution lifetime.
"""
function _prepare_mul_coefficients(output::AbstractVecOrMat{T}) where {T<:Number}
    return (; alpha=one(T), beta=zero(T))
end

"""
Enqueue `C = A * B` using prepared coefficients on the caller's current device
and stream. The owning caller validates shapes, element types, devices, and
aliases during preparation and retains the coefficients until completion.
This private seam adds no completion boundary or device-context selection.
"""
@inline function _enqueue_mul!(C, A, B, coefficients)
    return mul!(C, A, B, coefficients.alpha, coefficients.beta)
end

# Julia 1.13's five-argument Float16 matrix fallback boxes its coefficients
# and reconstructed transpose wrappers. Its public seven-argument method
# accepts the existing wrappers directly and preserves prepared submission.
function _enqueue_mul!(
    C::Matrix{Float16},
    A::Matrix{Float16},
    B::Union{
        Matrix{Float16},
        SubArray{Float16,2,<:Matrix{Float16}},
        Transpose{Float16,<:Matrix{Float16}},
        Adjoint{Float16,<:Matrix{Float16}},
    },
    coefficients,
)
    # Retain LinearAlgebra's specialized small-matrix reduction order.
    if size(C) == size(A) == size(B) == (2, 2) ||
            size(C) == size(A) == size(B) == (3, 3)
        return mul!(C, A, B, coefficients.alpha, coefficients.beta)
    end
    return mul!(C, 'N', 'N', A, B, coefficients.alpha, coefficients.beta)
end

backend_matmul(A::AbstractMatrix, B::AbstractMatrix) = A * B
backend_matmul_transpose_right(A::AbstractMatrix, B::AbstractMatrix) = A * transpose(B)

function backend_symmetric_product(A::AbstractMatrix, B::AbstractMatrix)
    tmp = backend_matmul(A, B)
    return backend_matmul_transpose_right(tmp, A)
end

@inline synchronize_backend!(::ScalarCPUStyle) = nothing
@inline synchronize_backend!(style::AcceleratorStyle) = KernelAbstractions.synchronize(style.backend)

@inline begin_kernel_phase(style::AbstractExecutionStyle) = KernelLaunchPhase(style)
@inline finish_kernel_phase!(phase::KernelLaunchPhase) = synchronize_backend!(phase.style)

@inline preferred_workgroupsize(::AcceleratorStyle, ndrange) = nothing
@inline preferred_workgroupsize(::AcceleratorStyle, ndrange::Integer) = min(ndrange, 256)
@inline preferred_workgroupsize(::AcceleratorStyle, ndrange::Tuple{Int,Int}) =
    (min(ndrange[1], 16), min(ndrange[2], 16))
@inline preferred_workgroupsize(::AcceleratorStyle, ndrange::Tuple{Int,Int,Int}) =
    (min(ndrange[1], 8), min(ndrange[2], 8), min(ndrange[3], 4))

@inline function launch_kernel_async!(style::AcceleratorStyle, kernel, args...; ndrange)
    workgroupsize = preferred_workgroupsize(style, ndrange)
    if isnothing(workgroupsize)
        kernel(style.backend)(args...; ndrange=ndrange)
    else
        kernel(style.backend)(args...; ndrange=ndrange, workgroupsize=workgroupsize)
    end
    return nothing
end

# Callers supply only packed arrays on this backend and isbits scalars.
# Backends can track the complete argument set in one launch scope.
@inline function _with_packed_arguments(f::F, args...) where {F}
    f(args...)
    return nothing
end

@kernel function _copy_packed_array_kernel!(destination, source, count::Int)
    index = @index(Global, Linear)
    if index <= count
        @inbounds destination[index] = source[index]
    end
end

@kernel function _scale_packed_array_kernel!(values, scale, count::Int)
    index = @index(Global, Linear)
    if index <= count
        @inbounds values[index] *= scale
    end
end

"""
Queue a same-backend copy between fixed-shape packed arrays without imposing an
accelerator completion boundary. Callers own shape and device admission before
the repeated path.
"""
@inline function copyto_backend_async!(destination, source)
    size(destination) == size(source) || throw(InvalidConfiguration(
        "asynchronous backend copies require equal packed array shapes",
    ))
    destination === source && return destination
    isempty(destination) && return destination
    return _copyto_backend_async!(
        execution_style(destination),
        destination,
        source,
    )
end

@inline function _copyto_backend_async!(
    ::ScalarCPUStyle,
    destination,
    source,
)
    copyto!(destination, source)
    return destination
end

@inline function _copyto_backend_async!(
    style::AcceleratorStyle,
    destination,
    source,
)
    launch_kernel_async!(
        style,
        _copy_packed_array_kernel!,
        destination,
        source,
        length(destination);
        ndrange=length(destination),
    )
    return destination
end

@inline function queue_kernel!(phase::KernelLaunchPhase{<:AcceleratorStyle}, kernel, args...; ndrange)
    launch_kernel_async!(phase.style, kernel, args...; ndrange=ndrange)
    return nothing
end

@inline function launch_kernel!(style::AcceleratorStyle, kernel, args...; ndrange)
    launch_kernel_async!(style, kernel, args...; ndrange=ndrange)
    synchronize_backend!(style)
    return nothing
end

@kernel function clamp_array_kernel!(array, lower, upper, n::Int)
    i = @index(Global, Linear)
    if i <= n
        @inbounds array[i] = clamp(array[i], lower, upper)
    end
end

# A floating upper rail can round to 2^bits. Return the integer endpoint
# directly before any narrowing conversion.
@inline function _rounded_integer(value, lower::T, upper::T) where {T<:Integer}
    rounded = round(value)
    rounded >= upper && return upper
    rounded <= lower && return lower
    return T(rounded)
end

@kernel function integer_output_kernel!(output, input, lower, upper, n::Int, m::Int)
    i, j = @index(Global, NTuple)
    if i <= n && j <= m
        @inbounds output[i, j] = _rounded_integer(input[i, j], lower, upper)
    end
end

function clamp_array!(array::AbstractArray, lower, upper)
    return _clamp_array!(execution_style(array), array, lower, upper)
end

function _clamp_array!(::ScalarCPUStyle, array::AbstractArray, lower, upper)
    clamp!(array, lower, upper)
    return array
end

function _clamp_array!(style::AcceleratorStyle, array::AbstractArray, lower, upper)
    isempty(array) && return array
    launch_kernel!(style, clamp_array_kernel!, array, lower, upper, length(array);
        ndrange=length(array))
    return array
end

function write_integer_output!(output::AbstractMatrix, input::AbstractMatrix)
    return _write_integer_output!(execution_style(output), output, input)
end

function _write_integer_output!(::ScalarCPUStyle, output::AbstractMatrix,
    input::AbstractMatrix, upper=typemax(eltype(output)))
    output_type = eltype(output)
    lower = typemin(output_type)
    @. output = _rounded_integer(input, lower, upper)
    return output
end

function _write_integer_output!(style::AcceleratorStyle, output::AbstractMatrix,
    input::AbstractMatrix, upper=typemax(eltype(output)))
    output_type = eltype(output)
    n, m = size(output)
    launch_kernel!(style, integer_output_kernel!, output, input, typemin(output_type),
        upper, n, m; ndrange=(n, m))
    return output
end
