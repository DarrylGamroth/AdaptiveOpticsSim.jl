module AdaptiveOpticsSimMetalExt

import AdaptiveOpticsSim
import AdaptiveOpticsSim: Backends
using Metal

Backends.gpu_backend_loaded(::Type{Backends.MetalBackendTag}) = true
Backends.gpu_backend_array_type(::Type{Backends.MetalBackendTag}) = Metal.MtlArray
Backends.gpu_backend_name(::Type{<:Metal.MtlArray}) = :metal
Backends.array_backend_selector(::Type{<:Metal.MtlArray}) = Backends.MetalBackend()
Backends.backend_rand(::Type{Backends.MetalBackendTag}, ::Type{T}, dims::Vararg{Int}) where {T} = Metal.rand(T, dims...)
Backends.backend_randn(::Type{Backends.MetalBackendTag}, ::Type{T}, dims::Vararg{Int}) where {T} = Metal.randn(T, dims...)
Backends.backend_zeros(::Type{Backends.MetalBackendTag}, ::Type{T}, dims::Vararg{Int}) where {T} = Metal.zeros(T, dims...)
Backends.backend_fill(::Type{Backends.MetalBackendTag}, value, dims::Vararg{Int}) = Metal.fill(value, dims...)
Backends.compute_device_identifier(array::Metal.MtlArray) =
    UInt(pointer(Metal.device(array)))

function _metal_device(device)
    identifier = Backends.compute_device_identifier(device)
    current = Metal.device()
    UInt(pointer(current)) == identifier && return current
    for candidate in Metal.devices()
        UInt(pointer(candidate)) == identifier && return candidate
    end
    return nothing
end

function Backends.compute_device_availability(
    device::Backends.AcceleratorComputeDevice{Backends.MetalBackend},
)
    Metal.functional() || return Backends.ComputeDeviceUnavailable(:backend_runtime_unavailable)
    isnothing(_metal_device(device)) && return Backends.ComputeDeviceUnavailable(:device_unavailable)
    return Backends.ComputeDeviceAvailable()
end

function Backends._with_compute_device(
    f::F, device::Backends.AcceleratorComputeDevice{Backends.MetalBackend},
) where {F}
    selected = _metal_device(device)
    isnothing(selected) && Backends._throw_compute_device_error(:select,
        :device_unavailable, device, "Metal cannot address the requested device")
    current = Metal.device()
    selected == current && return f()
    Metal.device!(selected)
    try
        return f()
    finally
        Metal.device!(current)
    end
end

end
