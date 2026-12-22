export CPUBackend, CUDABackend, AMDGPUBackend, MetalBackend
export AbstractArrayBackend, backend, compute_device

public with_measured_ffts, with_fft_tuning

"""
    Backends.with_fft_tuning(f, CUDABackend(); cache_path=nothing)

Run `f()` with CUDA FFT tuning during preparation. Compare native and
transposed transforms on private storage for Pyramid modulation pairs,
Fresnel pairs and eligible single-writer planes and plane stacks.
Include sensor resizing and cloning in the scope to tune replacement
plans. Existing plans and other backends are unchanged.
Tasks created in the scope inherit the option. Prepare before graph capture.
Tuning temporarily requires both candidate workspaces and trial arrays.

Supply a trusted file in an existing directory to reuse matching choices
across runs. A hit builds fresh resources for the chosen strategy. A miss
measures both strategies and records the result after successful preparation.
Use one writer per file and join child tasks before leaving the scope.
Malformed files raise an error. Without a path each preparation tunes anew.
"""
function with_fft_tuning end

public AbstractComputeDevice, HostComputeDevice, AcceleratorComputeDevice
public compute_device_backend, compute_device_identifier
public AbstractComputeDeviceAvailability, ComputeDeviceAvailable
public ComputeDeviceUnavailable, ComputeDeviceError
public compute_device_availability, compute_device_is_available
public compute_device_unavailable_reason, allocate_device_array
