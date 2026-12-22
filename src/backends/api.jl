export CPUBackend, CUDABackend, AMDGPUBackend, MetalBackend
export AbstractArrayBackend, backend, compute_device

public with_measured_ffts, with_fft_tuning

"""
    Backends.with_fft_tuning(f, CUDABackend())

Run `f()` with CUDA Fresnel FFT tuning during preparation. Compare native
and transposed transforms on private storage, then keep the faster strategy
for each dense device matrix. Existing plans and other backends are unchanged.
Tasks created in the scope inherit the option. Prepare before graph capture.
Tuning temporarily requires both candidate workspaces and trial arrays.
"""
function with_fft_tuning end

public AbstractComputeDevice, HostComputeDevice, AcceleratorComputeDevice
public compute_device_backend, compute_device_identifier
public AbstractComputeDeviceAvailability, ComputeDeviceAvailable
public ComputeDeviceUnavailable, ComputeDeviceError
public compute_device_availability, compute_device_is_available
public compute_device_unavailable_reason, allocate_device_array
