export CPUBackend, CUDABackend, AMDGPUBackend, MetalBackend
export AbstractArrayBackend, backend, compute_device

public configure_fftw_threading!, fftw_threading
public with_measured_ffts, with_fft_tuning, prepare_fft_graph

"""
    Backends.with_fft_tuning(f, CUDABackend(); cache_path=nothing)

Run `f()` with CUDA FFT tuning during preparation. Compare native and
transposed transforms on private storage for Pyramid modulation pairs,
Fresnel pairs and eligible single-writer planes and plane stacks.
Padded Pyramid batches also compare a packed forward transform that skips
zero columns and restores physical axes during intensity accumulation.
Eligible CUDA systems can fuse the focal mask into the forward FFT store.
Include sensor resizing and cloning in the scope to tune replacement
plans. Existing plans and other backends are unchanged.
Tasks created in the scope inherit the option. Prepare before graph capture.
Tuning temporarily requires candidate workspaces and trial arrays.

Supply a trusted file in an existing directory to reuse matching choices
across runs. A hit builds fresh resources for the chosen strategy. A miss
measures eligible strategies and records the result after successful preparation.
Use one writer per file and join child tasks before leaving the scope.
Malformed files raise an error. Without a path each preparation tunes anew.
"""
function with_fft_tuning end

"""
    Backends.prepare_fft_graph(build, replay!, validate, CUDABackend();
        reset! = identity, cache_path=nothing, graph_key="", extra_trials=0)

Choose FFT layouts by timing complete CUDA graph replays. Each `build()`
must prepare and capture the same workload with independent mutable storage,
returning an owner that keeps all graph resources alive. The result is a
freshly built owner. Trial replays never run on it.

`replay!(owner)` must launch one complete graph and wait for completion on
its execution stream. Use deterministic, repeatable graphs or supply a
synchronous `reset!(owner)` to restore inputs, state and RNG before each
replay, outside timing. `validate(owner)` must return true for a correct
result against an independent reference. Never bind live state or external
side effects to a trial.

With a trusted single-writer `cache_path`, supply a stable, nonempty
`graph_key` identifying topology, configuration and input regime. Change it
when these change. Matching hits skip trials and validation. Use a separate
key for each workload. For K distinct FFT keys, compare up to
K + 2 + `extra_trials` native/axis layouts, then one packed substitution
per padded Pyramid key and a second trial when a fused mask store is
available. Set `extra_trials=10` to cover all binary combinations through
four keys. Larger spaces use paired changes after the single-key sweep
unless exhaustive search fits the budget. The default of zero preserves the original
search and cache namespace. Budget for concurrent trial graphs and scratch.
"""
function prepare_fft_graph end

public AbstractComputeDevice, HostComputeDevice, AcceleratorComputeDevice
public compute_device_backend, compute_device_identifier
public AbstractComputeDeviceAvailability, ComputeDeviceAvailable
public ComputeDeviceUnavailable, ComputeDeviceError
public compute_device_availability, compute_device_is_available
public compute_device_unavailable_reason, allocate_device_array
