"""Static graph scheduling and node protocols, independent of scientific adapters."""
module GraphCore

using FixedSizeArrays: FixedSizeVector, FixedSizeVectorDefault
import ...AdaptiveOpticsSim: AdaptiveOpticsSimError
import ...Backends:
    AbstractComputeDevice,
    HostComputeDevice,
    _prepare_device_execution_context,
    _prepare_device_execution_event,
    _capture_prepared_device_graph,
    _launch_prepared_device_graph!,
    _record_prepared_device_execution_event!,
    _synchronize_prepared_device_execution_context!,
    _synchronize_prepared_device_execution_context_blocking!,
    _wait_prepared_device_execution_event!,
    _with_prepared_device_execution_context,
    allocate_device_array,
    array_backend_type,
    compute_device,
    compute_device_backend,
    copyto_backend_async!

include("definitions.jl")
include("interfaces.jl")
include("preparation.jl")
include("boundary_contracts.jl")
include("captured_execution.jl")
include("execution.jl")

end # module GraphCore
