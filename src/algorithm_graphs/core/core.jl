"""Prepared graph execution and node protocols, independent of scientific adapters."""
module GraphCore

using FixedSizeArrays: FixedSizeVector, FixedSizeVectorDefault
import FFTW
using LinearAlgebra: BLAS
using SHA: sha256
import ...AdaptiveOpticsSim: AbstractAdaptiveOpticsSimError
import ...Backends:
    AbstractComputeDevice,
    HostComputeDevice,
    _check_cpu_workers,
    _check_serial_libraries,
    _measured_ffts_enabled,
    fftw_threading,
    _prepare_device_execution_context,
    _prepare_device_execution_event,
    _capture_prepared_device_graph,
    _launch_prepared_device_graph!,
    _record_prepared_device_execution_event!,
    _synchronize_context!,
    _synchronize_context_blocking!,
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
include("tracing.jl")
include("threaded_execution.jl")
include("ready_execution.jl")
include("captured_execution.jl")
include("execution.jl")
include("graph_costs.jl")
include("cpu_budgets.jl")
include("cpu_replay.jl")
include("reports.jl")

end # module GraphCore
