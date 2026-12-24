# Backend Validation Guide

Status: active

Choose a test by the operation and backend you use. Run the commands from
a source checkout after [installing the project registry](../README.md#installation).
For release checks and optional environments, see the
[release runbook](release-validation-runbook.md). The
[model validity matrix](model-validity-matrix.md) describes what the tests
establish about each optical model.

## Test Selection

Tests are registered in `test/test_selection.jl`.

~~~bash
julia --project=. test/ci/run_selected_tests.jl algorithm-graphs
julia --project=. test/ci/run_selected_tests.jl core
julia --project=. test/ci/run_selected_tests.jl sensors
julia --project=. test/ci/run_selected_tests.jl backends
julia --project=. test/ci/run_selected_tests.jl ka-cpu
julia --threads=4 --project=. test/ci/run_selected_tests.jl grouped-cpu
~~~

The manual `grouped-cpu` job runs the same selector as the local planner.
It exercises the grouped stack kernels in `ka-cpu` and grouped stream
execution in `algorithm-graphs` with four Julia threads.

The CPU `algorithm-graphs` suite and the shared GPU runner compare Fresnel
fields, Fraunhofer fields and focal intensity with
[HCIPy and SPECULA outputs](../test/reference_propagation/README.md).
The [physical replay](../test/physical_replay.jl) checks a moving three-layer
atmosphere, scintillation, unwrapped OPD and absolute sensor rates. Direct
Fourier sums and pixel integrals provide independent sensor references.
The same fixture runs on CPU and in captured accelerator graphs.
The older `test/reference_data_specula` bundle preserves AOS outputs from
scenarios based on SPECULA contracts. Use it to detect changes in AOS.

Bare `Pkg.test()` is the full local CPU composition gate:

~~~bash
JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1   julia --project=. --startup-file=no -e 'using Pkg; Pkg.test()'
~~~

Use the impact planner to see the repository policy for changed paths:

~~~bash
julia --project=. test/ci/impact_planner.jl --path path/to/changed_file.jl
~~~

## CPU Matrix

`ka-cpu` exercises KernelAbstractions CPU kernels and style constraints.
`backend-smoke` exercises an optional backend only when its package was imported
before `AdaptiveOpticsSim` loaded and its device is functional. The dedicated
AMDGPU and CUDA entry points preload their backends so extensions are available
when the shared harness loads. Skipped CPU smoke tests leave hardware
qualification to these dedicated runs.

Set Julia, BLAS, FFT-provider, OpenMP, and vendor math-library thread counts
deliberately. Deterministic evidence uses one thread. Performance evidence must
record the complete thread configuration and avoid nested oversubscription.

Use CUDA for GPU performance benchmarks, profiling and tuning. Use AMDGPU
to verify portability of the same algorithms and execution contracts.
Check numerical correctness, device residency, type stability, capture
where required, and steady-state allocations on both backends.

## Spectral cubes

Use the analytic CPU checks for phase, group delay, channel response and
signed reconstruction. The [CPU benchmark](../benchmarks/spectral_cube.jl)
reports preparation and warmed execution separately for seven paths and 25
channels. The scratch figure excludes input fields and output storage.

~~~sh
julia --threads=1 --project=. test/ci/run_selected_tests.jl spectral-synthesis
julia --threads=1 --project=. benchmarks/spectral_cube.jl
~~~

## Paired calibration validation

The root project resolves AdaptiveOpticsCalibration (AOC) 0.18.9 or later
in the 0.18 series. For the registered dependency, use the normal CPU
selectors. To check a local change to AOC, point a temporary environment
at both checkouts. This example assumes a sibling `AdaptiveOpticsCalibration`
directory.

~~~sh
envdir=$(mktemp -d)
julia --startup-file=no --project="$envdir" -e '
    using Pkg
    Pkg.develop([Pkg.PackageSpec(path=pwd()),
                 Pkg.PackageSpec(path=abspath("../AdaptiveOpticsCalibration"))])
    Pkg.test("AdaptiveOpticsSim"; test_args=["calibration-workflows", "tomography", "optics-ncpa"])
'
~~~

Compare projected and matrix-free actions with an independently assembled
dense model on a small pupil. Check command order and sign, adjoint
identities, off-axis guide geometry and the true residual. Use disturbances
that were excluded from calibration. Verify that the optical state is restored
on success and failure. Separate cold operator construction, retained memory
and warmed application costs. See [calibration methods](api-reference.md#calibration-with-bounded-storage)
and the [operator contracts](maintainer-architecture.md).

## High-contrast optics

Use the CPU selectors for fields, photometry, signed perturbations and
polarization. Run the optional Proper suite for optical train integration.

~~~sh
julia --threads=1 --project=. test/ci/run_selected_tests.jl core-optics high-contrast coronagraphy vector-optics
julia --threads=1 --project=test/proper -e 'using Pkg; Pkg.instantiate()'
julia --threads=1 --project=test/proper test/proper/runtests.jl
~~~

For detector comparisons preserve the pupil sampling, wavelength, field
normalization, pixel integration and exposure time. Compare both the image
and summed flux. For signed perturbations, compare the analytic response
to independent finite differences at several step sizes. Verify adjoints
using the real inner product on complex fields.

## AMDGPU

The maintained local ROCm target is:

~~~bash
julia --project=test/amdgpu --startup-file=no   -e 'using Pkg; Pkg.instantiate()'
julia --project=test/amdgpu --startup-file=no test/runtests_amdgpu.jl
~~~

For detector-only changes:

~~~bash
julia --project=test/amdgpu --startup-file=no test/runtests_amdgpu_detectors.jl
~~~

AMDGPU validation must record the Julia, AMDGPU, ROCm, kernel/driver, and device
versions. Run with scalar indexing disabled. Check output values, exact device
identity, and public completion behavior.

## Local CUDA

Run the CUDA target on the local CUDA host:

~~~bash
julia --project=test/cuda --startup-file=no -e "using Pkg; Pkg.instantiate()"
julia --project=test/cuda --startup-file=no test/runtests_cuda.jl
~~~

For detector-only changes, use `test/runtests_cuda_detectors.jl`. Record Julia,
CUDA.jl, toolkit, driver, and GPU versions. CUDA is manually validated but is
not a continuously available release gate.

The following checks run separately from `test/runtests_cuda.jl`. Choose
the script for the operation under review and start a fresh Julia process
for each. For the two scripts that take a backend argument, use the AMDGPU
project and `amdgpu` on that hardware.

~~~bash
julia --startup-file=no --project=test/cuda test/cuda_spectral_synthesis.jl
julia --startup-file=no --project=test/cuda test/cuda_second_order_response.jl
julia --startup-file=no --project=test/cuda test/test_detector_frame_layout_gpu.jl cuda
julia --startup-file=no --project=test/cuda test/spatial_ao_residual_gpu.jl cuda
~~~

For pyramid modulation, `modulation_batch_policy.jl` checks the default
policy. `modulation_batches.jl` overrides batch selection. `fft_layout.jl`
forces the transposed FFT and includes the storage checks under that
override. Run `modulation_storage.jl` separately for the default layout.

~~~bash
for check in modulation_batch_policy modulation_batches separable_modulation modulation_storage fft_layout
do
    julia --startup-file=no --project=test/cuda "test/cuda/$check.jl" || exit 1
done
~~~

## Other CPU and accelerator targets

On Linux AArch64 run the CPU gate on the target machine. Record the
architecture and BLAS provider. AppleAccelerate and Metal use the separate
`test/appleaccelerate` and `test/metal` environments. Qualify each device
with the actual array types and precision used by the application.

## Graph Validation

A GPU graph is admitted only when:

- every graph input and sparse parameter is native packed storage on the exact
  target
- every node supports that target
- node outputs and delayed storage can be allocated there
- execution stays inside the retained context
- no hidden host transfer or CPU fallback occurs
- one pending completion ticket prevents graph storage reuse

For native CUDA Graph or HIP Graph execution, additionally require:

- the adapter explicitly returns `GraphNodeCaptureSafe()`
- every recorded address remains fixed for the prepared run
- evolving replay state is device-resident
- the recorded device operation performs no dynamic execution-storage
  allocation, synchronization, result query, or host-side scientific-state
  mutation
- recorded and replayed work does not depend on a GPU host callback or
  AMDGPU HostCall
- Julia compilation, backend recording, and native graph instantiation remain
  cold preparation work; repeated replay uses the retained executable and
  bounded completion hooks
- replay with changed input-buffer contents produces the corresponding changed
  output
- every node in the graph explicitly satisfies the capture contract
- the ordered node sequence and delayed-link commits form one native executable

The lockstep HIL boundary intentionally owns host `Array` exchange buffers. A
completed GPU detector frame is copied to that host buffer only after successful
graph execution, and a complete validated command is copied back before the next
frame. For ordinary CUDA device arrays, host staging enqueues the copy on the
retained stream and completes it before publication. The boundary retains both
buffers until the transfer completes. Measure device replay, the complete
host exchange and calibration exposures separately.

## Instrument replays

These optional **CUDA** tests require a compatible sibling
`adaptive-optics-simulations` checkout with its prepared instrument files
and calibration data. They use the instrument compiler directly and run
without a live RTC or camera. The [project](../test/instruments/Project.toml)
declares the PipeWireAORTC and Proper dependencies.

~~~bash
julia --project=test/instruments -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --threads=1 --project=test/instruments \
    test/instrument_replay.jl ../adaptive-optics-simulations
julia --startup-file=no --threads=1 --project=test/instruments \
    test/spiders_external_pupil.jl cuda ../adaptive-optics-simulations coronagraph
~~~

The [instrument driver](../test/instrument_replay.jl) accepts case names
after the checkout path. Use the corresponding instrument configuration
and calibration assets. The [SPIDERS driver](../test/spiders_external_pupil.jl)
compares chopped exposures with [scalar propagation](../test/reference_propagation/README.md#spiders-coronagraph).
A replay checks the stated inputs and model assumptions. Instrument alignment,
calibration and real-time performance need separate measurements.

### Check CUDA kernel capture

Use Nsight Systems with node-level tracing on the warmed replays. Check
each kernel's graph ID, node ID and originating CUDA API call. A captured
AOS node count alone cannot detect extra launches around the graph.
These commands use the same instrument environment as the checks above.

~~~bash
trace=$(mktemp -d)
nsys profile --trace=cuda,nvtx --sample=none --cpuctxsw=none \
    --capture-range=cudaProfilerApi --capture-range-end=stop \
    --cuda-graph-trace=node --cuda-trace-all-apis=true --export=sqlite \
    --output="$trace/spiders" julia --startup-file=no --threads=1 \
    --project=test/instruments test/spiders_external_pupil.jl cuda \
    ../adaptive-optics-simulations trace
AOS_TRACE_REPLAY=1 nsys profile --trace=cuda,nvtx --sample=none --cpuctxsw=none \
    --capture-range=cudaProfilerApi --capture-range-end=repeat \
    --cuda-graph-trace=node --cuda-trace-all-apis=true --export=sqlite \
    --output="$trace/applications" julia --startup-file=no --threads=1 \
    --project=test/instruments test/instrument_replay.jl ../adaptive-optics-simulations
python3 benchmarks/check_cuda_capture.py "$trace"/*.sqlite
~~~

Use the [trace checker](../benchmarks/check_cuda_capture.py) to verify
that the expected graph launches account for the recorded kernels.

## Performance evidence

1. Fix the inputs, seed, precision, device, thread counts and completion
   boundary. Save a reference before the next call can reuse its storage.
2. Measure initialization, compilation, planning and capture separately.
   Warm both paths and alternate their execution order. Synchronize device
   work before stopping each timer.
3. Report sample count, median, p95, allocations and peak workspace alongside
   numerical error. For stochastic outputs check the distribution and
   repeatability under the documented RNG policy.
4. Repeat the comparison on the full graph. For FFT tuning distinguish
   first preparation, cache reuse and warmed execution. Follow the
   [profiling guide](extension-guide.md#using-profiles-to-choose-defaults).

## Acceptance Rule

Promote a backend claim only when the exact changed algorithm executes on the
named hardware, scalar indexing is disabled where applicable, residency and
completion are checked, and numerical/statistical comparison is within the
declared policy.
