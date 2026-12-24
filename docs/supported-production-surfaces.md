# Supported Production Surfaces

Status: active

## Purpose

This document states what the repository currently treats as maintained and
qualified. A type existing in source is not sufficient; a supported surface
needs a public contract, focused tests, and relevant backend evidence.

## CPU Baseline

The Julia 1.13 CPU baseline includes

- explicit telescope, source, aperture, optical-product, propagation, direct
  imaging, NCPA, and controllable-optic operations
- Kolmogorov, finite multilayer, and infinite multilayer atmosphere evolution
  plus direction rendering/batching
- Shack-Hartmann, Pyramid, Bi-O-edge, Zernike, and Curvature physical formation
  and complete acquisition, plus LiFT physical forward prediction and analytic
  Jacobian callback within the limits recorded in
  [`model-validity-matrix.md`](model-validity-matrix.md); operational Curvature
  estimation belongs to registered FGA, and weighted-centroid estimation is not
  an AOS surface
- conventional frame and counting/channel detector families covered by their
  registered suites
- plant-side calibration observables, reusable AOC inverse products, and
  tomography; interaction-matrix and misregistration acquisition require a
  caller-owned typed `WFSMeasurement` and an explicitly composed measurement
  callback; maintained RTC reconstruction and controller execution is in
  FilterGraphAlgorithms and FilterGraphs
- static `AlgorithmGraphs` definitions in Julia and YAML
- direct and explicit one-frame delayed graph links
- exact model-time values and deterministic drivers
- [CPU scheduling](runtime-dataflow.md#serial-multi-rate-simulations)
  of synchronous Julia operations on bounded periodic and captured timelines,
  including threaded batches of independently owned CPU runs.
  The reference loop exercises two global shutters and a static mirror.
  Controller stability and physical instrument timing require separate validation
- prepared coherent wavelength synthesis with explicit photon weights,
  per-channel path coherence, and response
- explicitly calibrated pixel MTF filtering before detector acquisition
- complete-frame InGaAs graph acquisition on an explicit metric pixel grid and
  integrated spectral channel
- the transport-neutral lockstep `PreparedGraphHILBoundary` and held-probe
  `PreparedGraphCalibrationBoundary`
- the built-in graph-node catalog exercised by `algorithm-graphs` tests

Warmed allocation claims apply only to the concrete paths with allocation tests.
They are not a promise for arbitrary user callbacks or every optional library.

Optional native Proper optical trains and external-pupil intensity exposures
have a separate CPU target, `test/proper`, checked on Julia 1.13.3 with registered
Proper 0.4.0. Even propagation grids are required. The `zemax` selector checks
bounded sequential inspection and paraxial preparation. These checks establish
the software contracts in the [Proper integration guide](proper-integration-guide.md);
they do not qualify instrument optical fidelity or deadlines. Separate
`test/cuda_proper_optical_train.jl` and `test/cuda_proper_spectrum.jl` selectors
qualify fixed scalar and polychromatic PROPER graph capture on an RTX 3080,
Julia 1.13.3 and CUDA 6.4.2, including changing pupil inputs, CPU/stream/replay
agreement, conservative spectral resampling and reset. The separate
`test/amdgpu_proper_capture.jl` selector qualifies scalar and polychromatic HIP
capture with registered Proper 0.4.1 and AMDGPU 2.9.2 in both precisions on a
Radeon 680M with `HSA_OVERRIDE_GFX_VERSION=10.3.0`,
including changing inputs, fixed output sampling, retained plans and reset.
Scalar trains with runtime OPD steps and explicit entrance grids also run on
the Radeon 680M. The HIP capture checks are in `test/amdgpu_proper_runtime_opd.jl`.
These checks do not qualify an instrument's deadline performance.

Scalar Proper trains also support planar-reference complex-field output. The
matched-grid ideal pupil relay and field-input Pyramid preserve that amplitude
and phase without applying a second aperture or source pointing. CPU and
captured-CUDA checks use Proper 0.4.1, including rectangular axis/crop checks,
separated runtime OPD screens, photon scaling and replay. Spherical-reference
conversion, interpolating relays and a measured instrument's downstream WFS
prescription are outside this contract.

The streamed external-pupil owner also supports AMDGPU propagation, Float64
exposure accumulation and post-exposure InGaAs response. The optional
`test/amdgpu_external_pupil.jl` selector compares these against CPU outputs,
including scalar/spectral trains and coverage/reset rejection, on Julia 1.13.3,
AMDGPU 2.9.2 and KA 0.10.1 with scalar indexing disabled. This adds numerical
backend coverage; it does not qualify capture, multiple-device hardware,
physical instruments or acquisition rates.

The CPU qualification environment (`test/cpu`) and CPU benchmark environment
(`benchmarks`) accept KernelAbstractions 0.10.x starting at 0.10.1 and AOC
0.18.x starting at 0.18.9.
KA CPU kernels and algorithm graphs are checked on Julia 1.13. This version
selection also applies to ordinary CPU execution without changing its dispatch
to KA kernels. KA CPU is a test fallback for exercising kernel implementations
when GPU hardware is unavailable; it is not the normal simulator execution path
and does not qualify GPU runtime, device-residency, or graph-capture behavior.
Run the focused checks from the repository root with:

```sh
OPENBLAS_NUM_THREADS=1 julia --startup-file=no --threads=1 --project=test/cpu \
  -e 'using Pkg; Pkg.instantiate(); Pkg.test("AdaptiveOpticsSim"; allow_reresolve=false, test_args=["ka-cpu", "algorithm-graphs"])'
```

## Downstream Instrument Packages

AOS supports the reusable algorithms, graph adapters, static YAML schema, and
lockstep HIL boundary used by downstream instrument packages. It does not own
an instrument's command geometry, detector profile, calibration policy, or
scientific acceptance claim.

`adaptive-optics-simulations`
maintains the REVOLT instrument definitions, execution profiles, and
validation. Its tests and documented assumptions define their support status.

## Accelerator Surfaces

The AMDGPU extension accepts AMDGPU 2.x starting at 2.13.1. Its test and
benchmark environments use the same range, KernelAbstractions 0.10.x
starting at 0.10.1 and the CPU project's AOC range.
The CUDA test and benchmark projects admit CUDA 6.x starting at 6.6,
KernelAbstractions 0.10.x starting at 0.10.3, and AdaptiveOpticsCalibration
(AOC) 0.18.x starting at 0.18.9. Keep each resolved manifest with its
validation or benchmark results. Rerun correctness and allocation checks
when qualifying a new resolution.

CUDA.jl 6.6 or newer within major version 6 is required. CUDA is the throughput
target. The Radeon 680M is the AMDGPU target for memory efficiency and
portability. Its automated release checks use the local ROCm device. CUDA
validation uses the local NVIDIA device. Both targets require the following
guarantees.

- scalar indexing disabled
- exact device residency for inputs, plans, state, workspace, and products,
  except for an operation's documented preallocated host-mirror strategy
- no undeclared CPU fallback
- explicit synchronization at public completion boundaries
- numerical or statistical parity against the declared CPU reference

Pyramid modulation FFT batches are fixed during preparation. CUDA uses measured
choices for qualified FFT-size/point-count pairs with `ComplexF32` fields on
sm86 devices with 5 MiB L2; other cases retain the existing divisor selection
with a 32-point limit and 256 MiB field-stack budget. Physical sampling and
modulation weights are unchanged. The [batch sweep and validation](../benchmarks/results/platform/2026-10-22-modulation-batches/README.md)
record the qualified combinations, numerical differences and external reference.
The qualified fine `(FFT side, points)` pairs `(2880, 192)` and `(3072, 256)`
use sixteen-point tiles and a 1536 MiB main field-stack bound. The 2880 case
also retains transposed frequency planes between axis FFTs; its additional
transposed stack is outside that bound. FFT layout and tile size are selected
at preparation. Resizing retains the prepared layout family and divisor.
If the new grid cannot accommodate that batch, preparation throws
`InvalidConfiguration` before replacing the live buffers. Prepare a new
sensor to select a different batch. The [fine FFT investigation](../benchmarks/results/platform/2026-10-22-fft-layout/README.md)
records timing, direct workspace storage, calibration and closed-loop parity.

The [batch workspace report](../benchmarks/results/platform/2026-12-16-pyramid-workspace/README.md)
counts the field stack, any transposed spectrum, pupil phase and operating
weights once each. It lists packed input and intensity views separately.
The total includes FFT work areas where the provider exposes them. It
excludes the other sensor buffers and driver allocations.

Pyramid and Bi-O-edge store two complex vectors per tilt on CPU and GPU.
For N samples per pupil axis and P modulation points this takes 2NP complex
values. Each frame evaluates the OPD phase once per pupil sample and wavelength.
Every tilt still receives its own forward and inverse diffraction. The detector
integrates the weighted intensities. Bi-O-edge shares the incident field and
forward transform across four amplitude masks, then applies any laser guide
star profile to each branch separately.

A single-source Pyramid rate node prepares only the FFT plans and buffers used
by its propagation path. With `prepare_algorithm_graph(...; reuse=previous)`,
an idle graph on the same device can supply its fixed mask and centering phases
when the geometry matches. A change in FFT orientation requires a new mask.
Every graph owns its modulation factors, FFT plans, scratch and output.

Pyramid centering uses the Fraunhofer phase table on CPU and accelerators.
Each anti-diagonal of the padded grid shares one complex coefficient.
For centered, padded Float32 and Float64 CPU pupils the first forward FFT
axis visits only active columns. The second axis and inverse cover the
full plane, with a separate full forward plan available for LGS convolution.
See the [CPU and Radeon measurements](../benchmarks/results/platform/2026-12-16-pyramid-traffic/README.md).

On AMDGPU, a transposed Pyramid FFT packs the illuminated columns into the
existing stack for the first axis transform. For padded Float32 batches with
scratch-free axis plans, the extension uses HIPRTC during preparation to
compile two rocFFT load callbacks. The second forward axis reads packed
columns and supplies zeros outside the pupil. The first inverse axis
multiplies by the live focal-plane mask. The mask shares the spectrum's
physical axis order. `pyramid_focal_mask` can therefore return a borrowed
`Transpose` with the usual logical axes. The prepared workspace owns the
device code and callback tables through capture and replay. The tiled
transpose and separate mask kernel remain available when HIPRTC is absent
or the plans are ineligible. Native two-dimensional plans keep the full input.
For intensity-only propagation on eligible stacks of at least 8 MiB,
a private final inverse axis writes normalized squared magnitudes into
the consumed spectrum buffer. The usual reduction adds the real planes
in modulation order. Explicit complex-field transforms retain their
original inverse and output. Smaller stacks use the complex path.
See the [Radeon graph comparison](../benchmarks/results/platform/2026-12-16-rocfft-mask/full/README.md).
Float32 Shack–Hartmann Fourier integration can share an
intensity sample across several pixel sums, each in its original order.
The [Radeon replay measurements](../benchmarks/results/platform/2026-12-15-radeon-memory/README.md)
also cover the prepared Proper phase and mask storage policies.

`CapturedGraphExecution()` records a complete step, including delayed-link
commits, as one CUDA or HIP graph. Every adapter must support fixed-address
replay. Accelerator graphs containing `optical_train_node` require capture.
Preparation rejects explicit stream policies and unsupported stages. Other
graphs retain their choice of execution policy.

The hardware tests cover native Fresnel and Fraunhofer stages with a shared
relay feeding complex-field and intensity branches. Other captured fixtures
cover finite multilayer atmosphere replay, the regular-grid separable
Gaussian DM, pupil-OPD composition, diffractive Shack-Hartmann optics, physical
Pyramid modulation, and the built-in CCD, CMOS, and EMCCD complete-frame detector
nodes.

For a chain of same-grid pupil-OPD additions, a private partial sum can be
evaluated at the next addition's `uncompensated_opd` input. Each sample
retains the declared addition order, including cancellation between large
terms. Exposing a partial sum as a graph output, sharing it across consumers
or adding a delayed link retains its buffer. Explicit grouped streams retain
all such buffers. These choices preserve the declared graph node count.

Dense and measured influence-matrix DM nodes also admit captured execution
with built-in linear-static, clipping, and actuator-health stages or their
static compositions. Preparation retains multiplication coefficients for
replay; stateful and custom actuator stages require separate qualification.

Each prepared CUDA executable retains an independent cuBLAS workspace (4 MiB
before compute capability 9.0, 32 MiB from 9.0 onward). Capture temporarily binds
that workspace to the prepared stream's cuBLAS handle and restores the default
workspace afterward. Preparation rejects allocation and free nodes in the native
CUDA graph, including child graphs, before instantiation. Retained scalar
coefficients alone do not establish fixed device storage. Ordinary stream
execution does not allocate this capture workspace.
The [local CUDA qualification](../benchmarks/results/platform/2026-10-21-cuda-capture-storage.toml)
records capture-node inspection, replay correctness, and plant measurements.

The explicit pixel-MTF operation and graph node enqueue on the prepared device
and stream, with CUDA and AMDGPU capture supported. InGaAs graph capture is
limited to full-frame unit sampling/binning, null persistence and nonlinearity,
and the device counter RNG. These node qualifications do not establish
instrument-specific calibration or complete downstream graph capture.

Prepared graphs provide a bounded capacity-one asynchronous submission
boundary. The graph sequence and caller-visible output readiness publish only
when the completion ticket is consumed. Atmosphere-layer accumulation and
deformable-mirror staging use same-stream ordering on the covered accelerator
paths. Qualified WFS FFT and detector acquisition paths enqueue directly
on the retained device context.

Frame detector placement is selected per stage. Capture requires a one-word
counter on the frame device, compatible input and output storage and a
supported sensor with no readout correction. CMOS row or column noise also
requires matching device scratch. A fused integer store requires the entire
ADC range to fit the floating-point frame precision and the integer output.
Unsupported combinations fail capture admission.

For standalone Radeon frame acquisition, a prepared counter samples on
device. A caller-supplied Julia host RNG keeps its sequence through host
scratch. Native ROC Gaussian generators write directly to ROC arrays.
Saturation, quantization and full-frame writes with representable ADC
codes run on device. Non-null readout corrections, cropped output and
general output conversions retain a host mirror. Counting detectors have
their own output policy. See the [detector transfer traces](../benchmarks/results/platform/2026-12-17-detector-residency/README.md).

The opt-in host policy `ThreadedGraphExecution` supports fixed batches
by dependency depth and a bounded queue with FIFO (`:ready`) or measured
remaining-path priority (`:ranked`). It requires single-threaded FFTW and BLAS,
read-only shared inputs and private synchronous node owners.
The advanced [CPU budget search](runtime-dataflow.md#measuring-a-cpu-budget)
can also qualify a specific combined team for exclusive host replay.
The
[multi-rate fixture](../examples/integrations/multirate/README.md#cpu-thread-budgets)
checks Pyramid and science branches on the same composed pupil.

`GroupedStreamGraphExecution` is supported on the host, CUDA, and AMDGPU for an
explicit sequence of complete dependency groups. Hardware fixtures compare a
two-branch modal-OPD graph with the single-stream result and
verify distinct retained lane streams. The policy uses one reusable dependency
event per lane and a full device-side barrier between groups. It does not claim
automatic graph partitioning, CPU task parallelism, or a speedup for narrow
graphs.

Support is operation-specific. Preparing a graph for an accelerator succeeds
only when every node and bound array supports that exact target. The lockstep
HIL boundary explicitly copies complete products and commands through host
`Array` buffers.

Optional `AlgorithmGraphs.prepare_graph_output_snapshot` binds one graph output
to a capacity-one host snapshot. The graph owner calls
`try_snapshot!` after completion and before the next step. One
consumer calls `poll_snapshot!`, reads `snapshot_values` and
`snapshot_metadata`, then calls `release_snapshot!`. Metadata is
published with the sample; occupied slots drop observations. CPU copying is
synchronous bounded work. CUDA orders two captured array copies with one
reusable event. The consumer polls its dedicated transfer stream before
reading the retained host view of the mapped buffer.
The source never waits for host transfer or consumer completion. Other
accelerators are rejected. Stop both participants before reset or close, which
drain outstanding transfers. Sequence-zero samples permit cold warmup without
claiming an admitted frame. This seam supplies no task, cadence, transport, or
imaging model; timing and allocation claims require qualification with the
actual producer and consumer tasks.
Host snapshots using `FixedSizeArrayDefault` or explicit `Vector` backing can
bind directly to `Optics.PupilFunction` and prepared direct imaging. This host
storage support does not classify accelerator-backed fixed-size arrays as CPU
arrays.

The LiFT `LiFTForwardModel` adapter supplies AOS physical photon-rate prediction
and analytic Jacobians to the registered `AdaptiveOpticsCalibration.PhaseRetrieval`
direct API on CPU, CUDA, and AMDGPU. AdaptiveOpticsCalibration owns all inverse
policies, solves, products, and diagnostics. CPU explicit-workspace inverse
execution remains zero allocated; direct GPU inverse execution allocates and
synchronizes and is outside captured-graph replay. The [live integration
profile](../benchmarks/results/platform/2026-09-22-lift-aoc-adapter-profile.toml)
records these performance boundaries.

CUDA and AMDGPU hardware tests replay the two-node DM and
composition graph with changed command contents. Prepared stochastic graph
owners on both backends keep their counter state and normal, uniform, and
Poisson array sampling on the selected device. Hardware tests also compare
captured finite-atmosphere replay with stream execution and verify completed
host epoch publication and reset. They compare captured Shack-Hartmann,
Pyramid, CCD, CMOS, and EMCCD execution with the corresponding stream results.
CUDA and AMDGPU use the same KernelAbstractions SplitMix64 counter kernels and
device draw-sequence model. Fixed-seed reset and replay are reproducible on each
qualified backend. Cross-vendor bitwise floating-point identity is not claimed,
because normal and Poisson transforms may use different vendor transcendental
lowering. Complete downstream instrument graphs require their own whole-graph
capture qualification.

Detector capture is deliberately narrower than the general detector API. It
admits unit-binning, full-frame CCD single-read, global-shutter CMOS, and
linear sequential EMCCD acquisitions with the built-in null response,
coupling, defect, correction, persistence, and thermal models. Prepared device
SplitMix64 state drives photon, dark, CIC, multiplication, and readout noise.
Other detector models and non-unit binning remain on stream execution until
their fixed-address paths are independently qualified.

Metal and AppleAccelerate are optional/manual surfaces and are not implied by
the AMDGPU or CUDA claims.

## Determinism

CPU replay with fixed configuration, fixed explicit seeds, and single-threaded
execution is the deterministic reference surface. Stored historical fixtures
may use `deterministic_reference_rng`; new simulations use `runtime_rng`.
The latter returns `SplitMix64RNG` and does not depend on Julia's task-local
default RNG. Cross-hardware bitwise RNG or floating-point identity is not
claimed.

## Optional Proper.jl Integration

Proper.jl is not a package dependency. The maintained integration pattern is an
application-owned prepared prescription called directly or through an explicit
graph-node adapter. Current tests establish ownership, shape, residency, and
selected CPU/GPU behavior for the companion example; they do not qualify a
SPIDERS prescription or coronagraph model scientifically.

## Optional pyRTC Validation Integration

The example environment contains a native Julia implementation of the numeric
Linux pyRTC `ImageSHM` layout. It validates C-order vector and matrix exchange
in both directions and runs the SHWFS and Pyramid reference systems against a
separate pyRTC process. This lockstep integration and calibration surface also
verifies corrected science-image and on-axis Strehl improvement for a
deterministically evolving four-layer atmosphere. Downstream instrument
packages reuse this adapter and own their full-size pyRTC calibration and
closed-loop acceptance tests. This is not an asynchronous transport or
deadline guarantee. The one-slot upstream layout is used only with one producer
and one outstanding frame.

## Explicitly Not Production-Supported

- the retired `AdaptiveOpticsSim.Plant` event runtime
- dynamic insertion into a running schedule or asynchronous multi-rate execution
- wall-clock pacing, networking, PipeWire transport, or asynchronous RTC
  protocol handling
- automatic graph partitioning or hidden host/device transfers
- PipeWire GPU-buffer execution
- direct Julia embedding in a PipeWire process
- a scientifically qualified SPIDERS end-to-end prescription
- uncalibrated HSDM277 or SPIDERS/BAX307 influence functions
- automatic camera profiles or unconfirmed optical-stage/filter/chopper values
- arbitrary user graph nodes without their own validation evidence
- a blanket zero-allocation or hard-deadline guarantee

## Support Rule

A new surface becomes supported only when all of these are present:

1. canonical ownership and terminology
2. a documented public or qualified-public API
3. failure and reset behavior
4. deterministic focused CPU tests
5. allocation evidence when the repeated path claims a budget
6. applicable accelerator tests on real hardware
7. scientific reference or instrument evidence appropriate to the claim
8. an entry in [`model-validity-matrix.md`](model-validity-matrix.md)

Historical benchmark artifacts remain evidence for the exact revision and
implementation they record. They do not automatically qualify the current
runtime after a breaking refactor.
