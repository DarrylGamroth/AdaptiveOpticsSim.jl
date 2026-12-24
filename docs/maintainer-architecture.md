# Maintainer Architecture Guide

Status: active

## Purpose

This guide describes the maintained package architecture. The canonical
terminology is in [`glossary.md`](glossary.md), graph execution is detailed in
[`runtime-dataflow.md`](runtime-dataflow.md), and extension contracts are in
[`extension-guide.md`](extension-guide.md).

## Design Rules

- Use multiple dispatch and traits instead of inheritance-shaped object graphs.
- Keep immutable params separate from mutable state.
- Use `Plan` only for run-immutable numerical or physical contracts.
- Keep persistent scientific state, replaceable workspace, caller-visible
  products, and exact input/output/context bindings in separate owners.
- Give every mutable scientific state one writer.
- Prepare allocation and validation work before repeated `!` operations.
- Parameterize numerical owners by element type, array backend, and exact
  compute device where required.
- Do not store `Any`, abstract element types, or uninstantiated parametric
  families in execution registries.
- Use `FixedSizeArray` with a concrete element type for sealed homogeneous host
  registries. A `Vector` may be a cold builder but is not the armed registry.
- Do not name Julia `Memory` in package or extension implementation.
- Keep file formats and optional ecosystem integrations outside core.
- Fail with structured exceptions; do not print and return.
- Preserve the vocabulary in [`glossary.md`](glossary.md).

## Package Shape

The root module loads independent domain owners and exports routine cross-domain
vocabulary plus the modules themselves:

| Module | Responsibility |
|---|---|
| `Backends` | array allocation, backend/device identity, reductions, random helpers, kernels, synchronization |
| `Optics` | telescope/source geometry, optical products and planes, propagation, direct imaging, NCPA, deformable mirrors and other physical optics |
| `Atmospheres` | turbulence definitions/state, evolution, source-direction rendering and batches |
| `Detectors` | detector response, sensor families, acquisition, readout, products |
| `WavefrontSensors` | composed WFS optics, observations, Bi-O-edge, Zernike, and Curvature plant optics/acquisition, and LiFT physical prediction with analytic Jacobian callback |
| `Calibration` | simulated response acquisition, physical calibration observables, bases, fitting and identification; reusable inverse methods and products come from AdaptiveOpticsCalibration |
| `Tomography` | guide-star geometry, atmospheric reconstruction, fitting, DM projection |
| `AlgorithmGraphs` | static complete-frame graph composition and lockstep HIL exchange |
| `Simulations` | bounded serial model-time scheduling across synchronous owners in Julia |

Dense domain APIs belong to their owner module. Root exports are deliberately
curated. Stable advanced seams are marked `public` in the owning module rather
than forwarded through compatibility aliases.

## Ownership Model

A prepared numerical path separates six roles:

1. Immutable configuration describes user intent.
2. A run-immutable plan owns validated coefficients, mappings, and numerical
   contracts.
3. Mutable state owns values that affect later results.
4. A replaceable workspace owns scratch and execution resources.
5. Products expose caller-visible scientific results.
6. A prepared execution owner binds the exact concrete values, arrays, backend,
   device/context, and single writer.

Discarding state may change the next result. Recreating workspace must not.
Exact external array identity usually belongs to the prepared owner, not the
reusable plan.

Persistent RNGs are state. FFT plans or backend handles belong in the plan only
when they are logically immutable and reentrant; scratch-owning, stream-bound,
or non-reentrant handles belong in workspace or the prepared owner.

## Scientific Execution

Domain operations keep specific verbs such as `render_atmosphere!`,
`form_wfs_optical_products!`, `acquire_wfs_observation!`,
`estimate_wfs_measurement!`, `reconstruct!`, and `update_surface!`. There is no
universal package-wide `process!` interface.

These verbs are capability-specific, not promises that every sensor family
implements every stage. AOS Shack–Hartmann and Pyramid execution stops at the
complete detector observation; FGA owns their maintained operational
estimators. Bi-O-edge, Zernike, and Curvature estimation is owned by registered
FilterGraphAlgorithms; AOS owns their physical optics and complete detector
acquisition. LiFT physical prediction and its analytic Jacobian callback remain
in AOS; registered `AdaptiveOpticsCalibration.PhaseRetrieval` owns inverse
policies, solves, products, and diagnostics. `geometric_wavefront_slopes!` is an
explicitly named plant truth/reference calculation.

Direct Julia composition is the unrestricted modeling surface. It owns explicit
ordering when a scenario has generated topology, multiple cadences, conditional
execution, or sub-frame optical sampling. AdaptiveOpticsSim supplies the optical
plant and physical deformable-mirror response; the maintained in-process RTC
composition is the FGA fixture at
[`examples/integrations/filter_graph_algorithms/`](../examples/integrations/filter_graph_algorithms/).

[`Simulations`](../src/simulations/simulations.jl) orders whole operations
on periodic and captured clocks. It reuses graph time values and drivers.
Each trajectory has one writer. Independent CPU trajectories can share a
bounded Julia thread team at batch dispatch.
The [multi-rate fixture](../examples/integrations/multirate/) owns physical
cadences, optical recomputation, shutter integration, controller windows and
command adoption. Keep these policies outside the shared scheduler.

## Algorithm Graphs

`AlgorithmGraphs` is the public interface. Its internal
[`GraphCore`](../src/algorithm_graphs/core/core.jl) module depends on the
backend interface, fixed-size storage and the package error type. It owns
topology, storage binding, execution policies, capture, tickets and reset.
The scheduler calls the [node interface](../src/algorithm_graphs/core/interfaces.jl)
through multiple dispatch. A node declaration can require capture on a device,
while the capture trait on each prepared owner determines whether replay is safe.

Add scientific adapters under [`nodes/`](../src/algorithm_graphs/nodes) and
extend the generics through `AlgorithmGraphs`. Keep scientific state and
numerical operations in the domain modules. Graph file parsing and composition
live under [`configuration/`](../src/algorithm_graphs/configuration).
[`boundaries/`](../src/algorithm_graphs/boundaries) handles external pupils,
output snapshots, calibration and HIL exchange.

A definition contains nodes, graph inputs and outputs, direct links, and
explicit one-frame delayed links. During preparation the scheduler

- validates node labels and port contracts
- rejects missing, duplicate, incompatible, or cyclic direct connections
- computes one fixed topological order
- allocates and binds exact storage
- prepares each concrete node owner
- fixes the backend/device execution context

The [threaded CPU policy](../src/algorithm_graphs/core/threaded_execution.jl)
prepares fixed batches by default. Its optional
[ready queue](../src/algorithm_graphs/core/ready_execution.jl) uses pending
direct-link counts. FIFO preserves release order. With `:ranked` the
[cost profiler](../src/algorithm_graphs/core/graph_costs.jl) measures a
disposable graph and preparation freezes the longest remaining path per
node. Only unclaimed jobs can change position. Workers publish completed
writes and claim new jobs under one lock, then run numerical work outside it.
All lanes join before
the caller commits delayed links or reports failure. Model time, reset and
frame publication remain single-writer operations.

The optional [CPU budget search](../src/algorithm_graphs/core/cpu_budgets.jl)
measures complete synchronous steps on new owners per candidate. It uses
the same profile key and checks the chosen library counts at submission.
The search and replay scopes exclude one another. The caller must exclude
external library users. Never mutate global thread counts in a frame.

`step_graph_async!` submits that order with one writer and a strict capacity of
one in-flight frame. Its completion ticket retains ownership of every mutable
graph resource. `wait_graph_step!` observes device completion and publishes the
step sequence; `step_graph!` composes both operations for synchronous callers.
`reset_graph!` restores node state, delayed links, RNG seeds, and sequence state
according to each node contract and rejects a still-pending frame.

YAML graph files are a versioned static authoring surface. Julia definitions
remain available for generated or application-specific composition. The graph
runtime owns no wall-clock pacer, transport, dynamic topology, or automatic
placement.

`PreparedGraphHILBoundary` adds one lockstep host exchange: execute a complete
frame, publish it to a host buffer, require a matching complete command, then
allow the next frame. An external application owns transport and pacing.

## Backend Strategy

Core algorithms accept generic array storage only when their implementation is
actually generic. GPU-ready paths avoid scalar indexing, use AbstractFFTs and
KernelAbstractions where appropriate, and keep transfers explicit.

A prepared graph has one exact target context. It does not silently copy between
CPU and GPU or fall back to CPU. HIL exchange is an explicit host boundary, so a
GPU simulation may copy one completed detector frame to a CPU RTC and copy the
next complete command back.

Parallelism is coarse grained across independent sources, time steps, or
sweeps. Avoid nested Julia, BLAS, FFT, backend, and graph parallelism.
Deterministic mode uses one thread.

## Optional Integrations

Optional backends and packages live in extensions or companion packages.
Proper.jl prescriptions are application-owned and may be called directly or
adapted as explicit graph nodes. PipeWire embedding is outside this package;
AdaptiveOpticsSim supplies complete arrays and model timestamps at a transport-
neutral boundary.

## Validation

Tests are registered in `test/test_selection.jl`. Select the smallest relevant
suite during development:

~~~bash
julia --project=. test/ci/run_selected_tests.jl algorithm-graphs
julia --project=. test/ci/run_selected_tests.jl core
julia --project=. test/ci/run_selected_tests.jl sensors
~~~

Use bare `Pkg.test()` for a cross-cutting or release gate. Validate optional
AMDGPU and CUDA locally, and Linux aarch64 on the Raspberry Pi only
when the changed surface requires those targets. Record exact commands and
versions with release evidence.

## Maintainer Reading Order

1. [`glossary.md`](glossary.md)
2. [`runtime-dataflow.md`](runtime-dataflow.md)
3. [`extension-guide.md`](extension-guide.md)
4. [`supported-production-surfaces.md`](supported-production-surfaces.md)
5. [`release-validation-runbook.md`](release-validation-runbook.md)

## Matrix-free calibration with AdaptiveOpticsCalibration

AOS owns the physical command-to-OPD map M, including registration, pupil
mask and units. Its Euclidean adjoint Mᵀ maps sampled pupil values back to
command coordinates. Both actions must use the same Gaussian centers,
width and column-major pixel order. An adjoint is not an inverse. AOC owns
the mathematics of Gram actions, modal expansion and inverse calibration.
Preserve the regular-grid separable surface path and sampled data support.

Use AOC signed exposure indices when staging zonal and balanced Hadamard
commands. A modal transform acts on one probe at a time. The simulator
owns the measurement callback, exposure association and restoration of
the DM, measurement and pupil on failure. A complete observation product
still stores all responses. A spatial probe measures a directional response,
which alone cannot identify the full zonal interaction matrix.

For analytic influence functions, form corrector metrics without keeping
the full pupil-by-actuator table. The KL covariance uses the doubled grid,
pupil normalization, spectral cell area and atmospheric OPD spectrum.
AOC may solve a dense corrector problem and return the requested modes.
Keep cold host solves explicit and distinguish them from device map actions.

Use simulated measurements and independent pupil truth to test correction
of an analytic model with empirical residuals. Fit on one set of directions,
test on other disturbances and noise, and check convergence under a stated
feedback law. Control, acceptance and timing policy stay outside calibration.

### WP5 projected reconstruction

`Calibration.prepare_projected_reconstruction` decodes signed observations.
Use derivatives in measurement units per applied command coordinate. Raw
one-sided responses carry a probe amplitude and cannot be substituted.
Pass the validity mask, noise covariance, nuisance columns and either
command modes or unsuppressed calibration slopes in the same ordering.
A modal probe returns modal coordinates. Apply its synthesis before sending
actuator commands to the mirror.

The cold bridge copies a device derivative to the CPU once and delegates
the fit to AOC. The prepared action lives on the observation backend.
It maps residual measurements to commands with positive sign. The caller
subtracts the estimated correction. Folding removes the specified command
span after nuisance rejection. Compare independent optical residuals and
noise response with the dense CPU inverse, including masked channels and
an injected nuisance. Keep the original coordinates and normalization
for the adjoint. Measure storage and synchronized latency before choosing
a representation. This operation does not change the feedback law.

### WP6 matrix-free covariance tomography

`Tomography.prepare_tomographic_reconstruction` prepares an opt-in AOC
solve and returns the masked pupil ordering. Reuse the same slant ranges,
finite-height cone factors, source shifts, rotation and lenslet offsets as
the dense model. Guide samples follow the column-major mask within each
source. Average the fit directions with the existing equal weights.

For model tomography use the sparse block gradient in simulation order
(x then y for each guide). Scale the fit by λ/2 to obtain the same metres
as the dense builder. For measured tomography use the supplied measurement
rows and guide-phase columns without extra wavelength or probe scaling.
Use the existing diagonal noise policies, including the signal-relative
model evaluated from the projected signal diagonal.

AOC applies Cxx and Cox from the transformed coordinates and solves the
positive-noise system with Jacobi-preconditioned conjugate gradients.
The result is a masked fit vector and convergence diagnostics. DM fitting,
slope reordering and feedback remain separate. The dense builder keeps
its existing return type and diagnostics. Compare both paths before
choosing between repeated solves and a stored reconstructor.

### WP7–12 physical calibration paths

WP7 keeps double-Gaussian centers, stretch, signed lobes and pupil row
ordering in AOS. Sample only supported rows for explicit inverse requests.
An optional operator maps actuator commands to masked wavefront samples
and provides its transpose. AOC fits a vector without forming a fitting
matrix. Apply the negative command scale once after fitting and preserve
the selected slope order before tomography.

WP8 stages each signed command in acquisition order. AOC consumes the
pair immediately while AOS owns measurement validation and restoration
of commands, mirror surface, pupil and measurement on every exit. Request
the full observation product explicitly when diagnostic replay is needed.

WP9 applies the atmospheric OPD spectrum on the same doubled grid as the
dense builder. Keep wavelength conversion, FFT cell area, support count,
piston constraint and pupil order. Use a partial AOC eigensolve and
synthesize sampled modes on demand. WP10 reuses the transformed guide
coordinates and noise model with optional tabulation. Direct residual
checks and the final fit use the original covariance evaluator.

WP11 uses the physical LiFT adapter to generate analytic derivative
columns in selected mode order. AOC computes a weighted coefficient step
in the physical photon-rate domain. WP12 combines the nominal influence
model with local calibration and a bounded empirical residual. Decide
whether to retain a correction on independent disturbances and noise.

These are calibration options. Keep existing dense products, defaults,
feedback and graph execution unchanged. Synchronize device measurements
and account separately for host decisions and reduced host solves.

### WP13–18 calibration and representation choices

AOS keeps the physical side of each prepared calibration. AOC owns the
linear algebra and validation of mathematical inputs. Keep these opt-in
methods independent of simulation stepping, feedback and graph capture.

* **WP13.** Evaluate positive and negative applied actuator probes in
  metres of mirror OPD. Stream the half differences into the AOC empirical
  fit, restore mirror buffers and keep the analytic influence map read-only.
* **WP14.** Give AOC the column-major support and transformed guide
  coordinates. Use FFT covariance only on a validated shared lattice.
  Guide translations are allowed. Different lattice vectors require
  direct products. Preserve cone geometry, offsets, noise and output
  scaling. Group consecutive rows only on request for block Jacobi.
* **WP15.** Compose the physical response with measurement and command
  transforms. A positive fit is separate from the controller sign.
* **WP16.** Freeze the pupil at the operating OPD. Propagate one perturbation
  and reverse the crop, Fourier normalization, pupil phase and modal
  expansion for its real adjoint. Intensity uses 2 Re(conj(E) δE).
  Preserve selected metre coefficients and physical photon rates.
  The directional path assumes a point source and identity mapping.
  Use pre-binning complex samples for EFC. A pure phase change conserves
  total power, so verify controllability on the intended focal region.
* **WP17.** Form central differences per command block at the requested
  registration zero point. Supply ordered physical fields and units and
  compare measured and reference response columns in the same units.
* **WP18.** Bind construction to the selected device and supplied costs.
  Prepare only the chosen optical representation. Timing must include
  synchronization and separate setup from repeated application. No online
  switching or universal crossover threshold is implied.

### WP19–24 physical operator integration

* **WP19.** Carry modal synthesis from partial KL to pupil OPD and the
  directional LiFT and field adjoints. Keep the operating point and selected
  order fixed. Sampled cubes remain supported.
* **WP20.** Generate signed commands from the AOC probe description and
  check actual actuator coordinates. Restore the original mirror on exit.
* **WP21.** Evaluate Zernike modes in the selected order on the masked pupil
  with the sampled coordinate, scaling and normalization conventions.
  Support analytic evaluation, a selected cache and the sampled reference.
* **WP22.** Supply physical guide and fit geometry for the selected covariance
  action. Reuse permutation, phase and fitting storage across calls. Apply
  the negative command scale once after the fit. Allow a prepared dense
  command map for workloads that justify its setup cost.
* **WP23.** Supply mode blocks and reference frames to AOC optical gain
  sensing. Keep Fourier conventions, sensitivity thresholds and numerical
  policy in calibration.
* **WP24.** Supply the response operator and backend vectors to the AOC
  projected solve. Preserve measurement masks, nuisance units and actuator
  order. Compare against dense references and held-out probes.

Validate with CPU and CUDA on the same host. Compare setup time, repeated
latency, array storage and numerical error before choosing a representation.
The new alternatives do not change the default simulator or graph semantics.

### WP25–30 bounded optical calculations

* **WP25.** Refresh the point-source model and its analytic derivative at
  each nonlinear LiFT iterate. Hold the operating point fixed through each
  AOC least-squares solve. Preserve metre coefficients and rate units.
* **WP26.** Compose coherent linear propagation with the pupil phase
  tangent. Reverse optical stages with their true adjoints. Stack wavelength
  samples in order for complex field control and differentiate intensity
  at the frozen field, including the zero response at a perfect null.
* **WP27.** Deliver positive and negative measurements and realized commands
  in pairs. AOC owns the QR fit. Restore the baseline even on interruption.
  Retain complete observations only when requested for separate analysis.
* **WP28.** For measured planes S, command permutation P, interpolation R
  and signed OPD scale α, apply α R S P and α Pᵀ Sᵀ Rᵀ. The transpose sums
  all overlapping contributions. Keep the measured source grid resident.
* **WP29.** Batch independent products within an explicit storage bound.
  Keep scalar actions for operators without a block implementation. Choose
  widths using measured cost and peak storage on the target backend.
* **WP30.** Retain the stencil, predictor and innovation factor for compact
  infinite screen execution. Full covariance diagnostics remain available
  through ordinary preparation. Preserve draw order, coordinate conventions
  and the seeded stochastic process.

### WP31 representation assessment

On a regular Gaussian mirror, compare sampled influences, direct analytic
evaluation and the two one-dimensional factors on identical metre commands.
Include pupil masking and verify OPD before comparing detector frames.
The existing REVOLT-like fixture supplies the active-command permutation,
extrapolation and Shack–Hartmann observation. Repeat from the same command
through exposure completion with no detector noise. Verify a changed command
as well. Hold detector units, optical sampling and command sign constant.

Measure synchronized service time with one outstanding operation. Separate
common plant preparation from representation setup, count borrowed arrays
and scratch separately, and include preparation when comparing finite reuse.
A kernel advantage may disappear in the complete frame. Use the measured
range only for the tested configuration. Keep graph execution and selection
defaults unchanged. AOC owns numerical calibration and residual fitting.

See [WP31 measurements and scope](backend-validation-guide.md#wp31-representation-assessment)
for the two tested sampling configurations and the observed wait sensitivity.

### Scientific contracts after the WP31 review

`ZernikeOpticBasis(ids)` preserves one-based sequential IDs. Degrees n
increase from zero and m runs from −n to n by twos. Negative m denotes
sine. Nonnegative m denotes cosine. `ZernikeOpticBasis(ids; indexing=:noll)`
converts Noll IDs to sequential IDs at construction and retains the supplied
column order. For example, Noll 1 through 6 correspond to sequential
(1, 3, 2, 5, 4, 6). Use the default for existing AOS coefficient products.
Do not relabel saved columns based on their position. This conversion
only changes indexing. The existing scale and population normalization
still apply. Sampled and analytic evaluation share a Jacobi recurrence.

A Gaussian mirror requires positive finite width with representable
2σ² and reciprocal, or a coupling strictly between zero and one in
mirror precision. Validate these before building its sampled or factored
response. Interaction-matrix acquisition checks commands, destination
and measurement against the mirror arrays, actuator gains and pupil
storage before the first perturbation. Restoring OPD after a cycle
cannot repair a column computed using overwritten inputs.

For a temporal CMOS source with global reset, group g starting at zero
integrates for t + gΔt seconds. Use the same duration for illumination,
background flux, dark current and dark nonuniformity. Reuse the accumulation
buffer after copying the signal. Retain the order of whole-frame Poisson
calls. Changed means can alter the draws in a seeded sequence. Ordinary
rolling exposures retain equal durations. Incremental completion allows
eight floating-point spacings at the configured exposure. Event-driven
acquisition retains its own timing contract.

Whole frames and stacks hit the upper ADC rail at full well before
integer publication. Return the exact integer endpoint for an out-of-range
rounded code. Floating frames retain their own precision, so some codes can
remain indistinguishable. Enqueued capture retains its precision checks.

### CPU replay budget

Compare a serial trajectory with independent projections and independent
cases at the same physical core limit. Partition only independent writes.
A static lane owns scratch through completion, even when a Julia task
migrates. Join all lanes before publication, reset or reuse. The caller
selects a positive limit within its inherited affinity, Julia pool and
memory budget. Keep FFTW, BLAS and kernel workers at one when the outer
team runs, except for a [measured graph budget](runtime-dataflow.md#measuring-a-cpu-budget).
For threaded transforms prepare fresh plans in isolation and restore the
caller's settings after replay.

In chopped operation propagate a common prefix once only for equal
inputs. The requested phase can change inside a pupil sample. Integrate
in time order and take any spot windows from a covering detector image
after readout. Keep calibration pairs and every feedback trajectory on
one lane. Commit only complete cases in input order. Measure layer,
source, sensor and SIMD alternatives against the corresponding serial
operation before proposing any production change.
