# Multi-rate simulation with prepared AOS graphs

**Design and validation on CPU, AMDGPU and CUDA · 2026-12-24 · AdaptiveOpticsSim.jl**

The [serial CPU fixture](examples/integrations/multirate/README.md) now uses
[`AdaptiveOpticsSim.Simulations`](docs/runtime-dataflow.md#serial-multi-rate-simulations).
The shared coordinator handles periodic and captured model time. The example
owns the optical and feedback topology. The [phase 4.1 review](#phase-41-review)
closed the four CPU findings. [Phase 5.1](#phase-51-local-qualification)
covers synchronous device recovery, measured validation costs and
threaded CPU batches. [Phase 5.2](#phase-52-parallel-cpu-branches) adds
opt-in parallel branches within a single CPU trajectory.
[Phase 5.3](#phase-53-dependency-driven-cpu-execution) releases nodes when
their own direct inputs are ready. [Phase 5.4](#phase-54-cost-aware-cpu-scheduling)
adds opt-in ordering by measured remaining work.
[Phase 5.5](#phase-55-cpu-resource-allocation) compares graph and
numerical-library teams on a common CPU budget. The
[full closed-loop comparison](#phase-55-full-closed-loop-comparison)
includes the cost of tuning, preparation and reset. The
[REVOLT comparison](#phase-55-revolt-closed-loop-comparison) measures
the two calibrated instrument loops with fresh setup.
[Phase 5.6](#phase-56-validated-cpu-replay) reuses a measured decision
and checks the complete trajectory. [Phase 5.7](#phase-57-staged-search-and-reference-reuse)
screens CPU budgets and saves the serial checks across restarts.
The [graph processing review](#graph-processing-review)
compares these capabilities with native PipeWire and SPECULA/ITERAS and informs the
[phase 5.8 proposal](#phase-58-proposal). The
[REVOLT results](#phase-58-revolt-reuse) cover both the retained
history and the application build. [Phase 5.9](#phase-59-graph-diagnostics)
makes scheduling decisions and execution costs inspectable. The
[definition of done](#definition-of-done) separates the local CPU milestone,
backend qualification and placement experiments.
[Phase 6](#phase-6-explicit-placement-and-overlap) tests explicit placements
on AMDGPU and CUDA against the released 0.5.0 tree.
[Phase 6.1](#phase-61-event-ordered-field-formation) tests field ordering
and measures actual concurrent kernel execution against phase 6.
[Phase 6.2](#phase-62-cuda-correctness-and-latency) closes the Classic
history discrepancy, qualifies CUDA placement costs and measures both
REVOLT loops again. [Phase 6.3](#phase-63-cuda-placement-reuse-and-native-modulation)
persists CUDA placement decisions and qualifies a native Pyramid FFT
strategy against both complete loops. [Phase 6.4](#phase-64-cuda-startup-and-heterogeneous-placement)
measures startup, staged tuning and the held-out placement gate.
AMDGPU remains a portability target.

Give one Julia coordinator authority over model time for a single trajectory.
It schedules whole prepared graphs, exposure intervals and command adoption.
Start with a serial CPU reference and a bounded, periodic schedule. Keep the
existing graph executor, version 1 graph files and lockstep HIL contracts.
Use FilterGraphs for the RTC and offer Proper.jl as an optional science path.
Evaluate Dagger.jl later for independent trajectories.

The first decision to validate is physical. Can two cameras observe the same
moving atmosphere and realized mirror while a fast loop changes the mirror
partway through a slow exposure? The [reference experiment](#reference-experiment)
gives a falsifiable answer before any parallel execution work.

## Source baseline

On 2026-12-23 the remote default branches and peeled release tags gave the
following revisions. Each release tree, including the individual JuliaFilterGraph
package subtrees, matched the latest entry in the
[package registry](https://github.com/DarrylGamroth/PackageRegistry/tree/505476fcf0273bfec1377008f1e23f25bd440a93).
During phase 4 both updated default branches had the same source trees as
the new releases. Use the AOS checkout with the local phase 4 changes for
the coordinator and registered Proper for the optional prescription.

| Package | Registered version and tag commit | Upstream main at phase 4 |
| --- | --- | --- |
| AdaptiveOpticsSim | [0.4.20 · 83dfc59d](https://github.com/DarrylGamroth/AdaptiveOpticsSim.jl/tree/83dfc59d8b7d1e90b65df108a72487b902d3c584) | [9a0ef96a](https://github.com/DarrylGamroth/AdaptiveOpticsSim.jl/tree/9a0ef96abb53599f67380f4e293702b5d125dfcd) includes ordered CPU Pyramid reductions across pixel ranges |
| FilterGraphs | [0.12.1 · 965238a1](https://github.com/DarrylGamroth/JuliaFilterGraph/tree/965238a11b89c71503a54afcd658d49a939762d7/julia/FilterGraphs) | Same commit |
| FilterGraphAlgorithms (FGA) | [0.14.1 · 965238a1](https://github.com/DarrylGamroth/JuliaFilterGraph/tree/965238a11b89c71503a54afcd658d49a939762d7/julia/FilterGraphAlgorithms) | Same commit |
| Proper | [0.4.9 · 95826865](https://github.com/DarrylGamroth/Proper.jl/tree/95826865c95fc09c096b3fc8ae525e5f55a72169) | [4e588804](https://github.com/DarrylGamroth/Proper.jl/tree/4e588804134e6fa2d01c98c874b194e752b990f3) includes CPU FFT normalization in the phase pass |

Julia 1.13.5 resolved KernelAbstractions 0.10.10 and
AdaptiveOpticsCalibration 0.18.9. Julia 1.10.14 LTS falls outside the
projects’ Julia 1.13 bounds.

The design checkout was `~/workspaces/codex/AdaptiveOpticsSim.jl`, main
`8a6a9a53`, with two pre-existing untracked platform results directories
(`2026-12-14-fft-pairs` and `2026-12-17-propagation-traffic`). Analysis used
isolated upstream objects, including for the locally modified JuliaFilterGraph
checkout.

## Execution boundary

The [roadmap](docs/roadmap.md#current-direction) assigns multi-rate work to
direct Julia composition. The integration fixture supplies the scientific
owners. `AdaptiveOpticsSim.Simulations` owns shared scheduling and replay. The archived Plant scheduler (`e153147e^`, `src/plant/scheduling.jl`)
provides a precedent for bounded event sources and stable ordering. The new
coordinator can use the maintained model-time and graph owners directly.

The coordinator determines when each owner may run. The optical path and
feedback loop exchange named products with declared units and availability.

```mermaid
flowchart TD
    Time["Model-time coordinator"]
    Air["Atmosphere graph"]
    DM["Static mirror graph"]
    Pupil["Pupil OPD composition"]
    Fast["Pyramid optics"]
    Slow["Science optics<br/>and radiometry"]
    WFS["WFS exposure and detector"]
    Camera["Science exposure and detector"]
    RTC["FilterGraphs RTC"]
    Pending["Pending commands"]
    Time -->|source interval| Air
    Time -->|effective time| Pending
    Air -->|held OPD| Pupil
    DM -->|surface OPD| Pupil
    Pupil -->|pupil OPD| Fast
    Pupil -->|pupil OPD| Slow
    Fast -->|photon rate| WFS
    Slow -->|calibrated rate| Camera
    WFS -->|ready frame| RTC
    RTC -->|demand| Pending
    Pending -->|adopted command| DM
```

The coordinator also orders shutter transitions, readout and RTC decisions.
One writer owns each evolving atmosphere, RNG, detector, controller and
mirror. The two paths share one atmospheric realization. Recomputing optics
must never advance that realization, integrate the controller twice or draw
extra detector noise. Wall-clock pacing and transport belong to applications.

### Interface and ownership

| Operation | Contract |
| --- | --- |
| `prepare_simulation(owner, operations; horizon, limits)` | Check the finite time range, capacities and causal order, then bind the initialized owner. Inspect schedule size with `schedule_summary`. |
| `next_event_time(sim)` | Inspect the earliest pending timestamp or return `nothing` at exhaustion. |
| `step_event!(sim)` | Execute **all** actions at one timestamp, publish a completed boundary and return its time. Reject exhaustion. |
| `run_until!(sim, stop)` | Process boundaries through `stop` inclusive. A stop between events leaves the next interval pending. Repeating a stop is idempotent. Reject stops before the last completed boundary or beyond the horizon. |
| `simulation_time(sim)` | Return the last completed boundary, or `nothing` before the first one. |
| `reset_simulation!(sim)` | Drain execution and restore the original run, including the initial inputs, seeded streams, time origin and controller state. Permit cold reconstruction. |

The definition names graph factories, ports, sample periods, phases, shutters,
latencies, initial values, calibration identities, seeds and execution policies.
Validate dimensions, axes, quantity, units, precision, device, aliasing and
required input coverage at preparation. Each changing input has one producer.
Require an initial value or an earlier publication for every first read.

- The **schedule** holds immutable offsets, phases, dependencies and operation
  indices. Use a fixed-size array of concrete records and a concrete tuple of
  owners. Cold builders may sort and allocate.
- **Simulation state** holds cursors, acquisition identities, held products,
  exposure sums, pending publications and failure status. The individual
  graphs retain their scientific state. Replaceable workspaces hold temporary
  conversions and numerical scratch.
- The **prepared simulation** binds those exact owners, port storage and
  contexts for one caller. Raw graph stepping outside that owner is forbidden
  during the run. A public frame is borrowed until its slot is reused. A
  recorder retaining data must copy it before release.

Each connection declares a temporal rule. Hold the latest effective mirror
command and source sample, integrate rates over open shutters, and consume
each fresh frame once by identity. For delayed products retain both
availability and effective timestamps. Never infer one camera's identity
from the sequence of a faster graph.

## Model time and scheduling

Use [`ModelTimestamp`, `ModelDuration` and `PeriodicSchedule`](src/algorithm_graphs/model_time_values.jl).
All ordering uses checked nonnegative integer nanoseconds. Occurrence k starts
at origin + phase + (k − 1) × period for k ≥ 1. Reject unrepresentable periods,
overflow and invalid phases for the selected experiment. Preserve an initial
phase longer than one period as a delayed start. Convert durations to seconds
only at numerical model boundaries.

The coordinator merges clocks. A [graph time driver](src/algorithm_graphs/model_time.jl)
must have the same sequence as its graph when using `step_graph_at!`. A
shared cursor would violate that condition as soon as one graph skipped a
boundary. Use `step_graph!` for each due owner and record its local sequence
alongside the simulation boundary. A graph delay counts invocations of that
graph. Express physical delays across graphs in model time.

### Prepare a bounded schedule

1. Derive streams for source starts, shutter opens and closes, frame readiness,
   decision deadlines, command availability and effective times. Include the
   origin and the finite horizon. The first fixture has fixed latencies.
2. Compute the checked least common multiple H of the integer
   periods. Estimate event count and bytes before expanding. Store one cycle
   of offsets in `[0, H)` relative to the origin. Associate each entry with
   its first valid cycle and parent acquisition ordinal. For example, a
   500 µs camera's first completion at 550 µs has offset 50 µs in a
   500 µs cycle and first runs in cycle 1, counting from zero.
   Suppress events from nonexistent earlier exposures during startup.
   Carry live exposures, commands and controller state across cycle boundaries.
3. If the cycle overflows or exceeds the caller's event or byte limits, merge
   one next timestamp per stream over the finite horizon. Stop expansion
   before exceeding capacity and report the limiting resource. When it fits,
   seal the sorted, distinct times with `prepare_boundary_model_time_driver`
   and index the action groups separately. A later streaming implementation
   can retain one cursor per stream and scan for the minimum.
4. Group equal timestamps. Within each phase pick the first declared action
   whose due predecessors have run. Ignore predecessors absent at that time. Reject instantaneous cycles, conflicting
   writes, overlapping exposures on one integration buffer and ambiguous
   commands for one actuator at one effective time.
5. Size pending slots from the maximum simultaneous lifetimes, including
   cross-cycle delays and same-time reservations. A guarded action can only
   consume a matching live identity. Suppress its output on a missed update.
   Reject a configuration exceeding the storage budget before arming.

For each boundary at time t, complete these phases in order.

| Phase | Operations |
| --- | --- |
| 1. Finish | Close shutters ending at t using the prior physical state. Produce each complete detector result once into a private slot. |
| 2. Deliver | Release frames whose modeled readout ends at t, including zero-delay results. Stage arrivals against already registered acquisition identities. |
| 3. Decide | Poll due controller windows, including deadlines during input silence. Stage successful demands with their availability and effective times. |
| 4. Apply | Release due demands and apply commands effective at t, including zero-latency results from phase 3. Record the realized command after limits. |
| 5. Start | Before replacing a held rate, integrate it through t for every still-open shutter using it. Open and register new windows. Sample a due atmosphere interval once. Evaluate affected optical paths for the next interval when inputs change. |

At the origin install the initial mirror command before sampling. At the
horizon finish and publish due work through phase 4. Skip new starts
and future optical evaluations. Report pending readouts, commands and
incomplete exposures separately. A partial exposure produces no frame.
At an intermediate stop, complete the ordinary boundary including phase 5.

## Optical and detector contracts

Use a source interval `[s, s + Δt)` with one atmospheric midpoint sample.
Configure the [atmosphere graph](src/algorithm_graphs/nodes/atmosphere.jl)
with `sample_at=:midpoint` and matching `atmosphere_step` in seconds. The
sample represents the whole interval. It is an explicit frozen-flow quadrature
approximation. A command split reuses the sample on both sides. Check temporal
convergence separately by reducing Δt.

Choose command timing at preparation. The existing [source sampling contract](docs/runtime-dataflow.md#yaml-algorithm-graph-format)
adopts at the next source boundary. Preserve that behavior for existing runs.
The proposed **exact effective time** option requires a static mirror and
separate atmosphere and optical owners. Recompute the affected pupil and
downstream rates at the effective time. Reject a combined stateful graph
that would advance the atmosphere again. Apply the configured command mapping
and surface sign once before [additive pupil OPD composition](src/algorithm_graphs/nodes/pupil_opd.jl).

For a shutter `[a, b)` and a constant cell rate Φᵢ over `[sᵢ, eᵢ)`, use

```text
wᵢ = max(0, min(b, eᵢ) − max(a, sᵢ))                 ns
Q  = 10⁻⁹ × Σᵢ Φᵢ wᵢ                                 photons per cell
Φ̄  = Σᵢ Φᵢ wᵢ / (b − a)                              photons per second per cell
```

Require positive, contiguous, nonoverlapping coverage with Σwᵢ = b − a.
Keep the sum in Float64 and coverage in integer nanoseconds. Flush a held
rate only at a relevant change or shutter close so unrelated telemetry and
RTC events cannot change the reduction order. Accumulate in chronological
order. A sample at b belongs to the following interval.

- [Pyramid optics](src/algorithm_graphs/nodes/wavefront_sensors.jl) produce a
  cell-integrated rate. For the native science path use
  [`fill_electric_field!`](src/optics/electric_field.jl) with the declared
  pupil amplitude and phase 2π × OPD / λ, with OPD and
  wavelength in metres. Bind it to a [Fraunhofer train](src/algorithm_graphs/nodes/optical_train.jl)
  with matching field metadata. For the optional [Proper path](docs/proper-integration-guide.md)
  supply the expected OPD and amplitude directly. Convert relative intensity
  to cell rate using explicit radiometry and sampling. Apply photon scaling
  and spatial integration exactly once according to the output metadata.
- Supply Φ̄ to a [complete-frame detector](src/algorithm_graphs/nodes/detectors.jl)
  with exposure duration (b − a) × 10⁻⁹ seconds. The detector owns QE, noise,
  gain and readout. Admit only responses validated against this mean-rate
  model. Model readout latency by withholding the result until ready. Physical
  rolling shutters, charge transfer and evolving within-exposure response
  require separate acquisition models.
- [`IntensityExposure`](src/algorithm_graphs/boundaries/external_pupil.jl)
  supports consecutive zero-aligned relative-intensity windows. Reuse it for
  that case. For offset shutters or gaps use a window-specific accumulator
  with explicit start and close. Share overlap arithmetic where possible.
  `PreparedExternalPupil` already coordinates host pupil samples and multiple
  observations. Use it as a comparison for matching inputs and exposure grids.

## Controller and storage contracts

Use a separate integration environment following the [existing RTC fixture](examples/integrations/filter_graph_algorithms/README.md).
The S4 Pyramid fixture supplies an independent measurement oracle and layout
conventions. Prepare a controller calibrated to the new period, latency,
command units and actuator order. Transpose AOS (x, y) to the FGA (row=y,
column=x) contract in preallocated storage. Keep calibration identity, support,
gain, signal order and command sign explicit.

Use one [FilterGraphs scheduled-input owner](https://github.com/DarrylGamroth/JuliaFilterGraph/blob/965238a11b89c71503a54afcd658d49a939762d7/julia/FilterGraphs/src/scheduled_inputs.jl)
per independently timed controller group. Use a graph with terminal
algorithm outputs and a complete declared set of inputs. One writer performs
the following steps using the same monotonic model-time origin.

1. Prepare with `prepare_scheduled_inputs` and the computed `buffer_depth`.
   Call `schedule!` at shutter open with the logical acquisition, expected
   physical identities per port, close and exclusive deadline. Identify each
   acquisition by domain, generation and sequence. Keep publication sequence
   separate. Require `:scheduled`. Treat `:full` as a capacity fault.
2. Call `accept!` for each ready input with its physical metadata. Check the
   result. Count late inputs and exclude them. Fail the reference run on
   corrupt, duplicate, mismatched or unplanned data.
3. Recheck `next_poll_ns` after arrivals. Call `poll!` while the head is due
   and each call retires a window. It decides at most one per call in logical
   order. A complete set may run at close and strictly before deadline. An
   arrival exactly at deadline is late. At expiry `:hold_last` preserves
   controller state and issues no new command. Use this policy only for
   controllers qualified to skip a step. A rejected execution stops the run.
   Reserve deadline prediction for a separately qualified single terminal
   `ModalLqgF32` command. Its prediction can also result from false validity.
4. Copy each available successful demand before another poll can overwrite
   it. Availability time is decision time plus modeled processing latency.
   Effective time adds mirror application delay, with any boundary rounding
   required by the chosen policy. Retain a separate initialized command until
   adoption. Validate units, identity, finite values and physical limits.

For the periodic fixture require fixed in-order availability and one decision
per acquisition. A controller state update takes place at its decision and
only its output is delayed. Verify the controller can service that cadence.
A controller requiring the mean applied command must use realized values over
the shutter, following the [FilterGraphs exposure example](https://github.com/DarrylGamroth/JuliaFilterGraph/blob/965238a11b89c71503a54afcd658d49a939762d7/examples/multirate-exposure/README.md).

Treat [graph outputs and input copies](src/algorithm_graphs/core/execution.jl)
as borrowed resources. Finish the producer before staging a copy. Retain
the source through consumer completion, including device copies. Allocate
private slots for readout and latency that outlive producer reuse. One graph
can have one outstanding ticket. The reference uses synchronous steps.

On error stop at the failing action, preserve the last fully completed
boundary and record the failing time, phase and identity. Drain outstanding
work before storage reuse. Earlier owner mutations can survive failure, so
retry requires reset. Reset every graph, restore external inputs and initial
commands, clear partial exposures, pending slots and sequences, and rewind
all model-time drivers. Recreate the scheduled RTC owner with fresh graph
and output storage for replay from zero. FilterGraphs `reset!` retains clock
and sequence fences. Recreate exposure owners whose reset preserves sequence.
Keep the simulation stopped if any reset fails.

## Reference experiment

Use a deterministic CPU fixture with a fixed seed, global shutters, a static
mirror, one on-axis Pyramid WFS and one science image. The times below are
test inputs in microseconds. The instrument owner must supply real timing,
calibration and noise parameters for application validation.

| Component | Fixture |
| --- | --- |
| Atmosphere | One 250 µs midpoint sample per source interval |
| WFS | 500 µs period and exposure, 50 µs readout overlapping the next exposure |
| RTC | Deadline 100 µs after close, processing 100 µs after decision |
| DM | 50 µs additional application delay, exact effective time |
| Science | 10,000 µs period and exposure, zero readout delay |

The first WFS exposure closes at 500, the controller accepts the frame at
550, the demand becomes available at 650 and the mirror changes at 700.
The second WFS exposure sees 200 µs of the old command and 300 µs of the
new one. The interval [500, 750) splits at 700 while retaining the atmosphere
sample for 625. With a constant test atmosphere and rates of 10,000 and
30,000 photons/s per cell, the expected second exposure is 11 photons before
QE. Next-source adoption at 750 gives 10 photons. The fixture must distinguish
both policies.

Registering at open requires **two pending RTC windows**. At 500 µs window
one still awaits readout and window two opens. The default depth of one
would return `:full`. The reference needs one retained readout result and
one pending demand in addition to the currently applied command. If the first
frame arrives at 600 µs, the exclusive deadline wins. In the hold-last test
there must be no new application at 700 µs.

At the 10 ms horizon with timely arrivals expect 40 atmosphere steps,
20 closed WFS exposures, 19 ready WFS frames, 19 applied updates, one pending
WFS readout and one science image. Continue a longer prepared run across 10 ms to verify the
pending result arrives at 10,050 µs without repeating or losing the boundary.

## Delivery and acceptance

| Phase | Change and completion evidence |
| --- | --- |
| 1. Schedule | Build a Julia fixture under `examples/integrations/`. Compare periodic and finite schedules with an independently enumerated event list. Exercise a phase longer than one period, coprime periods, cycle wrap, ties, exhausted drivers, overflow, budget rejection and split runs. |
| 2. Plant | Bind existing atmosphere, mirror, Pyramid, science and complete detector owners. Match a direct single-rate loop and the two photon-count oracles. Test offset shutters, gaps, same-time changes, seeded repetition and a finer atmosphere grid. |
| 3. Feedback | Integrate FilterGraphs and FGA. Check the 10 ms trajectory, missing inputs, arrivals at deadline, stale identities, delayed output reuse and reset after failure. Compare physical commands and residual OPD against an independent serial loop. Exercise the optional Proper science path alongside its direct prescription. |
| 4. Reuse and replay | After reviewing the fixture, extract only shared scheduling operations into `src/simulations/`. Update glossary, supported API tests, examples and guides. Use one `PreparedCapturedModelTimeDriver` per strictly increasing source. Group ties across sources, preserve provenance and uncertainty, and reproduce an independently recorded command and frame trace. |
| 5. Accelerator qualification | Compare each admitted policy on CUDA and AMDGPU with the same CPU inputs. Native accelerator optical trains require capture. Use a host wait between graphs first, then test explicit asynchronous dependencies. Preserve one writer per evolving state. Prove transfer order, failure drains and deterministic reset before enabling overlap. |
| 5.2. Parallel CPU branches | Derive independent batches during preparation, keep one trajectory writer, join failures and compare against serial, threaded FFTW and threaded BLAS on equal CPU budgets. |
| 5.3. Dependency-driven CPU execution | Release individual successors, bound the ready queue and drain on failure. Compare equivalent graphs with uneven branches and the closed-loop fixture against phase 5.2. |
| 5.4. Cost-aware ordering | Profile nodes, confirm CPU edges share buffers, cache validated costs and compare longest remaining path first against FIFO. |
| 5.5. CPU resource allocation | Measure whole-graph performance across explicit branch, FFTW and BLAS budgets. Admit combined policies only with evidence and bounded core and scratch use. |
| 5.6. Validated replay | Persist a CPU decision after a full private replay. Revalidate every trajectory, including hits and any serial retry. |
| 5.7. Staged search and reference reuse | Screen CPU candidates using the expected horizon. Persist independent serial fingerprints and verified FFTW planning records in the REVOLT application. |
| 5.8. Startup and reuse | Precompile the optional application and compare repeated runs with one private, bounded reference. Check cold hits and every byte of every product. |
| 5.9a. Explain execution | Inspect the prepared graph, resource limits and candidate decisions. Check direct and delayed edges, measured ranks, capture eligibility, cache hits, misses and rejected choices. |
| 5.9b. Observe execution | Opt into bounded graph and schedule timelines. Show dependency release, queue time, failure drains and overflow. Export DOT and Perfetto events off the execution path. |
| 5.9c. Measure placement inputs | Count activations, logical payloads, explicit copies, waits, retained storage and available device timings. Separate measured costs from estimates and unknowns. |
| 6. Heterogeneous placement | Evaluate device memory, transfer costs, host work and synchronization against pinned single-device references. Qualify CUDA on rtc separately. |

For each phase poison reused destinations, save independent references and
verify a deliberate missed write or shifted boundary is detected. Check exact
event order and identities. Use physical tolerances fixed before numerical
comparisons. Run the focused [algorithm-graphs selector](docs/backend-validation-guide.md)
and the [RTC integration tests](examples/integrations/filter_graph_algorithms/runtests.jl)
when their boundaries change. Include the offset shutter [100, 900) µs
over 400 µs command holds. Its exact weights are 3/8, 4/8 and 1/8.

Require zero warmed scheduler allocations and bounded retained storage.
Measure preparation cost, peak and retained bytes, transfers, synchronizations,
median, p95, p99 and maximum latency against the direct loop with identical
inputs and thread budgets. Separate host submission, device execution and
synchronized completion. Report numerical and performance results separately.

### Definition of done

**A. Local CPU scheduler.** Close this milestone when all of the following
hold on the same source and instrument inputs.

- Calendar ties, half-open shutters, integer timestamps, delayed commands,
  captured identities and reset agree with independent oracles. The native
  and Proper paths complete the two-rate camera and feedback example.
  Serial, levels, FIFO and ranked branches respect direct dependencies.
  On failure, join outstanding work before reuse, stop publication and
  reproduce the reference after reset.
- Check core and storage bounds, FFTW and BLAS admission and restoration,
  cache invalidation, candidate rejection and serial retry. Verify every
  frame, including decision hits and warm reuse. Keep decision evidence,
  model time and host timing distinct. The trace has a fixed capacity,
  observable loss and no authority over scheduling or product visibility.
- On both REVOLT Classic and Copper, compare 200 scheduled exposures
  against the 5.8 application with the same hardware, inputs and thread
  budget. Require exact raw pixels, command, feedback and pupil OPD on
  every exposure. Report initial reference and tuning costs, process
  restarts, same-process reuse, retained memory, allocations and latency
  tails. Count a fallback separately from a verified optimized attempt.
- Require zero added warmed scheduler allocations. For each instrument,
  compare the median of the warm runs' frame medians and the median of
  their p95s. Allow at most 5% regression with tracing off versus 5.8.
  Target less than 10% overhead for the same measures with tracing on
  versus off. Preserve individual outliers. Review the full results and
  any failed gate before changing execution defaults.
- Publish the supported API inventory, tested invocation, bounded storage
  semantics, limitations and review. Keep a serial path with no tuning,
  persistence, optional compiler workload or instrumentation required.

**B. Accelerator qualification, separately per backend.** Confirm device
identity and disable scalar indexing. Check native capture, admitted
stream paths, external writes, explicit host transfers, stale tickets,
drains, reset and numerical agreement with CPU. Measure synchronized
latency, device work and peak memory with identical inputs. Test overlap
with explicit dependencies against the synchronous control before enabling
it. The local AMDGPU result covers its tested paths only. Run the CUDA
matrix on rtc before closing the cross-backend milestone.

**C. Placement, phase 6.** Start with a branched case and a measured
single-device reference. Mark pinned state and legal cut points. Predict
the order of a few explicit alternatives from activation counts, work,
transfer, synchronization and peak storage. Verify that order on held-out
synchronized runs with the same command visibility and science products.
Reject memory violations or any changed trajectory. Only consider automatic
placement after this test succeeds. Distributed execution, a dynamic graph,
transport and hardware deadlines require separate work. The
[phase 6 measurements](#phase-6-explicit-placement-and-overlap) report
the two gates independently.

**D. CUDA placement qualification.** Apply the [gate D requirements](#65d-gate-d)
to each case and budget, with independent fresh and warmed processes.
A safe fallback is a functional success and a missed qualification.
Require calibration plus shortlist time below matched exhaustive time.
Target at least 25% less elapsed time on warmed reuse. Require the
verified Classic and Copper frame median and p95 to stay within 5%
of the previous application. Test stale and corrupt records and owner
recovery. A warm-only pass cannot close this gate.

**E. Supported integration.** After D passes, expose an opt-in,
preparation-time placement policy with documented resource bounds,
cache behavior, diagnostics and explicit fallback. Review, test and
release it. If the bounded phase 6.7 qualification fails, stop this
series with explicit placement and an advisory offline planner.
Record the failed criteria. Reopening automatic placement requires
a new proposal with evidence for addressing the failures.

**Scope decision.** MPI, GPU-direct transport, multi-GPU scheduling,
distributed execution, dynamic graph migration and hard real-time
guarantees should be separate projects with their own requirements.
They are unnecessary to complete this scheduler.

### Optional scaling

The CPU reference needs no new core dependency. Use the optional
[Proper factory](src/algorithm_graphs/nodes/proper_node.jl) for prescriptions
requiring it. The [RTC fixture](examples/integrations/filter_graph_algorithms/README.md)
depends directly on FilterGraphs and FilterGraphAlgorithms. AOS runs the
plant and exchanges complete frames and commands with the RTC.

For independent Monte Carlo runs, compare Julia workers using
[Distributed.pmap](https://docs.julialang.org/en/v1/stdlib/Distributed/)
with [Dagger.jl](https://juliaparallel.org/Dagger.jl/stable/). Send immutable
case definitions, prepare on the selected worker, keep the trajectory and
device context local, seed by case identity and combine results in case order.
Measure end-to-end throughput, memory and transfer cost for the same cases.
Adopt Dagger only for a demonstrated placement or throughput benefit.
Cross-device partitioning of one feedback trajectory and arbitrary event
insertion require separate designs and workload evidence.

## Design review · 2026-12-23

**Disposition:** ready for a CPU prototype. The review checked source
contracts and an independent integer-time model. Runtime allocation, science
accuracy, control stability and accelerator performance remain open gates.

| Finding | Failure case and disposition |
| --- | --- |
| MR-01 · High | Replaying the atmosphere to update the DM at 700 µs advances its RNG and physical time twice. Split the owners and test 40 source updates in 10 ms. |
| MR-02 · High | A single slot blocks registration at 500 µs. Require depth two for this fixture and reject insufficient storage during preparation. |
| MR-03 · High | Rewinding the model clock after only resetting FilterGraphs violates retained monotonic fences. Construct fresh scheduled owners and compare replay with a clean run. |
| MR-04 · Medium | Reducing delayed events modulo H can publish a frame before the first shutter. Guard startup by first cycle and test the next cycle with pending work. |

An independent 1 µs enumeration matched the periodic expansion at stops
0, 499, 500, 700, 10,000, 10,050, 20,000 and 24,999 µs. Exact sums gave
11 versus 10 photons and the offset shutter weights above. The example
times are integral microseconds. Production scheduling still requires
nanosecond boundary tests, including one nanosecond before and at deadline.

## Phase 4 integration review

The integration baseline is the reviewed 2026-12-23 design and serial fixture
on main `8a6a9a53` at the source baseline path above. The design and example
were untracked alongside the two pre-existing benchmark directories. During
integration main advanced to `9a0ef96a` by fast-forward without overlap with
the local changes. Proper advanced to the registered 0.4.9 release.
Coverage is for one caller, synchronous CPU owners and a fixed finite horizon.
Graph execution, YAML, HIL, physical calibration and accelerator qualification
retain their existing scopes.

| Review item | Allocation and verification | Implementation / evidence |
| --- | --- | --- |
| MR-05 | Shared scheduler in `src/simulations/`. Exercise distinct cameras at ties, dependency order, capacity, overflow, finite fallback, startup, split runs and reset in the graph selector. | implemented / validated |
| MR-06 | Bind physical metadata at WFS close in the fixture. Reject mislabeled, duplicate, stale and corrupt frames, preserve exclusive deadlines and guard delayed commands by occurrence. | implemented / validated |
| MR-07 | Report the failing timestamp, operation, phase and occurrence. Inject failures during a tie, decision and reset, block partial products and compare fresh replay. | implemented / validated |
| MR-08 | Measure paired unpaced 10 ms CPU trajectories, preparation, memory and latency. Compare the same owner operations with direct Julia dispatch and enforce zero warmed allocations. | implemented / validated |
| Replay and API | Seal independent captured streams, preserve provenance and uncertainty, compare commands and images to the independent fixed-step loop, update the guides and reviewed API. | implemented / validated |

The [scheduler tests](test/testsets/simulations.jl) passed 252 assertions.
The [integration tests](examples/integrations/multirate/runtests.jl) passed
738 assertions with native and Proper optics, including a shifted illumination
boundary, poisoned readout storage and replay of the independent loop.
The [paired measurements](examples/integrations/multirate/README.md#phase-4-cpu-verification-2026-12-23)
cover 3,000 trajectories per path. Both warmed paths allocated zero Julia
heap bytes. The benchmark records whole-process peak RSS separately from
retained Julia storage.

The `quality` and `algorithm-graphs` selectors, reviewed API, validation
impact planner, existing RTC integration and optional `test/proper/runtests.jl`
passed locally with Julia 1.13.5. The updated AOS graph selector ran with
four Julia threads to exercise CPU Pyramid partitions. The multi-rate and
Proper tests ran with one Julia thread.
The original root manifest selected AOC 0.18.1 and failed to load
`ModalBases.CompositionPlan`. Initial verification used an isolated project
with the package dependencies, test extras, local AOS and AOC 0.18.9.
After updating the local root environment to registered AOC 0.18.9, AOS
loaded successfully and all 252 scheduler assertions passed with
`julia --startup-file=no --project=. test/testsets/simulations.jl`.
The corresponding commands in a resolved test environment are

```sh
julia --threads=4 --startup-file=no --project="$TEST_ENV" test/runtests.jl quality algorithm-graphs
julia --startup-file=no --project="$TEST_ENV" -e 'include("test/runtests_head.jl"); include("test/reviewed_supported_api.jl"); include("test/ci/test_impact_planner.jl")'
```

The [runtime guide](docs/runtime-dataflow.md#serial-multi-rate-simulations)
defines the owner protocol. `after` declares dependencies and `writes` names
exclusive resources. The caller validates physical storage, units, shutter
coverage and command capacity. The core validates ordering and schedule
capacity. It cannot infer undeclared aliases or qualify a controller for
an instrument. The reviewed CPU scope excludes dynamic insertion, physical
clock synchronization and accelerator execution.

## Phase 4.1 and phase 5 verification

The baseline is main `9a0ef96a` in the checkout above with the phase 4
source, tests, guides, design and fixture still uncommitted. The existing
benchmark directories remain outside this work. The local target is AMDGPU.
CUDA on rtc is deferred until that host is available.

| Finding | Implementation and acceptance | State |
| --- | --- | --- |
| MR-09 | Check the recorded port and physical acquisition in the fixture. Reproduce a missed first decision and reject stale, duplicate and mismatched records. | verified on CPU |
| MR-10 | Remove recursive tuple traversal. Check warmed periodic and mixed replay above 32 operations with captures in different positions. | verified on CPU |
| MR-11 | Preserve the failing owner action and exposure or graph ordinal through the boundary hook. Exercise failure, blocked reads and reset. | verified on CPU |
| MR-12 | Select the earliest declared eligible action among only those due, including delayed starts and finite replay. Keep cycle rejection. | verified on CPU |
| Phase 5 | Compare synchronized AMDGPU results with the same CPU inputs, including reset, ties and failure. Keep CUDA and overlap qualification separate. | AMDGPU verified, CUDA deferred |

### Phase 4.1 review

The added cases failed before the changes with 20 scheduler assertion
failures and 14 fixture assertion failures plus one replay error. After
the changes, `test/testsets/simulations.jl` passed 290 assertions and
`examples/integrations/multirate/runtests.jl` passed 772 on Julia 1.13.5.

- MR-09. The first command record for WFS acquisition 2 now matches the
  periodic 1.2 ms update after a dropped acquisition 1. Both runs match
  again after reset. The captured port and physical ID are checked at the
  application boundary. Only the two documented recorded clocks are admitted.
- MR-10. The generated dispatch uses constant tuple indices only for captured
  drivers. The same 33- and 40-operation runs that allocated 67,232 and
  646,592 bytes respectively allocated zero bytes in three warmed repeats.
  These checks exclude preparation, compilation, reset and exceptional paths.
- MR-11. Invalid rates at 700 µs identify WFS exposure 2 or science exposure
  1. The published time stays at 650 µs. The original exception survives.
- MR-12. Independent enumeration of 12 seeded dependency graphs on periodic
  and captured clocks matched all 24 traces through split runs. The extra
  dependency scan applies only to schedules with forward references.
  Dense forward-reference schedules can cost more CPU time.

Review found no remaining blocker to synchronous device comparisons. Keep
the simulation clock and controller on the host. Check optical graph capture,
transfer completion and failure recovery before considering overlap.

### Phase 5 on AMDGPU

The [device selector and benchmark](examples/integrations/multirate/README.md#explicit-accelerator-placement)
use the phase 4.1 checkout with Julia 1.13.5, AMDGPU 2.13.1, ROCm_Runtime
10.2.2, rocFFT 1.0.41 and KernelAbstractions 0.10.9. The CPU-only project
resolved KernelAbstractions 0.10.10. Both use AOC 0.18.9 and the package
versions above. The Ryzen 7 6800H host reported one Radeon 680M as
`gfx1030`. Runs used one Julia, OpenBLAS and FFTW thread with scalar
GPU indexing disabled.

The CPU fixture still passed 772 assertions. All 3,991 AMDGPU assertions
passed. The device selector compares against a CPU run in the same process,
with identical seed 17, geometry, calibration and controller settings.
It checks every publication for the nominal exact and next-source policies
on native and Proper science, plus native trajectories with a missed first
input, coincident events, offset shutters and arrivals at the exclusive
deadline. Other cases include sparse captured commands, poisoned frame
destinations and nonfinite held rates.

| Quantity | Acceptance | Largest observed difference |
| --- | --- | ---: |
| Next boundary, published time, counts and application time | exact | 0 |
| Applied tilt | absolute ≤ 2 × 10⁻¹¹ m | 1.07 × 10⁻¹⁴ m |
| Residual pupil OPD | norm comparison with relative tolerance 8 × 10⁻⁴ and absolute tolerance 2 × 10⁻¹¹ m | 2.14 × 10⁻¹⁴ m per sample |
| WFS frame | relative norm ≤ 8 × 10⁻⁴ | 1.55 × 10⁻⁷ |
| Final science image | relative norm ≤ 8 × 10⁻⁴ | 1.13 × 10⁻⁷ |

Within each device case, rebuilding the owner and replaying produced an
identical final image. A bad rate stopped the run before publication and
reset restored the reference. In a separate test, an exception after
atmosphere submission retired its ticket before reset and left the pupil
graph untouched. Another test ordered three changing fields on the caller
stream before captured native propagation with a HIP event and checked
conservation of power. These tests cover caller failures and dependencies.
They do not simulate a driver fault or qualify concurrent trajectories.

For one nominal 10 ms run, the 20 completed 4 × 4 Float32 WFS frames carry
1,280 bytes to the host. The 20 mirror fills include the initial zero and
19 Float32 demands. The science image stays resident until inspected.
There are 258 synchronous graph steps, 259 explicit caller-stream waits
and 118 rate validity reductions in the fixture. These counts follow
from the event trace and code. They exclude preparation, validation reads,
internal library transfers and any additional waits inside the backend.

#### Synchronized costs

The [paired benchmark](examples/integrations/multirate/benchmark.jl)
alternates scheduled and direct calls to the same handlers and checks the
final frames and applied tilt after each pair. The CPU trial used
`benchmark(1000)` and the [AMDGPU trial](examples/integrations/multirate/amdgpu/benchmark.jl)
used 100 pairs. Both time the native 8 × 8 trajectory including completion,
excluding compilation, reset and validation. No other test from this task
ran during timing. Values are nearest-rank microseconds per 10 ms of model time.

| Execution | Median | p95 | p99 | Maximum | Warm Julia heap bytes |
| --- | ---: | ---: | ---: | ---: | ---: |
| CPU scheduled | 203.791 | 213.109 | 223.348 | 292.056 | 0 |
| CPU direct | 196.518 | 204.673 | 217.467 | 285.955 | 0 |
| AMDGPU scheduled | 13,065.444 | 13,982.961 | 14,150.433 | 15,256.342 | 105,952 |
| AMDGPU direct | 13,253.095 | 13,999.000 | 14,742.581 | 16,806.474 | 105,952 |

The scheduler added 7.273 µs at the CPU median (3.70%). The GPU paths had
the same allocation count in bytes and similar timings. These results do
not establish a GPU scheduling speedup. For the tiny fixture, keep the CPU
default. A separate 100-replay probe of the captured native science graph
measured a median 2.465 µs for submission, 11.662 µs between HIP events on
the replay stream and 17.192 µs to host completion including event recording.
The HIP interval can include idle time. These overlapping measurements cover
one graph and cannot be added to estimate whole-loop device time.

| Target and path | One warm preparation (ms) | Allocated bytes | Julia `summarysize` (bytes) |
| --- | ---: | ---: | ---: |
| CPU scheduled | 2.898 | 734,504 | 80,521 |
| CPU direct | 1.981 | 651,784 | 76,361 |
| AMDGPU scheduled | 34.786 | 748,560 | 56,700 |
| AMDGPU direct | 80.203 | 694,288 | 52,540 |

The calendar contains 222 entries and 3,904 payload bytes. Julia object
sizes exclude external storage. The HIP pool reported 57,148 bytes with one
live simulation and 4 bytes after release. Its combined high-water mark was
369,692 bytes. Process peak RSS was 1,162,682,368 bytes on CPU and
2,132,439,040 bytes for AMDGPU, including compilation and both owners.
Pool counters exclude external allocations. A single preparation per path
does not characterize startup variability.

The local evidence supports synchronous AMDGPU execution of this example.
Keep overlap disabled. Repeat the trajectory, failure, transfer and timing
checks on CUDA when rtc becomes available. Physical instrument timing and
closed-loop stability remain outside this software check.

## Phase 5.1 local qualification

The work started on main in `~/workspaces/codex/AdaptiveOpticsSim.jl`.
The fast-forward from `9a0ef96a` to `771b910f` brought in the updated CPU
Pyramid FFTs. The existing scheduler, examples, integration changes and
design were uncommitted. The two unrelated benchmark result directories
are outside this work. The checks cover independent CPU trajectories and Radeon execution.
Each trajectory stays synchronous. CUDA is deferred until rtc is available.

| Review finding | Implementation and evidence required | Status |
| --- | --- | --- |
| MR-13 | Retain failed graphs until recovery confirms completion. Reject pending work, test persistent errors, block partial publication and replay after recovery. | verified on Radeon |
| MR-14 | Share device assertions, verify independent photon counts, poison reused products, check physical IDs through wrap and reset, interrupt a dependent submission. | verified on Radeon |
| MR-15 | Trace one warmed trajectory, reduce device rate-check allocations and measure paired runs at multiple resolutions with unchanged timing and calibration rules. | verified on CPU and Radeon |
| CPU threading | Preserve caller FFTW and BLAS budgets. Test multiple independently owned trajectories on a bounded Julia thread team and join failures before reuse. | verified on CPU |

### Changes and limits

The single-trajectory scheduler still executes one timestamp at a time.
For a CPU sweep, `run_until!(runs, stop; workers=2)` validates the input
vector before spawning workers. Workers own disjoint sets of runs, finish
before the caller resumes and return timestamps in case order. Duplicate
owners are rejected. Callers must keep storage inside distinct owners
independent. A batch can allocate tasks and result storage. Each individual
serial trajectory retains the same allocation contract.

The [CPU thread selector](examples/integrations/multirate/threaded.jl)
passed 144 assertions for native and Proper science. The comparison used
seeds 17–20 on a 128 × 128 pupil. The two-worker case used one FFTW and
BLAS thread each. The single-worker case used two of each, configured before
preparation. Both matched serial references after reset. No library or
affinity setting changes during scheduling.

On the Ryzen 7 6800H with inherited CPUs 0–15 and eight physical cores,
20 alternating pairs of four independent native trajectories took 176.220
ms with one Julia worker and 91.027 ms with two at the median, a 1.94×
batch speedup. The p95 values were 178.310 and 92.156 ms. Both timed batches
used single-threaded libraries and excluded preparation and reset. Each
science image matched the saved serial image exactly. These results describe
throughput for independent seeds.

The plant now accepts an even pupil resolution of at least eight and
calibrates the tilt on that grid. The Pyramid still produces the same 4 × 4
input for FilterGraphs. The science grid follows the pupil. The controller,
timing, physical pixel scale of the native focus and one-writer rule remain
unchanged. A real instrument with more controller channels needs separate
measurements.

### Paired measurements

Each trajectory covers 10 ms of model time with seed 17, native science
and exact adoption. Julia 1.13.5, the dependency versions from phase 5,
one Julia, FFTW and BLAS thread, and the Radeon 680M with scalar indexing
disabled were used. Each pair alternated order. Timings include synchronous
completion and exclude compilation, reset and validation. The CPU ran 1,000
pairs at width 8 and 100 at each larger width. The device ran 100 at each
width. No other test from this task ran during measurement. Values below are
milliseconds per trajectory.

| Grid width | Target | Path | Median | p95 | p99 | Maximum |
| ---: | --- | --- | ---: | ---: | ---: | ---: |
| 8 | CPU | Scheduled | 0.202 | 0.213 | 0.226 | 0.252 |
| 8 | CPU | Direct | 0.196 | 0.203 | 0.215 | 0.249 |
| 128 | CPU | Scheduled | 44.328 | 45.348 | 45.546 | 45.810 |
| 128 | CPU | Direct | 44.159 | 45.135 | 46.000 | 46.184 |
| 256 | CPU | Scheduled | 176.930 | 182.473 | 185.892 | 189.287 |
| 256 | CPU | Direct | 176.397 | 181.518 | 183.527 | 209.759 |
| 8 | AMDGPU | Scheduled | 10.106 | 10.797 | 10.942 | 11.070 |
| 8 | AMDGPU | Direct | 10.105 | 10.883 | 11.037 | 13.850 |
| 128 | AMDGPU | Scheduled | 36.587 | 37.635 | 37.823 | 38.996 |
| 128 | AMDGPU | Direct | 36.588 | 37.719 | 38.001 | 40.881 |
| 256 | AMDGPU | Scheduled | 167.349 | 183.959 | 189.054 | 189.910 |
| 256 | AMDGPU | Direct | 168.800 | 184.131 | 186.536 | 187.815 |

At 128 and 256, relative science image errors against the same CPU input
were 1.06 × 10⁻⁷ or less and WFS errors were below 1.12 × 10⁻⁷. Every timed
pair checked the final applied tilt, delivered and applied counts, held
readout and science image. The CPU remains the default. Device performance
depends on grid size, and even the smallest Radeon median exceeded 10 ms.

Warm preparation and retained sizes follow. Each pair of numbers gives
scheduled then direct. Preparation is one observation. Julia summary sizes
exclude external storage. HIP live bytes include one warmed simulation.
Peak HIP usage is the process high-water mark through that grid, including
the paired owners, resets and compilation. The pool reported zero used bytes
after collection at the end of each size.

| Target | Width | Preparation ms | Preparation heap bytes | Julia summary bytes | HIP live / peak bytes |
| --- | ---: | ---: | ---: | ---: | ---: |
| CPU | 8 | 2.58 / 1.60 | 735976 / 653256 | 80529 / 76369 | — |
| CPU | 128 | 56.42 / 58.79 | 30232104 / 30149384 | 14305809 / 14301649 | — |
| CPU | 256 | 244.49 / 258.63 | 120075912 / 119993192 | 57391089 / 57386929 | — |
| AMDGPU | 8 | 34.40 / 77.11 | 751152 / 689424 | 57436 / 53276 | 57160 / 369264 |
| AMDGPU | 128 | 66.75 / 97.11 | 18579512 / 18517784 | 2472796 / 2468636 | 14217152 / 91844304 |
| AMDGPU | 256 | 200.59 / 185.70 | 72772472 / 72676808 | 9747292 / 9743132 | 57628608 / 760699500 |

Process peak RSS reached 1,528,438,784 bytes for CPU and 2,464,731,136
bytes for AMDGPU. For the isolated science graph at widths 8, 128 and 256,
median submission times were 2.655, 3.777 and 2.825 µs. Median HIP stream
intervals were 25.167, 29.214 and 46.607 µs. Median host completion times
including event recording were 35.336, 35.787 and 52.198 µs. The intervals
overlap and include queue effects.

### Whole-trajectory trace and allocations

The [trace procedure](examples/integrations/multirate/README.md#capture-a-warmed-hip-trace)
marked one complete 8 × 8 trajectory after warmup and reset. The reference
retained the original per-interval `all` check. The new device kernel checks
the rate while integrating into private storage. An invalid cell atomically
sets a flag retained by the exposure. The host reads the flag synchronously
before advancing the cursor. Failure invalidates the partial sum until reset.
The flag is cleared at shutter open. Negative values, infinities and NaNs
stop the trajectory at the same interval.

| Measured calls or dispatches | Before | After |
| --- | ---: | ---: |
| HIP graph launches | 59 | 59 |
| Stream synchronizations | 1,247 | 1,129 |
| Stream copies | 201 | 201 |
| Pool allocations | 118 | 0 |
| Rate reductions | 118 | 0 |
| Fused validation and integration kernels | 0 | 118 |
| Total kernel dispatches | 1,567 | 1,352 |

The trace includes internal backend calls. Both runs showed 201 copy kernels.
The integrated device emitted no separate DMA byte records. The known
application payloads after the change include 20 × 64 bytes of WFS images
and 118 × 4 bytes of validation status. These counts do not measure bus
traffic. The profiler reported replacing the HSA queue for interception.
Use unprofiled samples for host latency.

Warmed single-trajectory Julia heap allocation remained zero on CPU. At
width 8 the scheduled and direct device loops each dropped from 105,952
to 11,552 bytes, exactly 118 × 800 bytes saved. The two larger device
sizes also allocated 11,552 bytes per loop. No claim of zero allocation
for the entire accelerator stack follows from the absence of HIP pool
allocations inside this trace.

### Phase 5.1 implementation review

The local acceptance checks passed. CUDA and concurrent device execution
remain outside this result. No change to physical controller gains, command
latencies or default device selection was needed.

- **MR-13.** [The recovery test](examples/integrations/multirate/amdgpu/recovery.jl)
  failed eight assertions before the change and passed 602 afterward. A
  simulated persistent HIP completion error at 700 µs now leaves the
  failed plant installed, last published time at 650 µs and simulation
  stopped. Pending tickets also prevent replacement. A successful recovery
  rebuilds the plant and controller after confirming graph completion.
  All subsequent frames, commands, timestamps and counts matched the fresh
  reference. The fault was injected after a real device wait. Physical GPU
  loss, driver restart and recovery from a hung device were not exercised.
- **MR-14.** The [Radeon selector](examples/integrations/multirate/amdgpu/runtests.jl)
  passed 5,980 assertions. The shared cases include the 11, 10 and 15 electron
  oracles, a deliberately shifted boundary, poisoning before each detector
  overwrite, a missing first command and physical IDs through 10.7 ms.
  Reset replay retained the ordered timestamps, counts, command state and
  copied frames. The HIP case exercised a producer event, interruption after
  consumer submission, completion in the cleanup path and input reuse.
  It does not authorize concurrent graph execution in the simulation.
- **MR-15.** The retained status storage removed the interval allocations
  in the 4, 8 and 128 width probes. Invalid rates never advanced the cursor.
  The private accumulator can be partially written on failure. Publication
  remains blocked through reset. The trace and paired results above apply
  only to these sizes, seed, host and control topology.
- **CPU scheduling.** The scheduler tests passed 302 assertions with one
  Julia thread and 303 with two. Tests cover split runs, duplicate owners,
  stop preflight, invalid worker budgets, worker failure and joining peers
  before reuse. The CPU fixture passed 772 assertions. The API and impact
  planner checks passed 569. The single-trajectory path still allocates zero
  warmed Julia heap bytes in the measured single-thread CPU cases.

Repeat the shared device checks, backend-specific completion and event
tests, and paired measurements on rtc when CUDA is available. No remote
device access was attempted.

## Phase 5.2 parallel CPU branches

The work started on main at `771b910ffdc07b5795cb70cfeb7c8fced8ad87f9`
in `~/workspaces/codex/AdaptiveOpticsSim.jl`. The phase 5.1 scheduler,
fixture, documentation, integration and test changes were uncommitted.
The two existing FFT and propagation benchmark directories were unrelated.

### Scheduling decision

Keep model time separate from execution within a frame. `Simulations`
still orders shutter closure, readout, control, demand adoption and optical
refresh at each timestamp. `ThreadedGraphExecution(2)` gives a prepared
host graph two workers including its caller. The default host path stays
serial. No automatic choice changes FFTW plans, library counts or affinity.

For the [integrated loop](examples/integrations/multirate/Multirate.jl),
`branch_workers=2` prepares one parent graph over two complete synchronous
rate calculations. Their existing subgraphs retain their own buffers.
The loop declares this independence explicitly. It first integrates the
previous rates and builds the pupil. The caller steps the Pyramid while
a helper propagates the science field. Both read the same frozen OPD.
The parent joins them before the scheduler publishes time or overwrites
the pupil. This also applies to a mirror change between atmosphere samples.
The horizon only flushes the old rates. No new exposure or branch starts.

The [graph policy](src/algorithm_graphs/core/threaded_execution.jl) derives
a schedule automatically from declared direct links for any admitted host
graph. Give roots depth 1. Each other node gets one plus the maximum depth
of its direct predecessors. A delayed input reads the preceding frame,
so it adds no dependency in this calculation. Within each level, retain
stable topological order and split into batches no wider than the worker
budget. For width W, prepare at most W − 1 helper tasks once per graph.
The caller signals the active helpers, runs the first job and joins them.
A new batch starts only after the entire previous batch has completed.
Reset is serial. The example rebuilds the plant on cold simulation reset.

There is **no runtime cost metric**. In a graph with A → C and independent B,
A and B can overlap but C waits for both. If A, B and C took 1, 10 and 9 ms
on two cores, the level barriers would need 19 ms. Releasing C as soon as
A finishes could reduce that idealized time to 10 ms. These are illustrative
costs. The two optical branches in this fixture meet at a required join,
so neither has a downstream node that could start early.

| Scheduler | How work is released and placed |
| --- | --- |
| AOS phase 5.2 (`:levels`) | Compile one bounded order of batches from direct links. Julia schedules the persistent tasks. No work stealing between graph lanes or per-node runtime scoring. |
| AOS phase 5.3 (`:ready`) | Release a node on its last direct input. Workers take jobs from a shared FIFO within the frame. No per-node runtime scoring. |
| AOS phase 5.4 (`:ranked`) | Use the same dependency counts. Prioritize the longest remaining direct path using a frozen cost profile. |
| AOS phases 5.5–5.7 | Select a CPU budget for the whole graph before execution. A one-worker winner uses direct execution. A multi-worker winner uses ranked readiness. |
| [Dagger.jl](https://juliaparallel.org/Dagger.jl/stable/scheduler-internals/) | Its dynamic scheduler considers eligible processors, estimated data movement and wait costs. Compatible workers can steal queued tasks. This is relevant to variable-duration or distributed workloads. |
| [PipeWire](https://docs.pipewire.org/page_scheduling.html) | A driver initiates the cycle. Nodes signal their targets as they finish. A target becomes runnable when its own pending dependencies reach zero. A separate unrelated branch need not delay it. |
| [SPECULA/ITERAS][it-loop] | Each process walks the trigger levels. Input generation times can suppress work. An optional allocator decides where objects run before the loop. |

These are design comparisons. No cross-runtime timing comparison was made.
The [expanded three-way review](#graph-processing-review) covers model
time, placement, feedback, observability and replay through phase 5.7.
The [paired CPU runs](#paired-cpu-schedules) measure the effect of
removing barriers on uneven branches. The [ranked measurements](#ranked-cpu-measurements)
evaluate ordering separately.

### Budget and failure rules

- One submitting caller owns a graph. A node must finish synchronous CPU work
  on return. Shared arrays must be read-only. Each branch owns its writes,
  scratch, mutable state, plans and random streams. Hidden resource sharing
  cannot be inferred from a DAG. The policy materializes graph outputs at
  dependency boundaries.
- Set FFTW and BLAS to one before planning parallel work. Preparation checks the
  Julia default pool, Linux physical cores visible to the caller where topology
  is available, and current library counts. The graph rechecks library counts
  on submission. The caller must reserve the cores and exclude hidden teams
  and prebuilt multithreaded plans. Checks do not pin tasks, enforce CPU
  quotas or coordinate unrelated concurrent submissions.
- Owners with inner teams implement `Simulations.simulation_workers`. A
  parallel trajectory batch rejects them before dispatch. For threaded
  libraries, keep graph execution serial and prepare fresh owners after a
  count change. A 256-pixel grid gives a 512-wide padded Pyramid. The
  single-thread tiled strategy can change the concrete workspace type.
- A node error joins all launched siblings. Select the first failing node in
  batch order, retain its captured exception and skip later batches and
  delayed-link commit. Earlier writes can survive. The graph is failed until
  reset. The loop identifies the failed optical action and occurrence, blocks
  products and leaves the last published timestamp unchanged. Ticket rules
  still apply. CPU helpers join during submission.

### Integrated CPU benchmark

**Question.** On two physical cores, can overlapping the two optical
branches reduce the wall time of a 10 ms closed loop while preserving the
serial frames, commands and timestamps? The maximum ideal saving at a
refresh is the shorter branch's time. Dispatch, waiting and contention
reduce that saving. This experiment measures the implemented policy,
including its parent graph and joins.

The [branch selector](examples/integrations/multirate/branches.jl) runs
from the repository root with the integration environment instantiated.
The host was a Ryzen 7 6800H with 8 physical cores and 16 logical CPUs,
Linux 6.12.117+deb13-amd64, powersave governor, inherited CPUs 0–15.
CPUs 2 and 4 are on distinct cores. One benchmark process ran at a time
on this shared host with no isolated cores. One-minute load was around
one during the timed work. Julia 1.13.5 was the installed release.
The project excludes the current LTS 1.10.14. Versions were FFTW.jl
1.10.0, FFTW_jll 3.3.12+0, ILP64 OpenBLAS_jll 0.3.30+1, AOC 0.18.9,
FilterGraphs 0.12.1, FGA 0.14.1 and Proper 0.4.9.

```sh
p=examples/integrations/multirate
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_NUM_THREADS=2
run_cpu_branches() {
    taskset --cpu-list 2,4 julia --startup-file=no --project="$p" \
        --threads=2,0 --gcthreads=1 "$p/branches.jl" "$@"
}
run_cpu_branches --benchmark
run_cpu_branches --benchmark --native
run_cpu_branches --paired
```

Each process used the same seed 17, native Float32 optics, a 4 × 4
Pyramid output, eight signals and one tilt command. Each complete run
had 40 atmosphere samples, 59 rate pairs, 20 WFS closes, 19 command
updates, one science frame and no held or late commands. Before timing,
compare all 20 copied WFS frames, each command and its adoption time,
and the science image against a saved serial trace. Require exact Julia
equality for the branch case. For library comparisons use relative
image norm tolerance 0.0008, absolute command tolerance 2 × 10⁻¹¹ m and
exact timestamps. Check final products and counts after every trial.

Each policy has a separate prepared simulation. The harness warms the
paths, rotates the starting policy and alternates direction between
rounds. Time covers unpaced `run_until!` through the inclusive stop.
Library configuration, compilation warmup, preparation, reset and
reference checks are outside that interval. Reset times and allocations
are in the [850 raw trials](benchmarks/results/platform/2026-12-23-multirate-branches/matrix.csv).
The two libraries share the two-core limit and operate sequentially in
the last column. The branch and serial cases use one thread per library.

| FFTW worker pool | Pupil | Rounds | Serial ms | Branches ms | FFTW ×2 ms | BLAS ×2 ms | Both ×2 ms |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| FFTW.jl default | 8 | 50 | 0.205 | 0.263 | 0.872 | 0.204 | 0.882 |
| FFTW.jl default | 128 | 20 | 43.896 | 35.052 | 40.014 | 43.981 | 40.455 |
| FFTW.jl default | 256 | 15 | 173.710 | 139.249 | 202.239 | 174.160 | 203.952 |
| Native FFTW | 8 | 50 | 0.204 | 0.239 | 2.348 | 0.203 | 2.463 |
| Native FFTW | 128 | 20 | 44.191 | 35.279 | 41.767 | 44.074 | 41.700 |
| Native FFTW | 256 | 15 | 174.883 | 141.049 | 205.353 | 176.021 | 206.259 |

The table reports medians with midpoint interpolation. Branches won all
70 larger-grid rounds and lost every 8 × 8 comparison with serial.
The wide-grid comparison includes the Pyramid layout change. The small
controller provides little work for threaded BLAS. Neither conclusion
selects a default for large reconstructions. The default FFTW.jl pool
reported 407,808 Julia heap bytes per trajectory with two FFTW threads.
The native pool avoided these measured allocations. All branch and serial
trials in the matrix reported zero bytes.

A separate [200 alternating pairs](benchmarks/results/platform/2026-12-23-multirate-branches/paired.csv)
used the default FFTW pool at 128 × 128. Branches won 199 pairs. The
ratio of medians was 1.254×. The p95 and p99 use nearest ranks 190 and
198. The upper tail is descriptive with only two observations above p99.
All samples, including outliers, are retained.

| Policy | Median ms | p95 ms | p99 ms | Max ms | Median reset ms |
| --- | ---: | ---: | ---: | ---: | ---: |
| Serial | 43.692 | 44.946 | 46.168 | 46.372 | 26.996 |
| Branches | 34.849 | 36.173 | 37.252 | 49.440 | 27.057 |

[Five preparations per policy](benchmarks/results/platform/2026-12-23-multirate-branches/preparation.csv)
after compilation had medians of 55.616 and 56.581 ms, respectively.
The serial simulation retained 14,305,809 bytes by `Base.summarysize`
and the threaded simulation 14,307,177 bytes. This estimate omits task
stacks and native resources. Preparation allocated 30,232,552 and
30,251,704 Julia bytes. Peak RSS for the whole paired Julia process,
including compilation and both policies, was 1,283,620,864 bytes.
These are CPU software costs. They give no wall-clock pacing, transport,
instrument, GPU or hard deadline guarantee.

### Phase 5.2 implementation review

**Decision.** Keep CPU branch scheduling opt-in. The measured native loops
benefit at the two larger sizes. The small grid loses time to parallel
execution. The fixed barriers also limit uneven chains. There is no basis
here for a universal size threshold, an automatic cost model or changing
the default. CUDA and device overlap remain separate qualification work.

**Findings and disposition**

- **MR-16 · resolved · medium severity, high confidence.** Independent review
  found that an intermediate version changed the cold preparation constructor
  used in the [spectral replay](benchmarks/results/platform/2026-12-09-sh-mosaic-fitted-spectral/fitted_spectral.jl#L108).
  Only threaded preparation now carries direct links. Confirmed the original
  two-argument constructor on CPU. No CUDA run or CUDA changes.
- **MR-17 · verified · high consequence, high confidence.** A failed branch
  could otherwise leave a sibling writing into reused buffers. The
  [graph tests](test/testsets/threaded_graphs.jl) inject caller, helper,
  simultaneous and later-batch failures with a delayed sibling. They verify
  failure ordering, no delayed commit, no dependent work after failure,
  pending-ticket protection and reset. Native and Proper integration tests
  stop each child in turn and verify action, occurrence, publication,
  joined sibling and exact replay. Failure handling does not roll back
  earlier scientific mutations.
- **MR-18 · measured limitation · medium severity.** The 200-pair series
  reported zero Julia heap bytes on all serial and 198 threaded trajectories.
  Branch rounds 1 and 17 reported 728,488 and 320 bytes. Round 1 also had
  the maximum wall time. No measured GC pause was reported. A separate
  60-pair run under `Profile.Allocs` did not reproduce either nonzero count.
  The cause is unresolved. The zero-byte unit and matrix checks do not
  establish an absolute allocation bound for all Julia runtime activity.
- **MR-19 · first-use cost · high confidence.** The Proper 128 × 128 path
  allocated 199,568 Julia bytes on each first run after reconstruction with
  one or two branch workers. Allocation traces included Proper workspace
  creation in `ensure_fft_real_scratch!`. With the first boundary complete,
  both native and Proper branch checks measured zero Julia heap bytes for
  the remaining interval. This cost is kept separate from native timings.

**Resource and budget checks.** The same default Julia pool with two threads
was admitted on CPUs 2 and 4 and refused a two-worker graph on siblings
2 and 3. The fixture rejects nested trajectory and branch workers and
checks library settings before and after rejection. A local weak-reference
probe stepped and discarded 1,111 independent two-lane test graphs in
batches of 10, 100, 1,000 and 1. After four full collections per batch no
graph or sampled output remained reachable. One idle helper task remained
at each checkpoint. Its job and failure slots were empty. There was no
growth with graph count in this probe. Immediate task reclamation is not
guaranteed.

**Validation commands.** Use the package plus test extras in a temporary
environment as described in phase 4. Test with `OPENBLAS_NUM_THREADS=1` and
`OMP_NUM_THREADS=1`. The final capacity helper factors the Linux mask and
Julia pool limit out of preparation for reuse by the selectors. This cold
refactor followed timing and leaves the timed execution path unchanged.

```sh
julia --startup-file=no --project="$TEST_ENV" --threads=4,0 test/runtests.jl quality algorithm-graphs
julia --startup-file=no --project="$TEST_ENV" --threads=4,0 -e 'include("test/runtests_head.jl"); include("test/reviewed_supported_api.jl"); include("test/ci/test_impact_planner.jl")'
p=examples/integrations/multirate
julia --startup-file=no --project="$p" --threads=1,0 "$p/runtests.jl"
julia --startup-file=no --project="$p" --threads=2,0 "$p/threaded.jl"
julia --startup-file=no --project="$p" --threads=2,0 "$p/branches.jl"
```

All selectors above passed. The final quality and algorithm graph run
passed 3,413 checks including 76 CPU scheduling checks. The API and local
impact checks passed 570, the serial integration 772, the existing batch
and library selector 144 and the optical branch selector 84. The restricted
SMT run passed 305 graph and simulation checks plus explicit pool and
physical-core assertions. No manifest or dependency change is required.

## Phase 5.3 dependency-driven CPU execution

The starting point is the uncommitted phase 5.2 implementation on main at
`771b910ffdc07b5795cb70cfeb7c8fced8ad87f9` in
`~/workspaces/codex/AdaptiveOpticsSim.jl`. Prior documentation, scheduler,
integration, tests and benchmark results remain in the checkout. The
existing FFT and propagation result directories are unrelated.

### Execution contract

Keep the default host path serial. Preserve the phase 5.2 choice
`ThreadedGraphExecution(2; scheduling=:levels)` as the baseline. Add
`scheduling=:ready` for graphs whose paths have uneven costs or widths.
The CPU budget includes the caller. The simulation calendar still decides
when a frame begins, which rates change and when feedback takes effect.
Readiness applies only within a submitted graph frame. It neither skips a
node because its input is unchanged nor advances model time.

- During preparation, assign each node its stable topological index, count
  incoming direct links and seal outgoing destinations. Count and release
  multiple distinct ports from one producer consistently. Omit delayed links.
- On submission, restore counters, enqueue roots in prepared order and
  reserve an initial job for each available lane up to the number of roots.
  Use persistent helpers and an integer queue bounded by the number of
  nodes. A successful completion decrements only its direct successors'
  counters. Enqueue each successor exactly once at zero. An idle worker
  may take that work even while an unrelated branch is still running.
- Serialize queue operations and publication of completed inputs. Run
  numerical work outside the queue lock. Use FIFO admission with stable
  ordering within a release. Independent completion order can vary. Private
  writes, explicit dependencies and node-local RNGs must make successful
  scientific products independent of arrival order.
- When a failure is recorded, stop claiming new work, wake waiters and
  drain every claimed job. Report the earliest prepared index among jobs
  that actually failed. Descendants of failed nodes cannot run. Other
  branches may already have advanced. Skip delayed writes and sequence
  publication, retain the existing fail-stop and serial reset contract,
  and join before returning from submission even for an asynchronous ticket.
- Keep the existing physical-core and library checks. Neither policy changes
  CPU affinity, FFTW or BLAS settings. Use one worker layer at a time.

### Why separate readiness from cost

[PipeWire](https://docs.pipewire.org/page_scheduling.html) provides the
precedent for releasing a target on its last pending dependency. Here a
model-time event starts a bounded frame. No audio driver or wall-clock
pacing is required.

In the local SPECULA checkout at `de9e632b`, ITERAS computes trigger
levels in `iteras/simul.py` and walks them per process in
`iteras/loop_control.py`. Input generation times can suppress a trigger.
Its optional allocator separately profiles processing times, activity,
memory and output sizes, then considers device and MPI placement. The
memory-aware HEFT search in `iteras/allocator/solver.py` starts with
the upward rank from `iteras/allocator/model.py`. This gives us a useful
preparation strategy for phase 5.4.

```text
rank(v) = measured_cost(v) + max(transfer_cost(v, w) + rank(w))
```

Use zero for the maximum over an empty successor set. Profile a disposable
equivalent graph after warmup. Key cached costs by topology, scientific
configuration, array sizes, precision, execution strategy, hardware,
library versions and thread budgets. Rebuild stale entries. Test whether
using rank to select among ready jobs pays for the additional work.
Phase 5.3 uses no measured costs. Phase 5.4 implements the CPU rank and
phase 5.5 admits selected hybrid teams. The [three-way review](#graph-processing-review)
distinguishes these from the ITERAS placement objective.

### Acceptance before timing

Prove a successor can progress while an unrelated root is held, in both
caller and helper directions. Verify fan-in, repeated edges, delayed
feedback, fewer roots than workers, wider frontiers than workers, failed
siblings, reset and ticket ownership. Compare against independent values
and serial replay. Check warmed allocations and bounded storage.

Compare phase 5.2 and 5.3 in one process on two distinct physical cores,
alternating order. Use both an uneven CPU graph with a removable barrier
and the 128 × 128 optical loop whose two branches have a required join.
Expect savings only when a released successor can use an otherwise idle
core. Include all worker waits in the timed interval and report median,
spread, allocations, correctness and limits. Preserve the current defaults.

### Paired CPU schedules

The [comparison](examples/integrations/multirate/readiness.jl) uses the
[phase 5.2 host and package versions](#integrated-cpu-benchmark) and the
same affinity on physical cores 2 and 4 of the Ryzen 7 6800H. The benchmark
runs a single Julia 1.13.5 process at a time on the shared host, with two
default Julia threads, one GC thread, the default FFTW.jl worker pool and
one thread each for FFTW and OpenBLAS. Both policies run the same AOS code
in each process. Warm each preparation five times, alternate which policy
runs first in each pair, and include every wait in elapsed time. The
[reproduction commands](examples/integrations/multirate/README.md) use the
integration environment.

The first graph has two Pyramid sensors. One uses the incoming atmospheric
OPD directly. The other needs the sum of atmospheric and mirror OPDs.
Phase 5.2 waits for the direct sensor before starting the second sensor.
With phase 5.3 the second sensor can start as soon as the sum is available.
Reverse the two roots to exercise both assignments to the caller. Check
the analytical OPD sum, distinct finite sensor rates and exact equality
with copied serial outputs. Poison the published arrays before every timed
`step_graph!` and verify all three products and the sequence afterwards.

The other workload is a complete 10 ms native Float32 closed loop. Its
two rate branches join at every refresh. Check all 20 WFS frames, the 19
commands and their timestamps, the science image and counts against the
serial trajectory before timing. Verify final products and counts after
each `run_until!`. Exclude compilation warmup, preparation, reset, output
poisoning and validation. Report reset separately.

These [2,000 trials](benchmarks/results/platform/2026-12-23-ready-graph/trials.csv)
give 200 pairs per row. Each timing cell gives phase 5.2 followed by 5.3
in milliseconds. Medians use midpoint interpolation. Percentiles use
nearest ranks 190 and 198. The ratio divides the phase 5.2 median by the
phase 5.3 median. Wins count pairs with a lower 5.3 time.

| Workload and first root | Median ms | p95 ms | p99 ms | Max ms | Ratio | Wins |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 128² composition | 1.151 / 0.592 | 1.215 / 0.652 | 1.288 / 0.767 | 1.498 / 0.894 | 1.94× | 200 |
| 128² direct sensor | 1.130 / 0.981 | 1.191 / 1.278 | 1.243 / 1.334 | 1.863 / 1.665 | 1.15× | 139 |
| 256² composition | 5.550 / 2.963 | 6.463 / 3.492 | 6.753 / 3.684 | 7.288 / 4.004 | 1.87× | 200 |
| 256² direct sensor | 4.681 / 2.864 | 5.355 / 3.474 | 5.509 / 3.786 | 6.852 / 3.996 | 1.63× | 200 |
| 128² closed loop | 35.075 / 35.102 | 36.219 / 36.428 | 37.224 / 38.273 | 37.371 / 62.602 | 1.00× | 93 |

**Sensitivity to switching.** In the 128² direct-first case the median for
`:ready` was 0.669 ms when run first and 1.130 ms when run second.
Alternating order means the first schedule in a pair also ran last in
the preceding pair. The [block control](benchmarks/results/platform/2026-12-23-ready-graph/blocks.csv)
repeated each sensor case for 20 pairs of ten consecutive frames per
policy. With all 200 samples per policy retained, the respective median
ratios in table order were 2.08×, 1.97×, 1.98× and 1.95×. The ready
schedule had a lower median in every block pair. Its 128² direct-first
median was 0.568 ms and its maximum was 4.181 ms. The order effect limits
how confidently a single speedup can be applied to other runs. These
measurements do not isolate cache, frequency or worker wakeup effects.

A [fresh-process repeat](benchmarks/results/platform/2026-12-23-ready-graph/repeat.csv)
of the alternating pairs gave sensor ratios of 1.88×, 1.61×, 1.63× and
1.61× in table order. Closed-loop medians were 34.472 and 34.318 ms.
The difference between closed-loop medians stayed below 0.5% in both
runs and reversed direction. In the first run, median reset costs were
27.020 and 27.046 ms. Every timed step or trajectory across all three
files reported zero Julia heap bytes and zero GC time. Reset itself
allocated about 15 MB per trajectory. These are warmed host observations
on one machine. They cannot guarantee zero runtime allocation or a deadline.

### Phase 5.3 implementation review

**Decision.** Keep the ready queue opt-in for graphs with independent
work beyond a barrier. Leave the host default serial and the threaded
default at `:levels`. The current closed loop gains nothing consistent
from changing schedules. For phase 5.4 compare FIFO against measured
remaining-path cost on a graph with more runnable heavy nodes than
workers. Neither the two-sensor graph nor the two-branch closed loop
tests that choice.

- **MR-20 · resolved · low severity, high confidence.** Independent review
  found that the [ready queue](src/algorithm_graphs/core/ready_execution.jl)
  retained a captured exception and its payload after reporting it.
  A regression assertion failed for five failure sets. The submitter now
  clears the slot in a `finally` block after joining the workers. All five
  cases passed with the same assertion.
- **MR-21 · verified · high consequence, high confidence.** Cancelling one
  lane during a queue wait must wake its peers and drain claimed work
  before reset. The [scheduler tests](test/testsets/threaded_graphs.jl)
  interrupt a waiting caller and a waiting helper separately while the
  other lane is blocked inside a node. Both paths preserve the original
  exception, wait for the blocked lane, skip its dependent, and replay
  after reset. Separate tests hold an unrelated root open and observe a
  successor start under `:ready` in both root orders. The queue lock
  orders predecessor writes and counter updates. Each direct port adds
  one count and one release. The depth bound limits a chain to the
  caller alone. Delayed writes remain after the successful join.
- **MR-22 · measured limitation · medium severity.** Closed-loop `:ready`
  maxima were 62.602 and 73.224 ms at rounds 29 and 21. The corresponding
  `:levels` maxima were 37.371 and 40.032 ms. The repeat p99 was 36.799
  and 41.331 ms, respectively. No Julia GC pause was reported during
  either slow interval. There are only two samples above each p99.
  The cause remains unresolved. Before recommending the queue for
  latency-sensitive loops, collect per-node and worker wakeup timestamps
  and correlate the slow frames with OS scheduling on reserved cores.

**Reuse and storage.** Preparation seals the incoming counts, successor
offsets, destinations and roots, with one mutable pending count and one
FIFO slot per node. The shared schedule takes O(nodes + direct links)
storage plus a bounded team. A four-thread stress check ran 10,002 frames
of the delayed-link fixture at each budget of two, three and four workers.
Each sampled warmed step reported zero Julia bytes and the final sequence
and outputs matched. A separate weak-reference check discarded 1,111
stepped two-lane graphs in four batches of 10, 100, 1,000 and 1. After
four full collections at each checkpoint, no sampled queue or output
remained reachable. Three helper tasks remained reachable at each
checkpoint. Their count did not grow with the number of submissions.
Task reclamation can be delayed.

**Final validation.** The [phase 5.2 selectors](#phase-52-implementation-review)
passed on Julia 1.13.5 with one GC thread. The quality and graph suites
passed 3,868 checks, including 522 CPU scheduling checks and warmed
allocation checks on both schedules. API and impact checks passed 570,
serial integration 772, trajectory and library budgets 144 and optical
branches 160. Native and Proper replay matched serial outputs. Both
schedules rejected threaded FFTW and BLAS during preparation and
execution. The fixture also rejected nested trajectory parallelism.
The original two-argument
execution preparation constructor was also checked separately. No
dependencies changed. The project excludes Julia 1.10.14 LTS. This
phase validates CPU execution only. CUDA remains deferred until rtc
is available.

## Phase 5.4 cost-aware CPU scheduling

On 2026-12-24 the working checkout on main in
`~/workspaces/codex/AdaptiveOpticsSim.jl` advanced from `771b910f` to
`52be2222` (AOS 0.4.22 with additional Pyramid changes). Commit `97269410`
preserves the local work through phase 5.3. The earlier FFT and propagation
results remain unrelated. After timing, the second pull merged `d757bbd4`
at `90aadd50`. It changed only the project version to 0.4.23 and the
release runbook. Both scheduler policies used the same optical code.

**Hypothesis.** With two physical cores and more than two ready branches,
giving the longest remaining path the first available worker should shorten
the median frame when FIFO would start that path late. A graph with two
roots and a mandatory join is a control. Keep the calendar, signal order,
delayed commits and worker limits identical. Compare exact serial outputs
before timing and after every measured step. No paced deadline is assumed.

**Approach.** Profile a separate equivalent graph after warmup. Carry a
caller-owned process-local profile, check it against each new preparation
and rebuild stale costs explicitly. Freeze the median per-node times and
compute the upward ranks in reverse topological order. Direct CPU links
bind the same buffers, so transfer time is zero. Delays cross a frame
boundary and contribute no rank. Break ties by prepared node index.
Use the same readiness counters, cancellation and join as phase 5.3.
Measure setup separately and retain the FIFO default for `:ready`.

**Tail investigation.** Repeat the 128² closed loop on CPU cores 2 and 4.
Instrument individual optical branches and model boundaries, separate
wall and thread CPU time, and collect Linux runnable wait counters for
both Julia threads. Compare an uninstrumented control. Report outliers
alongside medians and preserve uncertainty about the original untraced
events.

### Profile and queue contract

Use the [graph API](docs/runtime-dataflow.md#complete-frame-algorithm-graphs)
to profile and prepare a host graph or set `branch_workers=2` and
`branch_scheduling=:ranked` in the multi-rate fixture. The
[profiler](src/algorithm_graphs/core/graph_costs.jl) constructs a
disposable graph from a caller-supplied factory. The factory must provide
separate mutable state, even inside an adapter. It may share immutable
inputs. The fixture builds new optics with a flat pupil. The sensor
benchmark supplies the same nonzero input slopes as the measured graph.

After three warmup frames, take the median of eleven consecutive serial
measurements for each materialized node, in nanoseconds. Each sample
includes the synchronous adapter call. Commit delayed buffers between
frames, outside individual node timings. No production frame runs a
timer or updates a cost. The returned `node_ns` is a named tuple in
prepared order.

The profile is a caller-owned cache entry. Pass it back as `cached` to
refresh on a miss. Passing an incompatible profile to graph preparation
directly fails before the numerical owners are built. The key includes
typed topology, configuration and props, precision and array dimensions,
CPU model, process, Linux affinity when available, Julia version and
pool size, worker budget, FFT provider, FFTW.jl version, planning mode,
library thread counts and BLAS configuration. Keep profiles in the same
process and discard them when changing data-dependent workloads, library
implementations, FFTW wisdom or other hidden tuning. Contents of supplied
inputs and sparse parameters are outside the key. Mutable adapter
configurations require an explicit immutable `graph_node_cost_key`.

The [ranked queue](src/algorithm_graphs/core/ready_execution.jl) uses
checked unsigned nanosecond sums. Reverse traversal costs O(nodes + links).
Order the roots once during preparation. When the last direct input
arrives, insert the newly ready job into the unclaimed suffix in priority
order. This costs up to O(runnable nodes) per release under the existing
lock. It adds one fixed rank per node and keeps the same capacity, worker
and cancellation bounds. There is no preemption, dynamic placement or
wall-clock pacing. Current-frame failure attribution still follows
prepared order among failed jobs that ran.

### Ranked CPU measurements

The [paired replay](examples/integrations/multirate/ranked.jl) compares
phase 5.3 FIFO and phase 5.4 ranked execution within each process. Four
independent 128² Pyramid sensors compete with a fifth that needs a pupil
OPD sum. Each of the four receives a distinct tilt. The fifth receives
a combination of perpendicular tilts. In the uneven cases the fifth
sensor uses a 256² grid. Declare composition last among the roots and
then first. The second ordering tests whether a newly released expensive
node can overtake waiting work. Repeat with five 128² sensors and the
existing 10 ms closed loop to check cases with little scheduling benefit.

Use the [reproduction commands](examples/integrations/multirate/README.md#cpu-thread-budgets)
on the [same host](#integrated-cpu-benchmark), running one benchmark at
a time on allowed CPUs 2 and 4. The two cores are shared with the OS.
Runtime checks confirmed the local AOS 0.4.22 source, AOC 0.18.9,
FilterGraphs 0.12.1, FGA 0.14.1, Proper 0.4.9, FFTW.jl 1.10.0,
FFTW 3.3.11 and ILP64 OpenBLAS. Use Julia 1.13.5 with two default
threads, one GC thread, one FFTW thread and one OpenBLAS thread.
Alternate order for 200 pairs after five
warmups per policy. Measure unpaced elapsed time from submission until
the full synchronous graph return or inclusive loop stop. Exclude
preparation, reset, validation and compilation warmup. Verify the OPD
sum independently. Save finite serial products, poison the live outputs
before each sensor frame and check exact equality and step count after
each. For the loop, validate the full serial trace first and all final
products and counts after each run.

The [first run](benchmarks/results/platform/2026-12-24-ranked-graph/paired.csv)
and [fresh-process repeat](benchmarks/results/platform/2026-12-24-ranked-graph/repeat.csv)
give the following results. Timing cells show FIFO / ranked in milliseconds.
Medians use midpoint interpolation. p95 and p99 use nearest ranks 190 and
198. Ratios divide medians. Wins count faster ranked trials in 200 pairs.

| Case | Median ms | p95 ms | p99 ms | Max ms | Ratio | Wins |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 256² composition last | 3.684 / 2.424 | 3.921 / 3.138 | 4.204 / 3.340 | 4.390 / 4.504 | 1.520× | 199 |
| 256² composition first | 3.720 / 2.469 | 4.027 / 3.117 | 4.300 / 3.290 | 5.161 / 3.357 | 1.507× | 200 |
| 128² composition last | 1.757 / 1.777 | 1.881 / 1.874 | 1.954 / 1.900 | 2.435 / 2.026 | 0.988× | 102 |
| 128² closed loop | 34.779 / 34.891 | 35.997 / 36.074 | 36.563 / 36.413 | 43.234 / 37.396 | 0.997× | 100 |
| Repeat 256² last | 3.671 / 2.470 | 3.910 / 3.132 | 4.098 / 3.202 | 4.416 / 3.293 | 1.486× | 200 |
| Repeat 256² first | 3.593 / 2.458 | 3.785 / 3.093 | 3.983 / 3.185 | 5.199 / 3.260 | 1.462× | 200 |
| Repeat 128² last | 1.769 / 1.685 | 1.878 / 1.779 | 2.055 / 1.799 | 2.481 / 1.887 | 1.050× | 142 |
| Repeat closed loop | 34.973 / 34.986 | 35.895 / 36.060 | 36.347 / 36.528 | 39.143 / 38.261 | 1.000× | 88 |

In a [third process](benchmarks/results/platform/2026-12-24-ranked-graph/blocks.csv)
alternating blocks of ten consecutive sensor frames, the median ratios
were 1.496×, 1.553× and 1.030× in the same sensor order. The ranked
schedule won all 40 uneven block pairs by median time. The other runs
showed inconsistent gains on equal grids. All 4,400 timed samples across
the three comparisons reported zero Julia heap bytes and zero GC time.
The sample count gives limited information beyond p99.

**Setup and reuse.** In the first uneven case the profiler measured
0.014 ms for composition, 2.276 ms for its consumer and 0.552–0.562 ms
per independent sensor. The 2.289 ms remaining path gives composition
priority over every independent sensor. The calculation uses unrounded
nanoseconds. The [first setup](benchmarks/results/platform/2026-12-24-ranked-graph/preparation.csv),
[repeat setup](benchmarks/results/platform/2026-12-24-ranked-graph/repeat-preparation.csv)
and [block setup](benchmarks/results/platform/2026-12-24-ranked-graph/blocks-preparation.csv)
record the individual costs and five warmed preparations for each case.

Across both alternating runs, median fresh profiling of an uneven graph
took 73.126–82.612 ms and allocated about 15.3 MB of Julia storage,
including construction of the disposable graph. A profile hit took
0.277–0.282 ms and allocated 334,160 bytes. Ordinary preparation took
10.707–12.055 ms for FIFO and 10.790–12.068 ms for ranked execution.
Dividing fresh profile time plus the difference in preparation times by
the observed per-frame median saving gives **59–67 frames** rounded up.
This estimate excludes first compilation and applies to these graph and
host configurations. Neither control supports a general break-even rule.

### Closed-loop latency investigation

**MR-22 remains open for the two historical spikes.** The original
62.602 ms and 73.224 ms trajectories have no event or OS trace. They
did not recur in these measurements on the updated upstream optics.
The [Linux diagnostic](examples/integrations/multirate/latency.jl)
found delayed starts and CPU contention during smaller spikes.

The diagnostic repeats the original fixed levels and FIFO comparison,
200 alternating pairs per process, at the original 128² resolution and
CPU affinity. Both processes read the two Julia threads' Linux
`schedstat` counters just outside each timed trajectory. The runnable
wait in the files is summed over both OS threads. The waits can overlap
one another and other useful work. They include unrelated tasks on
those threads and cannot be subtracted from wall time.

The [control](benchmarks/results/platform/2026-12-24-ranked-graph/control.csv)
times the full `run_until!` call. The [instrumented run](benchmarks/results/platform/2026-12-24-ranked-graph/trace.csv)
times each model boundary and records wall and thread CPU times for both
optical nodes during all 59 refreshes. The full trajectory is timed
around the event loop. Retain totals and the slowest refresh per
trajectory. The start gap is science entry minus Pyramid entry, so it
includes dispatch and potentially OS scheduling delay. Both runs check
final serial-equivalent products, timings and counts on every trajectory.

| Probe and schedule | Median ms | p95 ms | p99 ms | Maximum ms |
| --- | ---: | ---: | ---: | ---: |
| Control levels | 34.604 | 35.880 | 36.306 | 40.354 |
| Control FIFO | 34.625 | 35.909 | 37.675 | 42.611 |
| Trace levels | 35.523 | 36.453 | 36.698 | 37.187 |
| Trace FIFO | 35.532 | 36.586 | 36.992 | 41.025 |

The instrumented medians were about 0.91 ms higher, including clock
reads, event recording and process-to-process variation. The trace
reported 320 Julia bytes in levels round 2. All other control and trace
trials reported zero bytes. None reported a GC pause.

- In FIFO trace round 121, the third refresh took 4.206 ms. The science
  node entered 3.710 ms after Pyramid entry. The median gap at the
  slowest refresh of each FIFO trajectory was 0.037 ms. Pyramid used
  0.591 ms wall and 0.590 ms CPU, science 0.166 ms wall and 0.165 ms CPU.
  The workers accumulated 4.637 ms of runnable wait over that trajectory.
  The delay was visible before the second kernel started. This observation
  does not locate the delay within the worker wakeup sequence.
- The three control trials above 40 ms accumulated 5.316–8.687 ms of
  runnable wait. This occurred with both scheduling policies. In the
  [initial pilot](benchmarks/results/platform/2026-12-24-ranked-graph/pilot.csv),
  a 42.895 ms FIFO run had zero recorded wait and its longest optical
  refresh was only 0.841 ms. The pilot lacked totals over all events and
  boxed the timed result, reporting 16 bytes per run. It motivated the
  added totals and typed measurement function.

These observations support CPU scheduling delay as one contributor.
They cannot establish a single cause or a latency bound. Separating
OS wakeup from Julia task dispatch would require matching each worker's
runnable transitions to its recorded start time on reserved cores.
Keep the existing worker policy and avoid a spin loop or automatic
thread pinning on this evidence.

### Phase 5.4 implementation review

**Decision.** Keep the CPU host default serial and the threaded default
at `:levels`. Offer `:ranked` for repeated uneven graphs where starting
the critical path late costs more than profiling and ordering. Use FIFO
when those costs are unknown or there is no useful choice among ready
jobs. The five-sensor results support investigating phase 5.5 budgets.
They give no basis for enabling nested FFTW or BLAS workers.

- **MR-23 · resolved · high severity, high confidence.** The first ranked
  optical preparation called `size` on graph input bindings. Independent
  review identified the same mistake. The [plant](examples/integrations/multirate/plant.jl)
  now reads the bound arrays through `graph_input`. The optical selector
  reproduced the method error and passed after the fix. Both science
  paths verify exact serial replay, untouched live state before stepping,
  both child failures and profile reuse across reset.
- **MR-24 · resolved · medium severity, high confidence.** Independent
  review found the scoped CPU FFT planning mode missing from the cache
  key. The same environment comparison failed before the change and
  passed after adding the effective mode. The
  [regression tests](test/testsets/threaded_graphs.jl) check direct stale
  admission and remeasurement inside `Backends.with_measured_ffts` on
  native FFTW. Sparse data values and imported wisdom still require
  explicit invalidation by the caller.
- **MR-25 · verified · high consequence, high confidence.** A later
  release may outrank earlier roots but must never move an already
  claimed job. A gated test fixes costs independently of the machine
  clock, checks initial assignments, then holds a high-priority root
  open while a newly eligible successor overtakes an unclaimed root.
  Tests also cover ties, overflow, repeated edges, fan-in, simultaneous
  failures, delayed state, reset and warmed allocation. A separate
  delayed recurrence records 3, 6, 12, 24 and 48 across two warmups and
  three measurements. The live copy still starts at 3. Independent
  review confirmed the existing lock and join protect publication.

**Validation.** The [phase 5.2 CPU commands](#phase-52-implementation-review)
on Julia 1.13.5 with one GC thread passed 5,851 checks across the
following selectors, counting repeated runs once.

| Selector | Passing checks |
| --- | ---: |
| Quality and algorithm graphs, including 669 threaded checks | 4,112 |
| Supported API and local test impact | 572 |
| Serial multi-rate integration | 772 |
| CPU trajectory and library budgets | 144 |
| Native and Proper optical branches | 251 |

The broad selectors started on the 0.4.22 source. After the metadata
merge, offline resolution in the temporary test project confirmed
`Base.pkgversion(AdaptiveOpticsSim) == v"0.4.23"`. The 669 threaded and
572 API and impact checks passed again. Julia 1.10.14 LTS is outside
the project's compatibility range. No runtime dependency changed. This
phase tested host execution only. CUDA remains deferred until rtc
is available.

## Phase 5.5 CPU resource allocation

**Baseline.** On 2026-12-24 the pull on main in
`~/workspaces/codex/AdaptiveOpticsSim.jl` found no new commits beyond
`d757bbd4`. The local phase 5.4 baseline is `091af697` on AOS 0.4.23.
The two untracked FFT and propagation result directories are unrelated.

**Hypothesis.** On four physical cores, a whole-frame search should
identify when a different branch count, FFT team or BLAS team improves
the phase 5.4 ranked replay. Compare against both the original two
workers and four ranked workers with the same affinity. A narrow graph
may benefit from library parallelism. A wide one can spend its budget on
independent nodes. Require the same scientific products and ordering.

**Contract before measurement**

- Keep selection explicit and cold. The caller supplies candidate budgets,
  a graph factory, a product check and resource limits. Profile disposable
  graphs only. Build fresh owners after changing FFT counts. Recheck the
  selected configuration before preparing a live graph. Preserve the
  existing serial, fixed level, FIFO and ranked defaults.
- Count the caller in the branch budget. Reserve the branch count times
  the larger numerical team because each synchronous node may run one
  library at a time. Bound the search by the inherited physical-core set
  and Julia pool. Exclude hidden teams. Keep trajectory concurrency off.
  Bound retained graph storage separately from transient preparation,
  native plans, worker stacks and library memory.
- Trial combined teams only inside an explicit budget. Require the native
  FFTW worker policy for combined FFTs. Compare against single-layer
  controls. Require at least a 5% reduction in median time with no
  regression in p95 versus the best single-layer candidate before
  recommending a combined allocation. Treat this as a local selection
  rule. Use independent paired replays to evaluate the actual choice.
- Serialize changes to global library counts. Restore both counts on
  success, rejection, interruption and error. Never change counts during
  a submitted frame or switch FFTW worker implementations automatically.
- Time a complete synchronous step including dispatch, numerical work,
  waits, delayed links and publication. Exclude compilation, construction,
  count changes and validation. Rotate paired order, compare copied serial
  products, record setup and allocations, and retain outliers. These are
  unpaced CPU software measurements. No CUDA work is included.

### Implementation

The [CPU search](src/algorithm_graphs/core/cpu_budgets.jl) is opt-in.
`AlgorithmGraphs.tune_graph_cpu` takes a tuple of `GraphCPUBudget` values
including serial, the graph definition, a factory for independent copies,
a required product check and explicit core and retained byte limits.
The [usage example](docs/runtime-dataflow.md#measuring-a-cpu-budget)
prepares a new owner with the result. The time coordinator, node equations,
graph links, FIFO queue and phase 5.4 path ranking are unchanged.

1. Validate all candidates before building a graph. Reserve
   `workers × max(fftw_threads, blas_threads)` cores within the supplied
   limit, Julia default thread pool and available physical cores. Linux
   uses the calling thread's affinity and sibling topology when available.
   The caller still owns placement and exclusion of unrelated work.
2. For each candidate, set library counts before constructing any plans.
   Use direct host execution for one worker. With more workers, measure
   node costs on a separate disposable owner for 3 warmup and 11 sample
   frames. Rank by the phase 5.4 longest remaining direct path.
3. Prepare another owner and time synchronous `step_graph!` calls.
   Verify the corresponding products after every warmup and measured
   step, outside the timer. Abort on an invalid candidate. Choose the
   lowest median among single-layer policies, then fewer reserved cores,
   then lower p95. A combined candidate needs its separate controls,
   the 5% median gain and the p95 check above. Between qualifying
   candidates use the same ordering. There is no per-frame retuning.
4. Inside `with_graph_budget(choice)`, prepare fresh live owners with
   `execution=choice`. Check the process, host, shape, adapter keys,
   library configuration and planning mode at preparation. Reject reuse
   and check counts again before every submission. Only that budget's
   key and profile accompany the live policy. Finish any outstanding
   tickets before exiting. Scopes reject overlap, including reentry,
   and restore both library counts in nested cleanup handlers.

The per-owner `Base.summarysize` check runs before use and after a timed
trial. It includes reachable Julia products, parameters and scratch.
It cannot prevent a large initial allocation, cap the sum of all owners
or measure transient and native memory. Discard the choice when changing
representative data, hidden plans or FFT wisdom. The caller must exclude
external library users, parallel batches and hidden worker teams.

The [multi-rate plant](examples/integrations/multirate/plant.jl) also
accepts a measured `branch_budget`. Its factory builds independent
Pyramid and science paths at the requested resolution with a tilted
pupil. The two-rate comparison covers that optical graph. The rest of
the closed loop shares the library counts while the single coordinator
continues to own all timestamps. Reset builds fresh plans using the same
choice. Keep the entire loop inside the scope.

### CPU budget measurements

The [commands](examples/integrations/multirate/README.md#cpu-thread-budgets)
and [source](examples/integrations/multirate/budgets.jl) reproduce these
[measurements](benchmarks/results/platform/2026-12-24-cpu-budgets/).
The phase 5.4 controls use the existing `profile_graph_costs` and
`ThreadedGraphExecution(...; scheduling=:ranked, profile)` on the same
checkout and in the same process as the new search. This holds the
runtime, numerical kernels, input arrays and CPU set constant.

- Linux, Ryzen 7 6800H, powersave governor, inherited CPUs 0–15.
  Each process used CPUs 2, 4, 6 and 8 on four different physical cores,
  four Julia default threads, no interactive threads and one GC thread.
  One benchmark ran at a time. The host was shared and unpaced.
- Julia 1.13.5, local AOS 0.4.23, AOC 0.18.9, FilterGraphs 0.12.1,
  FilterGraphAlgorithms 0.14.1 and Proper 0.4.9. FFTW.jl 1.10.0
  reported FFTW 3.3.11 with the native worker pool. BLAS used ILP64
  OpenBLAS_jll 0.3.30+1. Both libraries started at one thread.
- Four independent 128² Pyramids and one behind OPD composition use the
  same fixture as phase 5.4. The last sensor is either 128² or 256².
  Two independent mirrors each apply a dense 16,384 × 256 Float32
  influence matrix with opposite commands. Independent Float64 dot
  products check sampled pixels and the two surfaces must be negatives.
- The limit was 128 MiB per prepared graph. The largest recorded Julia
  sizes were 8,131,136, 13,560,984 and 50,619,265 bytes respectively.
  Search ran twice per case to separate compilation and provider startup.
  Report the second search, with 5 warmup and 41 timed steps per candidate.
  Each candidate starts fresh. The search tests candidates in supplied
  order, so library history and transient load can influence selection.

**Selection.** Each cell gives the median / p95 in ms. The library
columns use FFTW for the sensors and BLAS for the mirrors. The combined
team uses two graph workers and two threads in that library. The other
library always has one thread. Bold indicates the selected candidate.

| Graph and run | Serial | Ranked 2 | Ranked 4 | Library 2 | Library 4 | Combined |
|---|---:|---:|---:|---:|---:|---:|
| 128² A | 2.731 / 2.847 | 1.672 / 1.807 | **1.141 / 1.161** | 2.513 / 3.024 | 2.193 / 2.236 | 1.524 / 1.628 |
| 128² B | 2.684 / 2.785 | 1.706 / 1.814 | **1.139 / 1.190** | 2.414 / 3.330 | 2.222 / 2.444 | 1.469 / 1.509 |
| 256² A | 4.452 / 4.887 | 2.341 / 2.664 | **2.289 / 2.391** | 4.686 / 5.082 | 3.952 / 4.299 | 2.798 / 3.182 |
| 256² B | 4.538 / 5.022 | 2.444 / 2.565 | **2.276 / 2.419** | 4.470 / 4.939 | 3.999 / 4.289 | 2.493 / 2.963 |
| Mirrors A | 0.782 / 0.850 | 0.639 / 0.756 | 0.563 / 0.636 | 0.541 / 0.629 | **0.536 / 0.609** | 1.463 / 15.843 |
| Mirrors B | 0.734 / 0.927 | 0.596 / 0.719 | 0.611 / 0.721 | **0.494 / 0.532** | 0.514 / 0.553 | 0.645 / 12.905 |

**Independent replay.** Prepare new graphs and warm each for five steps.
Each fresh process ran 42 rounds of five consecutive steps per policy,
seven of every possible policy order. Pair by round and frame within
each block. Save and poison outputs separately from timing. Require one
sequence advance and equality with copied serial products, allowing
`rtol = 64eps(Float32)` for threaded library output. The two runs contain
3,780 measured steps. Every timed step reported zero Julia allocation
and zero GC time. Medians use the two central observations and p95 and
p99 use nearest rank. Include every outlier.

| Graph and run | Ranked 2 median / p95 ms | Ranked 4 median / p95 ms | Selected median / p95 ms | Selected p99 / max ms | Wins vs 2 / 4 of 210 |
|---|---:|---:|---:|---:|---:|
| 128² A | 1.718 / 2.090 | 1.171 / 1.430 | 1.174 / 1.728 | 6.244 / 17.135 | 200 / 82 |
| 128² B | 1.727 / 1.914 | 1.132 / 1.370 | 1.155 / 1.645 | 1.711 / 3.264 | 209 / 52 |
| 256² A | 2.352 / 3.078 | 2.282 / 2.568 | 2.316 / 2.621 | 2.722 / 7.123 | 156 / 45 |
| 256² B | 2.360 / 3.056 | 2.320 / 2.574 | 2.323 / 2.594 | 2.692 / 3.883 | 165 / 96 |
| Mirrors A | 0.830 / 15.969 | 0.803 / 11.985 | 0.624 / 1.692 | 14.460 / 15.944 | 198 / 197 |
| Mirrors B | 0.741 / 3.200 | 0.754 / 4.959 | 0.641 / 0.784 | 0.834 / 0.923 | 192 / 198 |

The search found the same four-worker policy in both sensor cases.
Against two workers the median ratios were 1.46× and 1.49× at 128²
and 1.016× in both 256² runs. Four manually selected ranked workers
matched or beat the selected policy on median and p95 in all four
comparisons. The larger sensor limits how much parallel work can hide
its execution. At 128² the 17.135 ms maximum also makes this unsuitable
as evidence of a hard latency bound.

Search cost 754–766 ms, 1,271–1,279 ms and 428–477 ms for the three cases.
Live preparation added 8–45 ms. The CSVs separate cumulative search
allocation from retained bytes. For each run, divide the difference in
setup cost (search plus live preparation minus ranked two-worker setup)
by the median step saving. The estimated break-even points are 1,320
and 1,229 frames at 128² and 33,184 and 32,137 at 256². These estimates
exclude compilation and assume unchanged work per step. When four workers
are already known to fit the sensor workload, skip the search.

**Fixed-count mirror control.** Both ranked policies can run only two
mirror jobs. Interleaving them with threaded BLAS produced 54 and 38
frames of at least 5 ms in run A and 4 and 10 in B. The separate controls
each used a fresh process, 20 warmups and 1,001 steps under one policy.
They used the same four CPUs and fresh plans. All 4,004 steps passed
the product check with zero Julia allocation and GC time.

| Fixed policy | Median ms | p95 ms | p99 ms | Max ms |
|---|---:|---:|---:|---:|
| Ranked 2 | 0.516 | 0.621 | 0.690 | 1.010 |
| Ranked 4 | 0.532 | 0.615 | 0.709 | 1.025 |
| BLAS 2 | 0.520 | 0.765 | 1.546 | 2.084 |
| BLAS 4 | 0.566 | 0.638 | 0.657 | 1.129 |

The apparent BLAS advantage in alternating runs disappeared. Changing
counts, library worker lifetime, cache effects and OS scheduling remain
possible contributors. This comparison does not isolate a cause. It
rules out treating the alternating tails as a reliable steady-state
cost of phase 5.4. Keep two graph workers for these mirrors if choosing
manually. No combined candidate met the admission rule for the mirrors
or the five-sensor cases.

**Pyramid and Proper follow-up.** After fixing MR-29, a 256² closed-loop
smoke test suggested trying two graph workers with two FFTW threads
each. This is an additional workload. The two branches read the same
tilted pupil and write private rates. The [benchmark](examples/integrations/multirate/budgets.jl)
times only their parent graph. The first three cases above preceded
the nested layout fix and used ordinary definitions with fixed types.
The new case exercises the changed layout and exact replay checks.

The pilot identified four FFTW threads as the strongest pure candidate.
Two fresh processes each replayed 48 five-frame blocks per policy,
using all 24 orders twice. Pair the selected graph with both phase 5.4
controls and with a sequential graph using four FFTW threads. Both
ranked controls have only two optical jobs to run.

Both searches selected the combined 2 × 2 policy. Median / p95 in the
search was 3.462 / 3.798 and 3.482 / 3.927 ms, compared with 3.751 /
4.587 and 3.799 / 4.465 ms for four FFTW threads alone. The combined
graph retained 8,542,679 Julia bytes. Selection took 1.69 and 1.70 s.
The table reports independent replays with 240 steps per policy and
zero timed Julia allocation or GC time in all 1,920 steps.

| Policy | A median / p95 ms | B median / p95 ms | A p99 / max ms | B p99 / max ms |
|---|---:|---:|---:|---:|
| Ranked 2 | 4.647 / 4.834 | 4.664 / 4.889 | 5.604 / 5.695 | 5.424 / 5.787 |
| Ranked 4 | 4.742 / 4.932 | 4.834 / 5.098 | 5.453 / 5.742 | 5.769 / 5.884 |
| FFTW 4 | 4.385 / 5.759 | 4.350 / 6.093 | 6.715 / 7.108 | 7.519 / 10.348 |
| Selected 2 × 2 | 3.531 / 4.257 | 3.582 / 4.363 | 4.603 / 4.872 | 4.684 / 4.718 |

The combined policy beat ranked two-worker execution in 236 and 237
paired steps and FFTW alone in 224 and 223. Median speedups were
1.32× and 1.30× over ranked two-worker execution and 1.24× and 1.21×
over four FFTW threads. Excluding the first frame in each block preserves
the ordering. Against ranked two-worker preparation the estimated
break-even points are 1,414 and 1,473 rate updates. This supports
trying the combined team on long, similar optical runs. A 10 ms model
trajectory has only 59 updates. See the [full-loop measurements](#phase-55-full-closed-loop-comparison)
for the effect of including the rest of the simulation.

**Final confirmation.** After the layout fix, the [third replay](benchmarks/results/platform/2026-12-24-cpu-budgets/confirm.csv)
of the original three cases passed all 1,890 product, sequence,
allocation and GC checks. The [search](benchmarks/results/platform/2026-12-24-cpu-budgets/confirm-tuning.csv)
again chose four workers for both sensor cases. Selected / ranked 2 /
ranked 4 medians in ms were 1.117 / 1.654 / 1.111 at 128² and
2.257 / 2.340 / 2.260 at 256². The mirror selection used two BLAS
threads and recorded 0.656 / 0.751 / 0.773 ms under switching. The
fixed-count runs remain the better evidence for sustained mirror work.

### Phase 5.5 implementation review

**Decision.** Keep the default host execution serial and the fixed
threaded default at `:levels`. Use the search to explore an unfamiliar
workload, then confirm the result under sustained operation. For the
five-sensor example use four ranked workers if available. For the 256²
Pyramid and Proper pair, test the 2 × 2 allocation with native FFTW.
The comparison shows the benefit of choosing a suitable team size. The scheduling
algorithm itself is unchanged from phase 5.4.

- **MR-26 · resolved · high severity, high confidence.** The first
  threaded smoke test raised a dispatch ambiguity during admission of an
  ordinary worker policy. One method now computes the reservation for
  both forms of threaded execution. The [original admission tests](test/testsets/threaded_graphs.jl)
  again reject excess workers with the intended error and exercise all
  three schedules.
- **MR-27 · resolved · medium severity, high confidence.** Independent
  review identified a first-frame bias in the pilot. It reapplied library
  settings before every selected frame. The final comparison changes
  policies in balanced five-frame blocks. CSV column `frame` distinguishes
  the first step from the next four. The additional fixed-policy runs
  above prevent a misleading conclusion about steady BLAS performance.
  The Proper follow-up adds the fastest pure FFTW candidate to the
  independent replay as well as both ranked controls.
- **MR-28 · verified with limits · high consequence, high confidence.**
  Process-wide count changes require exclusive ownership. A scoped atomic
  guard rejects nesting and competing tasks without holding a Julia lock
  across a simulation. Regression tests cover restoration after rejection,
  exceptions and interruption, stale settings before node execution,
  delayed state, zero-allocation replay, invalid controls, core overflow
  and memory admission. Synthetic costs exercise both sides of the median
  threshold and a p95 regression. Independent source review confirmed
  the selection and cleanup logic under the exclusive-use contract.
  There is no way here to police other packages changing global settings.
- **MR-29 · resolved · high severity, high confidence.** The first
  256² multi-rate trial rejected an equivalent Pyramid owner when the FFT
  count changed. The single-threaded configuration had a tile workspace
  and the two-threaded configuration had `tiles::Nothing`. All other
  cost-key fields matched. Compare the node names and adapters, boundary
  types, links, immutable adapter keys, dimensions and environment across
  candidates. Bind the full concrete definition type from that candidate
  for its ranked trial and live replay. The [regression tests](test/testsets/threaded_graphs.jl)
  change the scratch type independently of the scientific gain and node
  name. The original 256² native and Proper checks now prepare, execute,
  reset and reproduce the science image with native FFTW workers.

**Validation.** Julia 1.13.5 passed 11,903 checks across these selectors,
counting repeated checks once. The current LTS, 1.10.14, is excluded by
the project's Julia 1.13 compatibility. No dependency changed.

| Selector | Passing checks |
|---|---:|
| Quality and algorithm graphs before MR-29 | 4,163 |
| Additional MR-29 layout checks | 5 |
| Reviewed public API and test impact | 574 |
| Serial multi-rate fixture | 772 |
| CPU trajectory and numerical library budgets | 144 |
| Optical branches, including native and Proper budget replay | 265 |
| Synchronous AMDGPU fixture on Radeon 680M (gfx1030) | 5,980 |

The [CPU commands](#phase-52-implementation-review) used a temporary
test environment with this checkout and the project test dependencies.
After MR-29, repeat runs passed all 725 threaded checks with four Julia
threads, the 56 applicable checks with one, all 57 quality checks,
the API and impact checks and the optical branches. The
[AMDGPU selector](examples/integrations/multirate/amdgpu/runtests.jl)
exercised ordinary device paths with scalar indexing disabled. The CPU
search does not schedule device work. CUDA remains deferred until rtc is
available.

## Phase 5.5 full closed-loop comparison

**Question before measurement.** On four physical cores, does the
two-worker, two-FFTW-thread result for the 256² Pyramid and Proper
rate pair survive calibration, exposure integration, scheduled control,
atmosphere and mirror updates? The 59 updates in 10 ms should be too
few to recover the search. A continuous 400 ms trajectory has 2,399
updates and should recover it if the earlier saving persists. Use the
native science path as a control. Compare the actual selection, even
if the tuner chooses a different budget.

Use two independent processes with the order reversed, one trajectory at
a time. Compare identical seeds, optical grids, clock and command timing.
Measure fresh setup through the final science close and the cost of
resetting and reusing a choice separately. Keep first use separate.
Require agreement with serial frames, commands and acquisition counts.
Look for at least 5% lower median total time in both processes at the
long horizon before recommending the search for these runs. Check p95
on the repeated short runs and report each long run. These are unpaced
CPU simulations. No wall-clock deadline or hardware timing claim follows.

### Method and timing boundaries

The pull on 2026-12-24 merged upstream `b7884f60` with `79ebb8a7`
on `main` at `930fe0b1` in
`~/workspaces/codex/AdaptiveOpticsSim.jl`. The two older untracked
FFT and propagation result directories were left alone. Upstream
added a Pyramid experiment and documentation. Both policies ran on
the same merged AOS 0.4.23 code.

The [harness](examples/integrations/multirate/closed_loop.jl) and
[commands](examples/integrations/multirate/README.md#full-closed-loop-cpu-comparison)
use the [phase 5.5 CPU environment](#cpu-budget-measurements) with Linux
6.12.117, Julia 1.13.5, one GC thread, four default threads and native
FFTW. The Ryzen 7 6800H has one NUMA node and SMT enabled. Affinity
was restricted to CPUs 2, 4, 6 and 8, one logical CPU per physical core.
The governor was powersave. No dedicated CPU isolation or IRQ placement
was applied. No other benchmark or test was run during either process.

The timing starts with policy selection and stops after the last close
and library restoration. It includes rate preparation, atmosphere,
mirror and controller setup, the AOC push-pull calibration, both
detectors, all optical refreshes, shutter integration, scheduled
FilterGraphs calls, command delays, application and frame publication.
The seed is 17, the source period 250 µs, the WFS period 500 µs and the
science period 10 ms. One effective tilt follows each delivered
measurement by the usual timing contract. At the horizon the final
WFS close still awaits its readout.

- **Phase 5.4** profiles the two optical branches and applies
  `branch_workers=2, branch_scheduling=:ranked`. Both libraries have one
  thread. The two-job graph cannot use additional graph workers.
- **Phase 5.5** calls `Multirate.tune_rate_budget` with its default five
  warmups and 21 timed steps per candidate. The comparison includes
  serial, two ranked workers, two or four FFTW threads and a combined
  two-worker, two-FFTW-thread team. BLAS stays at one. The 128 MiB limit
  covers each rate graph. Tuning includes the reference products,
  disposable graphs, profiling and product checks. The chosen counts
  also apply to the rest of the simulation.
- Each process starts with Proper and then runs native science. Process
  A begins with phase 5.4 and B with 5.5. Keep the first call for each
  policy and path separate, then reverse order between pairs. The
  `fresh` rows include a new search for every 5.5 trajectory. The
  `reuse` rows use the second short pair's owners and include reset
  and reconstruction of the plant and controller with retained calibration
  and policy. The execution column measures only `run_until!`.
- Validate all timed final frames and commands against serial products
  outside the timer. Independently compare event histories after reset
  for the first-use pair, the second fresh short pair and the second
  long pair in each process.
  Check each WFS close, command time, image, count and terminal state,
  with zero holds or late deliveries. Require exact replay at one FFTW
  thread. Threaded FFTs use the fixture's relative image tolerance
  8 × 10⁻⁴ and absolute command tolerance 2 × 10⁻¹¹ m.

### Elapsed time including tuning

**The search paid for itself in all four continuous 400 ms Proper
runs.** Median total wall time fell from 12.00 to 9.80 s, a reduction of
18.4%. For a single fresh 10 ms run the search cost more than it saved.
The native path selected the same two-worker team as phase 5.4 in every
search. Charging for that decision increased its median 400 ms total by
8.4%.

The [forward](benchmarks/results/platform/2026-12-24-closed-loop-budgets/forward.csv)
and [reverse](benchmarks/results/platform/2026-12-24-closed-loop-budgets/reverse.csv)
files contain 232 completed trajectories, 856 science frames, 17,120
WFS closes and 16,888 effective commands. Every trajectory passed its
serial checks. Model time is independent of CPU speed. A 400 ms run
closes 40 science images and 800 WFS frames, incorporates 799 commands
and computes 2,399 optical rate pairs without reset.

Each cell below reports phase 5.4 / 5.5 in elapsed ms. Fresh medians
use four observations per policy, two per process. Each column has
its own median. Totals include scope transitions and any remaining
compilation. The profile is part of preparation for phase 5.4 and
part of tuning for phase 5.5.

| Science and model duration | Tuning | Preparation | Execution | Total | 5.5 wins |
|---|---:|---:|---:|---:|---:|
| Proper 10 ms | 0 / 916 | 394 / 234 | 294 / 201 | 714 / 1,391 | 0 of 4 |
| Proper 400 ms | 0 / 872 | 341 / 315 | 11,661 / 8,530 | 12,002 / 9,797 | 4 of 4 |
| Native 10 ms | 0 / 610 | 310 / 311 | 143 / 142 | 453 / 1,143 | 0 of 4 |
| Native 400 ms | 0 / 585 | 304 / 279 | 5,821 / 5,786 | 6,146 / 6,664 | 0 of 4 |

The [A search](benchmarks/results/platform/2026-12-24-closed-loop-budgets/forward-tuning.csv)
and [B search](benchmarks/results/platform/2026-12-24-closed-loop-budgets/reverse-tuning.csv)
record every candidate. The long-run table retains all observations,
including configuration changes. Counts give graph workers × FFTW
threads. All cases use one BLAS thread.

| Process and pair | Proper 5.4 / 5.5 total s | Proper choice | Native 5.4 / 5.5 total s | Native choice |
|---|---:|---:|---:|---:|
| A1 | 12.014 / 9.866 | 2 × 2 | 5.953 / 6.687 | 2 × 1 |
| A2 | 12.566 / 8.879 | 2 × 2 | 6.187 / 6.641 | 2 × 1 |
| B1 | 10.684 / 9.727 | 2 × 2 | 6.283 / 6.730 | 2 × 1 |
| B2 | 11.990 / 11.498 | 1 × 4 | 6.104 / 6.596 | 2 × 1 |

First-use costs are material. From the first call after imports through
the 10 ms Proper close, the first policy in A took 23.92 s (5.4) and
the first policy in B took 29.94 s (5.5, including 15.85 s inside
tuning). The second policies shared compiled code. Native ran after
Proper in both processes. These first observations do not support
a stable cold-start ratio. Specialization for a new choice also cost
586 ms in A's first fresh short 5.5 run and 510 ms in B2's long run.
Both costs remain in the totals.

### Repeated short simulations

After validation and warmup, each process alternated 24 pairs with a
single retained choice. Include the reset and fresh plant construction
on each reuse. Medians, nearest-rank p95 and maxima below pool 48
observations per policy, in elapsed ms. These tail samples are descriptive.

| Path and policy | Reset median | Execution median / p95 | Total median / p95 / max |
|---|---:|---:|---:|
| Proper 5.4 | 118.82 | 287.87 / 301.04 | 410.09 / 529.68 / 544.01 |
| Proper 5.5 | 106.38 | 204.65 / 219.70 | 312.36 / 454.30 / 461.62 |
| Native 5.4 | 119.03 | 142.78 / 145.95 | 262.15 / 400.61 / 405.93 |
| Native 5.5 | 117.81 | 143.23 / 145.54 | 261.40 / 301.95 / 404.82 |

With Proper the selected 2 × 2 team won all 48 execution pairs and 41
of 48 including reset. Charge the actual second fresh pair once, then
add the 24 measured reuses in order. The cumulative saving first
covered the setup difference at run 8 in A and 12 in B. Total elapsed
costs for 25 trajectories fell from 11.15 to 9.04 s in A and from
10.58 to 9.54 s in B. These sums omit diagnostic replays, warmups
and the explicit collection before the series. They estimate the cost of
repeating the same seed with reset. They do not measure a 250 ms
continuous simulation or an independent parameter sweep.

The execution interval allocated 791,392 Julia bytes per Proper run
after first use on both horizons and both policies. Native allocated
zero. Only one execution recorded GC, 1.29 ms on a ranked short
Proper run. Reset and calibration can still allocate and collect.
Each fresh search allocated about 95 MB cumulatively for Proper or
91 MB for native, including the disposable owners. These numbers
do not measure peak process memory.

### Results review

- **MR-30 · supported for this fixture.** The long Proper median total
  fell 23.7% in A and 6.4% in B, passing the predeclared 5% criterion
  in both. The smallest individual reduction was 4.1%. Four long
  pairs are insufficient to establish a latency bound or an exact
  continuous break-even duration.
- **MR-31 · selection varies.** In B2 the combined median was 3.556 ms
  against 3.565 ms for four FFTW threads alone. Combined p95 rose from
  3.698 to 3.981 ms. The 5% and p95 gates correctly chose FFTW alone.
  The search samples one fixed optical input. It cannot predict the
  full trajectory or guarantee the best choice for a particular run.
- **MR-32 · retain the fixed policy for known native work.** Native
  execution medians were within 1% on long and reused runs. Its 25-run
  totals differed by less than 1.5% in opposite directions. Proper
  reuse p95 including reset improved in A but rose from 450 to 457 ms
  in B. Keep the single-writer defaults. Prefer phase 5.4 for one short
  trajectory and phase 5.5 for a long or frequently repeated Proper
  workload like this one. CUDA remains deferred until rtc is available.

### Instrument controller replay

The [optional instrument tests](examples/integrations/multirate/instruments/runtests.jl)
use the adjacent `adaptive-optics-simulations` checkout at `83c846f2`
on `main`. That repository had staged and unstaged work, including
project changes. It remained read-only. A SHA-256 digest per instrument
covers the instrument and mirror descriptions, simulation declaration,
production graph, RTC graph, parameter bindings and FITS bytes in
declared port order.
Use the [separate test environment](examples/integrations/multirate/README.md#instrument-controller-checks)
to avoid adding instrument packages to AOS.

**MR-33 · dependency mismatch in the instrument environment.** Running
its unmodified `test/command_migration.jl` with the working tree's
`test/optical/Project.toml` resolved FilterGraphs 0.11.9,
FilterGraphAlgorithms 0.13.14 and PipeWireAORTC 0.9.1. Admission failed
at Classic's Shack–Hartmann slopes → ordered reconstruction input.
The sensor supplies 188 × 2 values and the older dense vector port
expects a one-dimensional array. FilterGraphAlgorithms 0.14.1 selects
the input shape and coordinate order from the measurement and
reconstructor schemas. With FilterGraphs 0.12.1 and PipeWireAORTC
0.10.1 the same test passed 20 checks, including rejection of nonfinite
feedback, withheld publication, recovery and reset. Only the validation
environment changed. The instrument repository still needs its own
dependency review.

With that environment, `PipeWireAORTC.InstrumentConfiguration` prepared
each production optical model with its seeded detector noise. The test
loaded the corresponding `rtc/graph.conf` and FITS bindings and enabled
closed feedback on private graph instances with the supplied gains.
For 12 consecutive 2 ms exposures, it rounded the simulated detector
pixels to UInt16 on the declared axes and passed the previous constraint
feedback to the controller. Each 277-element command had to be finite
and within ±0.8 µm OPD. The mirror received the command in metres for
the next exposure.

The serial reference used direct `FilterGraphs.process!`. Both ranked
phase 5.4 and tuned phase 5.5 used scheduled inputs. Feedback alone at
exposure start produced no decision. At close the detector completed the
pair and the controller published a measurement with the expected
identity and model time. The first frame matched the zero-command
trajectory and subsequent frames diverged from it. For each policy all
12 detector arrays, pupil OPDs, commands and feedback arrays matched
the serial reference exactly.

| REVOLT controller | Pupil grid | Detector | FITS bindings | Peak absolute command (nm OPD) | Checks passed |
|---|---:|---:|---:|---:|---:|
| Classic, Shack–Hartmann | 240² | 352² | 19 | 327.52 | 7 / 7 |
| Copper, Pyramid | 480² | 64² | 12 | 55.50 | 7 / 7 |

The replay used Julia 1.13.5 on CPUs 2 and 4 with one FFTW thread and
one BLAS thread. Both searches selected two graph workers over serial
execution. Each candidate used a disposable plant with a 1 GiB limit
and checked 26 moving open-loop frames. These fixed-period tests
exercise controller integration separately from the multi-rate benchmark.
They establish neither controller convergence nor a performance ranking.
They exclude transport, hardware and real-time deadline validation.

## Phase 5.5 REVOLT closed-loop comparison

**Question before measurement.** Does the phase 5.5 search recover its
cost in 200 consecutive 2 ms exposures on four physical CPU cores?
Only the atmosphere and mirror can run concurrently before the pupil
sum. The sensor and detector follow in series. A wider FFTW team may
shorten the 32-point Copper Pyramid step, but the search also repeats
that expensive step on several disposable plants. Do not assume the
Proper result transfers to either instrument.

Compare phase 5.4 ranked execution with the five phase 5.5 candidates
used for the preceding full-loop comparison. Charge all setup, including
profiling or tuning, to each new trajectory. Inspect the first 12
exposures separately. Require every scheduled acquisition to return a
complete measurement at the model close, with exact agreement against
direct serial execution for every detector word, pupil OPD, command
and constraint return. Use two independent processes with the starting
policy reversed and two alternating pairs per instrument after warmup.
Recommend tuning at this duration only if median total time falls by at
least 5% in each process. Report all pairs and review frame tails
separately. This is an unpaced CPU simulation with sequential feedback.

### REVOLT workload and timing boundaries

The 2026-12-24 pull merged upstream `13f127ad` into `86764a70`, producing
`7aeff683` on `main` in `~/workspaces/codex/AdaptiveOpticsSim.jl`.
Upstream changed the Pyramid inverse transform strategy. Both policies
used this same AOS 0.4.23 checkout. The two pre-existing untracked FFT
and propagation result directories were unchanged. The adjacent instrument
repository remained read-only at `83c846f2` on `main` with uncommitted
work. The instrument and calibration digests from the
[controller replay](#instrument-controller-replay) matched.

The [benchmark](examples/integrations/multirate/instruments/benchmark.jl)
uses the same exposure loop and calibrated feedback as the replay. Both
instruments use the declared five-layer atmosphere with seed 1 and
detector seed 0. Each frame steps atmosphere and mirror, composes pupil
OPD, simulates the WFS and detector, converts the pixels to UInt16 and
processes both scheduled controller inputs. It saves the returned
constraint feedback and stages the 277 actuator commands in metres for
the next exposure. The last command is available at the horizon. It
would first affect exposure 201.

The [run instructions](examples/integrations/multirate/README.md#revolt-closed-loop-cpu-benchmark)
use CPUs 2, 4, 6 and 8 of the same Ryzen 7 6800H, within inherited
affinity 0–15. Linux 6.12.117, one NUMA node, SMT enabled, powersave
governor, no CPU isolation or IRQ pinning. Each dedicated Julia 1.13.5
process had four default threads, no interactive threads, one GC thread,
native FFTW workers and one OpenBLAS thread. No concurrent test or
benchmark from this task ran during timing. Julia 1.10.14 LTS is outside
the project's compatibility bounds. The optional project used the
controller versions in MR-33 with FFTW.jl 1.10.0, FFTW_jll 3.3.12+0
(FFTW library 3.3.11), OpenBLAS_jll 0.3.30+1, AOC 0.18.9,
FITSIO 0.17.5 and YAML 0.4.18.

Each process runs Classic then Copper. First compute an untimed 200-frame
serial reference for the instrument. Trial 0 records 12 exposures per
policy separately to capture first use and compilation. A starts
with ranked execution, B with tuning. Reverse the order in trial 1 and
restore it in trial 2. Each of these measured trials runs 200 uninterrupted
exposures per policy with a new choice and new controller.

1. Start the total timer before loading the production simulation with
   `InstrumentConfiguration.prepare_system`. Include the serial plant
   built by that API and copying its definition for independent owners.
2. Phase 5.4 profiles the five plant nodes on a disposable graph for
   three warmups and eleven samples and ranks two workers. Phase 5.5
   advances the serial plant for 26 open-loop reference frames, then
   calls `tune_graph_cpu` with graph worker × FFTW thread counts of
   1 × 1, 2 × 1, 1 × 2, 1 × 4 and 2 × 2. The 1 GiB limit applies to
   each prepared candidate's Julia storage. Include graph preparation,
   profiling for the two ranked candidates, five warmups and 21 timed
   steps per candidate with exact detector checks. Selection measures
   plant steps only. The controller participates in the full comparison.
3. Bind the chosen plant, load the RTC graph and its FITS calibrations,
   enable closed feedback and prepare scheduled inputs. Run the loop
   and restore library settings before stopping the total timer.
   Frame intervals include validity checks, a clock read and four
   product copies to preallocated history. They exclude the final
   comparisons. Include any GC and specialization inside the interval.
4. Outside timing, verify the source digests, allocate and pre-touch
   history, collect before each run, compare every saved product with
   the reference and write the CSVs. The reference and history are
   separate from the graph storage limit. No service, device I/O,
   transport, pacing, science camera or independent acquisition rate
   is involved.

The extra work is substantial even before the first closed exposure.
Ranked profiling prepares one disposable plant and evaluates its nodes
for 14 frames. Tuning prepares seven disposable plants, five for trials
and two for profiling. It evaluates 26 serial reference frames, 130
candidate frames and 28 frames of node profiling. Those 184 frames use
the evolving atmosphere and detector with zero mirror command. The
timings include preparation and validation costs, so multiplying the
candidate median by the frame count cannot reproduce the selection cost.

### REVOLT measurements with five candidates

**The full search did not pay for itself on either instrument over
400 ms. Copper also failed exact replay in process B.** The
[A records](benchmarks/results/platform/2026-12-24-revolt-closed-loop/forward)
and [partial B records](benchmarks/results/platform/2026-12-24-revolt-closed-loop/reverse)
include only trajectories that passed the comparison. In B the first
200-frame phase 5.5 Copper trajectory [failed at frame 140](benchmarks/results/platform/2026-12-24-revolt-closed-loop/reverse/failure.txt).
The harness stopped before writing that row and did not run the
second Copper pair. Paired statistics exclude the unpaired B ranked
result. The original instrument tests also passed all 14 assertions
in a separate regression run after the pull.

Times below are elapsed seconds per fresh 400 ms trajectory after the
12-frame trial. Each column has its own median of four observations for
Classic and two for Copper.
Selection includes the ranked profile in 5.4 and the whole search in
5.5. Binding includes live plant preparation and calibrated controller
setup. Total also includes scope transitions and remaining compilation.

| Instrument | Phase | Load | Selection | Binding | 200 exposures | Total |
|---|---|---:|---:|---:|---:|---:|
| Classic | 5.4 | 0.834 | 0.978 | 0.993 | 2.120 | 4.931 |
| Classic | 5.5 | 0.837 | 7.991 | 0.915 | 2.089 | 11.837 |
| Copper A | 5.4 | 0.819 | 3.184 | 0.837 | 31.587 | 36.427 |
| Copper A | 5.5 | 0.820 | 34.514 | 1.013 | 24.258 | 60.604 |

Each total gives elapsed seconds for 5.4 / 5.5. The team columns show the
5.5 graph workers × FFTW threads. Phase 5.4 always uses 2 × 1.

| Pair | Classic total | Team | Copper total | Team |
|---|---:|---:|---:|---:|
| A1 | 4.895 / 11.843 | 1 × 4 | 35.980 / 60.513 | 1 × 4 |
| A2 | 4.909 / 11.682 | 1 × 4 | 36.874 / 60.696 | 1 × 4 |
| B1 | 4.953 / 12.271 | 1 × 4 | 38.639 / mismatch | Unrecorded |
| B2 | 4.964 / 11.831 | 2 × 1 | Stopped | — |

Trial 0 is first use of each policy after the serial reference and
imports. For Classic the first policy took 14.20 s in A (5.4) and
25.29 s in B (5.5). For Copper the first policy took 13.15 and
51.95 s respectively after Classic. These include specialization,
share code with preceding tests and do not measure process startup.

### Copper replay investigation

The 12-frame pilot matched serial execution with one, two and four
FFTW threads. Over 200 frames the two original Copper serial references had
different peak absolute commands, 135.790 nm OPD in A and 124.661 nm
in B. Within B, ranked execution matched the serial reference. The
selected run passed the 26 open-loop checks and diverged in closed
loop. The original failure did not retain the chosen team or individual
product differences. The harness now reports both on mismatch.

A separate [serial control](benchmarks/results/platform/2026-12-24-revolt-closed-loop/planning.jl)
kept the same inputs, one FFTW and one BLAS thread and direct controller
processing throughout. It cleared process-local FFTW wisdom before each
fresh preparation. Repeated Pyramid transforms use measured planning.
The [trace](benchmarks/results/platform/2026-12-24-revolt-closed-loop/planning.txt) shows the following.

- The first replan changed the first photon-rate image by 7.46 × 10⁻⁸
  in relative L² norm. All raw detector words and commands still agreed.
- The second replan changed the first photon-rate image by 7.31 × 10⁻⁸.
  At frame 140, 13 detector words changed by up to 16 counts and all 277
  command values changed by up to 0.1712 nm OPD. The first mirror and
  pupil differences followed at frame 141. Atmosphere OPD and constraint
  returns agreed throughout. The two peak commands matched those of B
  and A respectively.
- Restoring the initial FFTW wisdom recovered all seven products at
  every frame. Replanning alone can reproduce the discrepancy. This
  isolates a numerical sensitivity in the serial loop. The original
  failed run's FFT plans were not saved, so its exact decomposition
  remains unknown.

### Copper with fixed FFT planning

For a separate comparison, keep the same 200-frame exposure contract,
affinity and four Julia threads. Hold FFTW and BLAS at one thread as
in the original instrument replay. Compare ranked phase 5.4 with
`tune_graph_cpu` over serial and two ranked workers. Phase 5.5 still
pays for its serial reference, profile and both candidates (92 frames
of work). The [forward process](benchmarks/results/platform/2026-12-24-revolt-closed-loop/forward-fixed)
exports FFTW wisdom after the untimed serial reference. The
[reverse process](benchmarks/results/platform/2026-12-24-revolt-closed-loop/reverse-fixed)
imports it before preparing its own reference. The two serial histories
of raw pixels, commands, constraint returns and pupil OPDs had identical
SHA-256 digests (`942fb82b82aa5f2231705755891851b38171d215706a93cf4d3891772750bce0`).
These results are separate from the original search.

Both policies matched every product for all 200 exposures in all four
pairs. Median elapsed time rose from 36.706 to 51.881 s (+41.3%).
Profiling took 3.034 s against 17.424 s for the restricted search.
Execution alone took 32.034 and 32.371 s respectively.

| Fixed FFT pair | Total seconds 5.4 / 5.5 | 5.5 graph workers |
|---|---:|---:|
| A1 | 36.846 / 51.902 | 2 |
| A2 | 36.566 / 51.860 | 1 |
| B1 | 36.397 / 51.222 | 2 |
| B2 | 37.025 / 52.942 | 1 |

### REVOLT results review

Elapsed milliseconds per frame below include the full feedback path
and telemetry copies. Pool only complete 200-frame pairs. Each cell
gives median / nearest-rank p95 / maximum. The last column gives
the median sum of the first 12 frame intervals per trajectory, 5.4 /
5.5. Those sums exclude setup. The frame samples share plant state and
provide descriptive tails only.

| Instrument and search | Frames per policy | Phase 5.4 | Phase 5.5 | First 12 (ms) |
|---|---:|---:|---:|---:|
| Classic, five candidates | 800 | 10.57 / 11.02 / 11.78 | 10.38 / 11.06 / 11.89 | 126 / 125 |
| Copper A, five candidates | 400 | 158.31 / 161.25 / 173.92 | 120.60 / 126.71 / 143.44 | 1,903 / 1,453 |
| Copper, fixed FFT | 800 | 160.16 / 162.30 / 173.05 | 161.38 / 167.45 / 182.09 | 1,918 / 1,940 |

Median cumulative Julia allocations during selection rose from 0.410
to 2.883 GB for Classic and from 0.421 to 2.946 GB for Copper A.
The restricted Copper search allocated 1.265 GB. The largest candidate
retained 415.2 MB. Peak process RSS reached 3.42 GB across all owners,
compilation and reference histories. These measures have different
scopes. Every paired 200-frame execution logged zero GC time. Execution
allocated 44,800 bytes per trajectory except for three phase 5.5 runs
with further compilation (about 6.76 MB each). Total timers include
setup GC. The frame clock starts inside the execution call, so dispatch
and compilation before frame 1 can make execution longer than the
sum of the frame intervals.

- **MR-34 · keep ranked execution for fresh Classic runs.** Phase 5.5
  cost 2.40 times as much overall. Its execution median fell 2.0% in A
  and rose 0.3% in B. It chose four FFTW threads three times and the
  ranked two-worker team once. No consistent execution gain offsets
  the extra preparation.
- **MR-35 · Copper needs a replay check after tuning.** The two valid
  five-candidate pairs both chose four FFTW threads. Execution fell
  23.2% but total time rose 66.4%. A 26-frame detector check missed the
  longer feedback divergence. Keep the one-thread FFT plan fixed for
  strict replay. Validate the complete seeded feedback history before
  reusing any alternative plan. The restricted search also missed the
  5% gate in both processes.
- **MR-36 · no general break-even claim.** At the observed Copper A
  rates, an extra 31.5 s of setup divided by a 36.6 ms saving per
  exposure suggests about 860 exposures (1.72 s of model time). That
  extrapolation assumes constant costs and successful replay. Neither
  was verified over that horizon. Retain current defaults and use phase
  5.4 for these 400 ms runs. These measurements establish no hardware
  deadline, convergence or transport result. CUDA remains deferred to rtc.

## Phase 5.6 validated CPU replay

**Question before implementation.** Can a validated decision avoid
repeating the phase 5.5 search for an identical closed-loop workload,
including in a new process? Expect a miss to cost at least a search.
Test whether hits reduce total time by 5% or more against both fresh
policies on each instrument. Compare reuse of the older policies too.
No policy qualifies on speed alone.

- Keep phase 5.4 ranking, phase 5.5 candidate admission and selection,
  the single time coordinator and all defaults. Make reuse opt-in. Use
  a bounded local record with the selected candidate and node costs.
  Reconstruct the process-specific profile and prepare fresh owners.
  Never save a graph, controller, RNG, native handle or executable object.
- Match graph, workload, planning environment, candidate order and limits.
  Keep FFTW wisdom in a separate trusted local file. Include representative
  data, seed, calibration, solver versions, horizon and the serial history
  in the workload identity. A stale or corrupt record must not bypass
  admission. Changing plans can still change the optical products.
- Run the full requested trajectory privately, even on a hit. Check
  acquisition decisions, every detector word, pupil OPD, command and
  constraint return against the corresponding serial exposure. Publish a
  decision only on success. On a numerical mismatch, retry once with
  fresh serial owners and require the same check. Propagate failures,
  interruptions and incomplete runs. Never silently relax tolerances.
- Compare all three phases on the pulled revision for 200 consecutive
  2 ms exposures. Charge a miss for profiling, search, validation and
  persistence. Report hit cost separately and account for the initial
  investment. Rotate order, separate first use and preserve failed
  attempts. Keep the two instrument models, noise and gains unchanged.

### Implementation and ownership

The [replay API](docs/runtime-dataflow.md#reusing-a-validated-cpu-decision)
adds a cold entry point in [GraphCore](src/algorithm_graphs/core/cpu_replay.jl).
`replay_graph_cpu!` uses the existing candidate checks even on a hit.
It takes a factory for fresh definitions, a function that builds the
phase 5.5 verifier only on a miss, and a callback for one complete run.
The caller controls all scientific checks and private result storage.
No cache access, timing or validation callback is added to `step_graph!`.

1. Match the versioned graph cost key with only the process ID removed.
   Include the CPU, Julia pool, affinity, BLAS and FFT environment,
   AOS version, candidate tuple, search settings, horizon and limits.
   The mandatory workload key covers input contents, calibration,
   hidden planning state and changes that the adapter keys cannot see.
   A display representation can change or omit details. The digest
   identifies a performance hint and never establishes correctness.
2. A single-writer local directory holds checksummed decimal records.
   Read at most 96 bytes plus 21 per node. Reject malformed or misplaced
   records and search again. Rebuild ranked costs in topological order
   under a new process key. Prepare and recheck graph storage and
   library counts under the budget on every attempt.
3. Require a completed, healthy graph at the requested sequence and
   an explicit Boolean result. A numerical rejection invalidates a
   cached entry. Retry a nonserial budget with the baseline 1 × 1 × 1
   budget and a fresh controller. Cache only the accepted decision
   by renaming a temporary file. Never retry an exception, a failed
   serial comparison or an incomplete trajectory. Callers must keep
   results private until return. This retry contract excludes live I/O.

### Phase 5.6 REVOLT protocol

The 2026-12-24 pull merged upstream `bcb2fb4c` and local `71724e26`
on `main` at `bb7ccc17` in `~/workspaces/codex/AdaptiveOpticsSim.jl`.
Only the older FFT and propagation result directories were untracked.
The pull changed Pyramid optics and bumped AOS to 0.4.24. All phases
run on the same updated code, with the same
[instrument inputs, host and thread limits](#revolt-workload-and-timing-boundaries).
The adjacent instrument checkout at `83c846f2` remains read-only with
pre-existing changes. Check instrument and ordered calibration digests
before preparing the benchmark.

The [driver](examples/integrations/multirate/instruments/replay.jl)
and [instructions](examples/integrations/multirate/README.md#validated-revolt-replay)
use one writer process followed by a reader. Both run Classic and
then Copper. Clear FFTW wisdom between instruments. The writer saves
its planning data after validated searches. The reader imports those
plans before computing its independent direct serial history and
requires an identical digest. The workload key includes that digest,
the instrument digest and controller package versions.

- Round 0 exercises all policies on the 12-frame prefix with separate
  cache entries. Keep this first use separate from the 200-frame runs.
- Rounds 1 and 2 each repeat profiling in 5.4 and the five-candidate
  search in 5.5. Phase 5.6 populates two independent entries in the
  writer and requests them in the reader. Reverse policy order between
  rounds and processes. Phase 5.5 occupies the middle position.
- Round 3 reuses the second round's profile, choice and decision file
  respectively. Every run still prepares a new plant and controller.
- Start total time before loading the production declaration. Charge
  selection, live preparation, RTC and FITS bindings, the entire loop,
  four product copies per exposure, exact comparison, retry, library
  restoration and any cache writes. Selection includes the serial
  open-loop reference on a search. Record shared serial closed-loop
  reference generation and planning import separately. Exclude CSV
  logging, allocation and poisoning of the shared history and explicit
  pre-run GC. Retain all compilation, GC and outliers inside timing.

### Phase 5.6 measurements

The [writer](benchmarks/results/platform/2026-12-24-validated-replay/writer)
measures two misses per instrument. The
[reader](benchmarks/results/platform/2026-12-24-validated-replay/reader)
reuses those two decisions after a restart. Both processes generate
matching 200-frame serial histories. Each total below is elapsed seconds
through validation and library restoration. Each row is a separate
400 ms simulation per policy. The last column gives the selection
portion of the totals, including profiling on 5.4, in the same order.

| Instrument and round | 5.4 fresh | 5.5 fresh | 5.6 | 5.6 source | Selection seconds, 5.4 / 5.5 / 5.6 |
|---|---:|---:|---:|---|---:|
| Classic writer 1 | 5.063 | 12.000 | 11.990 | Miss | 1.159 / 8.072 / 8.069 |
| Classic writer 2 | 4.771 | 11.748 | 11.982 | Miss | 0.952 / 8.023 / 8.067 |
| Classic reader 1 | 4.978 | 11.788 | 3.926 | Hit | 1.151 / 8.041 / 0.006 |
| Classic reader 2 | 4.997 | 11.754 | 3.713 | Hit | 0.982 / 8.018 / 0.006 |
| Copper writer 1 | 37.697 | 61.440 | 61.746 | Miss | 3.340 / 35.299 / 35.280 |
| Copper writer 2 | 37.226 | 61.836 | 61.077 | Miss | 3.156 / 35.282 / 34.922 |
| Copper reader 1 | 36.441 | 61.387 | 25.693 | Hit | 3.240 / 34.761 / 0.006 |
| Copper reader 2 | 36.575 | 60.026 | 25.841 | Hit | 3.217 / 34.616 / 0.006 |

Reference generation is a real prerequisite when no serial history
exists. It ran once per instrument in each process, including common
first-use compilation. It took 41.65 and 41.71 s for Classic and
50.19 and 47.86 s for Copper. Importing the two planning files took
0.80 and 0.57 ms respectively. The first 12-frame policy then took
14.61 s for Classic and 13.17 s for Copper in the writer (5.4), and
25.71 and 49.96 s in the reader (5.6 with separate cold entries).
The 200-frame totals describe warmed Julia processes.

Charge each policy one writer run and its corresponding reader run.
Using the medians of the two pairs gives the following elapsed seconds.
The last column adds both processes' reference and import times once,
as if the reference had to be regenerated each time. Neither column
charges the separate 12-frame pilot or Julia process startup.

| Instrument | 5.4 / 5.5 / 5.6 with available histories | Including both reference preparations |
|---|---:|---:|
| Classic | 9.91 / 23.65 / 15.81 | 93.27 / 107.01 / 99.17 |
| Copper | 73.97 / 122.34 / 87.18 | 172.01 / 220.39 / 185.22 |

Round 3 gives the comparable case where **all** policies reuse a
decision in the same process. Elapsed seconds include new physical
and controller owners. Each row is a single run per policy.

| Instrument and process | 5.4 profile | 5.5 choice | 5.6 record |
|---|---:|---:|---:|
| Classic writer | 3.902 | 3.901 | 3.701 |
| Classic reader | 3.934 | 3.855 | 3.736 |
| Copper writer | 34.800 | 26.012 | 26.389 |
| Copper reader | 34.800 | 26.280 | 25.760 |

Reader frame times in rounds 1 and 2, pooled over 400 exposures per
cell, are median / nearest-rank p95 / maximum in elapsed milliseconds.
The samples share state and support no deadline claim.

| Instrument | 5.4 | 5.5 | 5.6 |
|---|---:|---:|---:|
| Classic | 10.76 / 11.08 / 11.60 | 10.35 / 10.94 / 13.57 | 10.22 / 10.98 / 13.59 |
| Copper | 158.00 / 160.30 / 164.51 | 120.89 / 127.16 / 182.28 | 120.39 / 125.65 / 129.82 |

All 36 long loops allocated 44,800 Julia bytes each during execution
with no recorded GC in that interval. Total median cumulative Julia
allocation in reader rounds 1 and 2 was 1.29 / 3.76 / 0.88 GB for
Classic and 1.34 / 3.86 / 0.92 GB for Copper in phase order. The
combined process peak reached 3.51 GB. Selection records took 67 bytes
each for these one-worker choices. The separate FFTW files occupied
26,659 bytes for Classic and 10,426 for Copper.

### Phase 5.6 review

- **MR-37 · hits pass the 5% criterion.** Median Classic totals in the
  reader fell from 4.988 s (5.4) and 11.771 s (5.5) to 3.819 s (5.6).
  Copper fell from 36.508 and 60.706 s to 25.767 s. That saves 23.4%
  and 29.4% respectively against fresh ranking, and 67.6% and 57.6%
  against fresh tuning. All four full decisions selected one graph
  worker with four FFTW threads. Phase 5.5 selected two FFTW threads
  once for Classic and four otherwise. The reader hit both independent
  records on each instrument. Full-history comparison cost 7.4–8.9 ms
  per 5.6 Classic loop and 18.5–19.1 ms per Copper loop.
- **MR-38 · the first search still matters.** Miss totals were within
  1% of fresh 5.5 medians. Against fresh 5.4, the median miss premium
  was 7.07 s for Classic and 23.95 s for Copper. Divide by reader savings
  of 1.17 and 10.74 s per hit and include the first run. At those rates
  the first whole run with cumulative savings would be run 8 for Classic
  and run 4 for Copper. This extrapolates from two records per instrument.
  It assumes stable costs, identical workloads and a serial reference
  shared by all policies. Generating a new reference solely for 5.6
  would outweigh the saving on a single hit.
- **MR-39 · retain the existing defaults.** Prefer ranked execution for
  an isolated run. Use validated replay across restarts for repeated,
  identical trajectories with reference data. The median benefit over
  reusing an existing 5.5 choice in one process was 4.1% on Classic
  and 0.3% on Copper, below the gate. First dispatch of the older reuse
  paths included specialization. The useful gain is avoiding repeated
  selection across processes. There is no evidence of faster underlying
  operators from caching.
- **MR-40 · verification and limits.** All 7,344 scheduled exposures
  including warmups matched direct serial histories. No optical retry
  occurred. This does not establish invariance to replanning. The
  [scheduler tests](test/testsets/threaded_graphs.jl) perturb a delayed
  graph after the short verifier window and check rejection, independent
  serial retry and replacement of the bad decision. An independent
  review found that a terminal failure could lose completed attempt
  diagnostics. The driver now flushes those rows before rethrowing.
  A synthetic rejection checked the output. CUDA remains deferred to
  rtc. No instrument checkout, hardware service or GPU was modified.

The isolated Julia 1.13.5 test environment used local AOS 0.4.24 with
the project dependencies and test extras, AOC 0.18.9, FixedSizeArrays
1.5.2, KernelAbstractions 0.10.10 and Aqua 0.8.19. The four-thread
`quality` and `algorithm-graphs` selectors, reviewed API and impact
planner passed 4,874 assertions in total, including 60 for validated
replay. The focused threaded tests also passed separately. Use the
[selector commands](#phase-52-parallel-cpu-branches) with these versions.
Julia 1.10.14 LTS is outside AOS compatibility.

## Phase 5.7 staged search and reference reuse

On both full REVOLT loops, test whether fewer disposable steps and graph
preparations cut warmed first-search time by at least 30% against phase
5.6. On a valid restart require zero serial exposures, zero search steps
and the same checks on all 200 scheduled exposures. Flag a warmed median
frame slowdown over 5% or any additional frame-loop allocation. Keep the
defaults, limits, control pairs and 21-sample confirmation rule. Screening
can miss the best team. Measure both selection and the resulting trajectory.

Use the same 4-core host budget, 2 ms model period, gains, seeds and files
as phase 5.6. Compare phases 5.4–5.7 on the merged source. Separate first
use in a new Julia process from warmed searches, reuse and frame execution.
Charge serial preparation, planning, compilation, validation, persistence
and retries to the run that incurs them. Check corruption, invalidation and
a late mismatch independently. Keep the optical reference outside the
generic scheduler. No CUDA or hardware transport is involved.

### Decision and ownership

The [CPU search](src/algorithm_graphs/core/cpu_budgets.jl) and
[validated replay](src/algorithm_graphs/core/cpu_replay.jl) accept
`expected_frames`. Leave it unset for the phase 5.5 search. Set it to
the total frames the caller expects to execute under this decision,
including repeats. The replay horizon still determines how many frames
must be validated on each invocation. A change in the expected total
invalidates the performance decision. No scheduling policy, worker
count or library default changes. No new callback runs in `step_graph!`.

1. Admit the whole candidate set and fully measure the serial control.
   Test single-worker library teams in descending core count, then
   graph teams, then combined teams. Skip a challenger if even ideal
   linear scaling over N expected frames would save fewer steps than
   its trial costs. For P reserved cores this requires N × (P − 1) ≥
   warmup + samples + profiling steps.
2. With multiple graph workers, reuse the 3 + 11 node profile and the
   same direct-link dependency graph used for ranking. Estimate the
   fastest possible frame under those costs as the larger of the
   critical path and total node work divided by graph workers. Delayed
   links cross frame boundaries. The profile is specific to this library
   budget. For library scaling use real whole-graph pilot timings so
   adapters need no new FFTW or BLAS annotations.
3. Let B be the fastest accepted median so far, E the candidate estimate
   and S the number of trial steps still to run. Require E < B and
   N × (B − E) ≥ S × E. Apply this first to a branch estimate, then to
   the median of the last three warmups with S = 21. Check every warmup
   and confirmation step against the moving open-loop verifier. Use a
   fresh owner after profiling and for the actual closed loop.
4. Only confirmed timings enter `measurements`. Both separate controls
   must finish before a combined team is eligible. It still needs a 5%
   median gain and no p95 increase over the best confirmed pure team.
   The pilot can discard a winning team or a required control. Estimates
   ignore future setup and compilation. The independent comparison uses
   actual paid time, including discarded work.

The [reference cache](examples/integrations/multirate/instruments/reference_cache.jl)
belongs to the example. A serial run with the direct controller produces
one SHA-256 per named product per exposure. Include element type, shape
and column-major bytes, preserving even the sign of zero. Require finite
serial products. Ordered hashes occupy 25,600 bytes. A full history digest
and record checksum bring the file to 25,664 bytes. Neither graph nor
controller state is serialized. Save current scheduled products in
poisoned private storage and hash them after the last frame. Compare
the first divergent exposure by product. The existing scheduled input
checks independently enforce the two acquisition IDs, timing, outcome,
missing ports and availability at each step. Hashes give byte-level
evidence subject to collision risk. They cannot provide residuals or
replace validation of the physical model.

The reference key covers the pinned instrument and calibration files,
seeds, horizon, controller contract, resolved dependency manifest, local
AOS sources and extensions, reference code, precision environment, CPU
and numerical libraries. New scientific inputs need an updated trusted
instrument digest. The input loader rejects unreviewed file changes
before any cache lookup. Keep the cache local with one writer. Checksums
detect damage and cannot authenticate an untrusted writer.

- Restore the serial wisdom before preparation. Bind the reference to
  its exact plan file. Regenerate the direct trajectory on missing,
  incompatible or corrupt reference data. An optimized snapshot has
  its own checksum, reference identity and generation identifier.
  A missing or failed import starts a separate CPU decision using
  the serial wisdom. The valid reference survives. The reverse path
  conservatively invalidates both when the scientific identity changes.
- Limit wisdom payloads to 1 MiB, read at most one byte beyond a record
  limit, refuse file symlinks and publish by same-directory rename.
  A new generation becomes reusable only after trajectory validation.
  Keep plans out of version control. Erase the private experiment
  directory after retaining the CSVs when reuse is no longer needed.
- On numerical rejection restore serial wisdom before constructing a
  fresh plant for the scheduler's single serial retry. Regenerate the
  direct history for diagnosis and fail on any reference drift. A
  terminal error preserves completed attempt rows. An exception or
  incomplete trajectory cannot be accepted as a successful replay.

### Phase 5.7 REVOLT protocol

On 2026-12-24 the first pull merged `fffd9079` (AOS 0.4.25) into
`2a1044c2` at `bb54f6d8` on `main` in
`~/workspaces/codex/AdaptiveOpticsSim.jl`. The second pull found no
new changes. Both original untracked platform result directories
remain untouched. The adjacent `adaptive-optics-simulations` checkout
at `83c846f2` had local changes and was read-only. Both pinned instrument
and calibration digests matched. All four policies use this same graph
source and the [previous workload and machine](#revolt-workload-and-timing-boundaries).
The instrument project used local AOS 0.4.25, FilterGraphs 0.12.1,
FilterGraphAlgorithms 0.14.1, PipeWireAORTC 0.10.1 and AOC 0.18.9.

The [driver](examples/integrations/multirate/instruments/restart.jl)
and [commands](examples/integrations/multirate/README.md#cold-revolt-restarts)
give each phase and instrument its own Julia 1.13.5 process. Use four
physical cores, one OpenBLAS thread and native FFTW. Keep one active
workload. Start with the same five candidate budgets as phase 5.6 at
a 1 GiB cap per graph. Use `expected_frames=2000` in 5.7 to model ten
planned uses. Each measured loop is still one 200-exposure run. Never
divide its selection cost by ten.

- Start an empty 5.7 writer per instrument to generate paired serial
  plans. The other three policies regenerate direct serial histories
  under those plans. The 5.6 reader uses its writer's own saved FFTW
  snapshot. Compare the full reference digests across processes. Give
  the 5.7 reader only the saved records and pinned instrument inputs.
- Time from immediately before launching Julia until the first verified
  run returns, including loading, compilation, setup, reference work,
  tuning or lookup, fresh plant and controller, every exposure, output
  copies, checks and persistence. Use existing package precompilation
  and OS caches. This measures a cold Julia process on a running host.
  The first instrument run has no discarded prefix. File reporting
  and process shutdown are outside the measured interval.
- In the same process repeat selection on fresh owners. In 5.4 and 5.5
  measure a second loop reusing that profile or choice. In 5.6 and 5.7
  use two independent warm misses and measure a warm hit in the restart
  process. Run a full GC between repetitions outside the timer. Keep
  round 0's records for the restart. Alternate the older controls'
  instrument order. Startup and restart have one observation each per
  policy per instrument. Order and host drift can affect close results.
- Compare warmed totals from the start of policy preparation through
  verification. They include preallocating and poisoning the scheduled
  history, which phase 5.6's previous study did outside the timer.
  Reuse the process's serial reference across its repetitions. Frame
  timings include scheduled control and saving all four products.
  Validation and optional retry stay in total time. Count all attempts.
  The model advances 400 ms per loop without wall-clock pacing.

### Phase 5.7 results

[Cold starts](benchmarks/results/platform/2026-12-24-staged-replay/cold.csv)
and [run totals](benchmarks/results/platform/2026-12-24-staged-replay/runs.csv)
give elapsed seconds below. Launch through completion is the inclusive
cost. Reference work is inside that interval. Selection is inside policy
time. First dispatch can charge compilation to either preparation or
execution. Remaining wall time includes Julia startup and package loading.
Phases 5.4 and 5.5 have no persistent decision, so their initial column
also represents the cost of starting again in a fresh process.

| Instrument | Phase | Launch to completion | Reference work | Selection | Policy time |
|---|---|---:|---:|---:|---:|
| Classic | 5.4 ranked | 67.57 | 44.99 | 3.71 | 17.16 |
| Classic | 5.5 exhaustive | 78.26 | 45.18 | 15.00 | 27.65 |
| Classic | 5.6 miss | 78.70 | 44.59 | 15.14 | 28.75 |
| Classic | 5.7 miss | 75.01 | 45.63 | 10.03 | 24.10 |
| Classic | 5.6 restart | 65.51 | 44.80 | 1.07 | 15.31 |
| Classic | 5.7 restart | 62.30 | 2.66 | 1.06 | 54.27 |
| Copper | 5.4 ranked | 124.98 | 74.56 | 5.90 | 45.12 |
| Copper | 5.5 exhaustive | 155.44 | 74.33 | 45.29 | 75.79 |
| Copper | 5.6 miss | 157.73 | 74.10 | 46.00 | 78.36 |
| Copper | 5.7 miss | 140.89 | 76.47 | 25.88 | 59.15 |
| Copper | 5.6 restart | 113.47 | 74.36 | 1.14 | 33.78 |
| Copper | 5.7 restart | 80.72 | 2.67 | 1.14 | 72.78 |

Warmed elapsed seconds per 200 frames, with initial serial preparation
already paid. Fresh 5.6 and 5.7 cells give the midpoint of two trials.
Each other cell is one run. Reuse is a new trajectory in a warmed process,
including checks. Its lookup cost was under 0.006 s for persistent records.

| Instrument | Phase | Fresh selection | Fresh total | Reuse total | Reuse execution |
|---|---|---:|---:|---:|---:|
| Classic | 5.4 | 0.97 | 5.23 | 4.14 | 2.12 |
| Classic | 5.5 | 8.78 | 12.77 | 4.06 | 2.09 |
| Classic | 5.6 | 8.54 | 12.49 | 4.00 | 2.08 |
| Classic | 5.7 | 5.00 | 9.54 | 4.54 | 2.07 |
| Copper | 5.4 | 3.21 | 36.08 | 33.69 | 31.68 |
| Copper | 5.5 | 36.10 | 60.67 | 26.17 | 24.22 |
| Copper | 5.6 | 36.75 | 62.50 | 25.58 | 23.92 |
| Copper | 5.7 | 19.95 | 46.85 | 26.94 | 23.95 |

[Frame timings](benchmarks/results/platform/2026-12-24-staged-replay/frames.csv)
in milliseconds give median / nearest-rank p95 / maximum. Pool the two
warm misses per phase and instrument for 5.6 and 5.7 (400 exposures).
Each fresh 5.4 or 5.5 trial and each reuse trial covers 200 exposures.

| Instrument | Phase | Warm fresh | Warm reuse |
|---|---|---|---|
| Classic | 5.4 | 10.56 / 10.87 / 12.90 | 10.57 / 10.86 / 11.35 |
| Classic | 5.5 | 10.26 / 11.37 / 11.82 | 10.41 / 11.20 / 11.77 |
| Classic | 5.6 | 10.56 / 11.11 / 12.45 | 10.24 / 11.00 / 12.22 |
| Classic | 5.7 | 10.13 / 10.99 / 11.90 | 10.20 / 10.99 / 12.29 |
| Copper | 5.4 | 154.51 / 156.88 / 158.43 | 158.05 / 160.12 / 173.57 |
| Copper | 5.5 | 112.95 / 116.36 / 118.59 | 120.74 / 125.17 / 128.43 |
| Copper | 5.6 | 118.78 / 123.07 / 128.88 | 119.11 / 123.64 / 129.99 |
| Copper | 5.7 | 118.98 / 126.05 / 146.82 | 119.19 / 123.62 / 127.95 |

All 20 warmed executions allocated 44,800 Julia bytes each with zero
recorded GC time in the frame loop. Warm miss cumulative Julia allocation
fell from 3.86 to 2.63 GB on Classic and from 4.05 to 2.79 GB on Copper.
Peak process RSS across all phases was 3.05 GB. The first 5.7 decision
file took 67 bytes per case. Serial and optimized plan records occupied
10,700 and 26,056 bytes for Classic and 7,225 and 10,875 for Copper.
The scheduled result history still occupies memory during validation.

### Phase 5.7 review

- **MR-41 · tuning target met.** Warmed selection fell by 41.4% on
  Classic (4.92–5.08 s versus 8.53–8.54 s) and 45.7% on Copper
  (19.77–20.13 s versus 36.65–36.85 s). Fresh warmed totals fell
  23.7% and 25.0% including validation. All six staged searches
  [confirmed](benchmarks/results/platform/2026-12-24-staged-replay/search.csv)
  serial and four-thread FFTW. Every exhaustive and staged choice used
  one graph worker, four FFTW threads and one BLAS thread. The unconfirmed
  candidates still incur screening cost. Two cases with the same winner
  cannot establish that the heuristic finds the global optimum.
- **MR-42 · reference reuse works across processes.** All 32 scheduled
  loops and 6,400 exposures passed. Each instrument had one direct
  history digest across all six processes. Neither staged restart
  regenerated any serial frames or searched. The restart advantage over
  5.6 was 3.22 s (4.9%) on Classic and 32.74 s (28.9%) on Copper.
  The two 5.7 reference loads took about 2.7 s each including compilation.
  Compilation inside subsequent policy execution rose from 11.0 to
  49.6 s and from 9.1 to 46.8 s respectively. Much of the old reference
  cost moved to first use. One initial launch plus one restart cost
  137.31 versus 144.22 s for Classic and 221.62 versus 271.20 s for
  Copper, comparing 5.7 with 5.6. The small Classic difference needs
  repeat measurements before making a general speed claim.
- **MR-43 · keep the policy opt-in.** For a single cold loop, ranked
  5.4 was fastest in both cases. For repeated restarts, prefer 5.7
  on Copper. For repeated Classic runs, ranking remains competitive.
  In a warm process with an available direct history, keep the arrays
  and compare them directly. The [checks](benchmarks/results/platform/2026-12-24-staged-replay/attempts.csv)
  on warm hits took 531 versus 7 ms and 1,049 versus 19 ms for hashes
  versus direct array comparisons. The full warm hit **regressed** by
  13.3% and 5.3% respectively despite similar execution times. Staged
  search works independently of the optional fingerprint storage.
  The warmed median frame criterion passed. Copper's maximum on warm
  misses rose to 146.82 ms at exposure 10 of the first staged repetition.
  There was no frame-loop GC in that run. The cause is unresolved.
  These unpaced samples provide no hardware deadline guarantee.
- **MR-44 · recovery corrected.** An independent review identified
  that the optimized FFTW snapshot could remain active for a serial
  retry and a diagnostic regeneration could be omitted from the
  initial frame count. Restore serial wisdom before rebuilding all
  owners and count diagnostic serial frames separately from scheduled
  attempts. The initial Classic staged writer ran before this change.
  It had no rejection, so the recovery path was unused. All other
  processes used the correction. No optical retry occurred. A separate
  [regression test](examples/integrations/multirate/instruments/test_reference_cache.jl)
  installs distinct FFTW plans and requires the original plan to be
  available and the other absent at rebuild. Synthetic checks also
  change each product at frame 140 and exercise invalidated keys,
  damaged records, interrupted generation and planner failure.
  The [graph tests](test/testsets/threaded_graphs.jl) force profile
  rejection, pilot rejection, full confirmation and delayed replay
  rejection. CUDA qualification remains deferred to rtc.

The isolated Julia 1.13.5 CPU environment used the project dependencies
and test extras with the local AOS checkout. With four default threads
and one GC thread the `quality` and `algorithm-graphs` selectors,
reviewed API and impact planner passed 4,903 assertions. The separate
instrument cache and recovery tests passed 41. Julia 1.10.14 LTS falls
outside the project's Julia 1.13 compatibility. The complete package
matrix, accelerator execution, live controller I/O and real-time
scheduling were outside this CPU study.

```sh
# test_env contains local AOS, its dependencies and test extras
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset --cpu-list 2,4,6,8 \
    julia --startup-file=no --project="$test_env" --threads=4,0 --gcthreads=1 \
    -e 'push!(ARGS, "quality", "algorithm-graphs")
        include("test/runtests.jl")
        include("test/reviewed_supported_api.jl")
        include("test/ci/test_impact_planner.jl")'
```

## Graph processing review

This expands the [scheduler comparison](#scheduling-decision) and
[readiness analysis](#why-separate-readiness-from-cost) through 5.7.
Review date 2026-12-24. The question is which capabilities to build in
AOS, which to use from other systems and which require more evidence.

**Source scope.** AOS `main` at `f576f6b7` in
`~/workspaces/codex/AdaptiveOpticsSim.jl` had only the two previously
recorded untracked benchmark directories. Reviewed the clean sibling
SPECULA 1.2.0 checkout at `de9e632b` and the local upstream PipeWire
`origin/master` object `7a6955a2` in `../pipewire/pipewire`. Read the
latter with `git show` to exclude AO fork changes and working edits.
The comparison concerns native PipeWire scheduling. A FilterGraphs
controller in the Julia process and an AO filter chain inside a PipeWire
node have their own internal dependencies. Neither makes each internal
operation a native PipeWire node. The REVOLT measurements use private
Julia arrays. No cross-runtime speed or real-time claim follows.

| Question | AOS and its Julia composition | Native PipeWire | SPECULA on ITERAS |
|---|---|---|---|
| What starts work? | A caller steps a complete graph. [Simulations](src/simulations/calendar.jl) can order periodic and captured nanosecond boundaries with finish, delivery, decision, application and start phases. | A [driver][pw-driver] starts a cycle, typically from a timer or device interrupt. The scheduler assigns followers, rate and quantum. | [LoopControl][it-loop] advances a base time step. Objects can publish more slowly. By default [input generation times][it-ready] determine whether a connected object triggers. |
| Who releases a successor? | Stream execution follows prepared order. Threaded levels join batches. The [ready queue](src/algorithm_graphs/core/ready_execution.jl) releases a successor on its final direct dependency, using FIFO or frozen remaining-path ranks. | For ordinary synchronous links, peers [decrement pending signals][pw-target] and signal a target at zero. A wakeup makes work eligible. Actual start depends on the assigned data loop. | [Simul][it-order] computes trigger levels separately from setup order. Per process each level checks inputs, triggers eligible objects, then runs post-processing and sends. Device work may still be in flight. |
| What crosses an iteration? | [Delayed links](src/algorithm_graphs/core/execution.jl) expose initialized prior-step state and commit after success. The application models shutter integration, command adoption and held values separately. | [Feedback links][pw-links] affect scheduling direction. [Async links][pw-schedule] use alternating slots, generally adding a cycle with a driver-output exception. Neither defines optical exposure semantics. | [Connections][it-links] admit direct inputs or a one-step delay via trigger order. Objects such as [DelayLine][it-delay] implement physical delays and fractional-step averaging. |
| What is optimized? | [Rank](src/algorithm_graphs/core/graph_costs.jl) orders ready CPU work. [Budget trials](src/algorithm_graphs/core/cpu_budgets.jl) measure *one team allocation per graph* under core and graph storage limits. | [Graph recalculation][pw-recalc] resolves runnable components and driver constraints. The dependency countdown itself has no measured critical-path priority. | The optional [allocator][it-allocator] estimates time per step for placements. [Memory-aware HEFT and local search][it-solver] group constrained objects, try placements and eligible splits, then move or swap groups. The trigger order remains fixed. |
| Who owns movement and parallelism? | One target per graph. The caller owns explicit transfer boundaries. Independent CPU trajectories, branch workers, FFTW and BLAS have explicit budgets. [Grouped streams and whole-graph capture](src/algorithm_graphs/core/captured_execution.jl) are backend and adapter dependent. | Negotiated ports and buffers, shared activation state and data-loop scheduling support clients in separate processes. Link readiness alone does not guarantee parallel execution. | [Input acquisition][it-links] can use local references, device copies, staged MPI or CUDA-aware MPI. The [accelerator][it-accel] captures eligible objects individually as CUDA graphs. Host readiness still runs, and objects can skip a trigger. |
| What can users inspect? | [Phase 5.9](#phase-59-graph-diagnostics) adds DOT, ranks, admission and cache decisions, bounded timelines, activation counts and device spans alongside [one-slot observations](src/algorithm_graphs/boundaries/output_snapshot.jl). Each reports its own loss. | [Signal, wake and finish times][pw-stamps] separate scheduling delay from processing. [Driver diagnostics][pw-xrun] expose incomplete cycles and xruns. | [Phase traces][it-trace], graph diagrams and [allocation reports][it-report] expose object work, placement and resource estimates. [Profiles][it-profile] include activity, device work and data sizes. |
| What does replay mean? | Captured times reproduce event order. [Validated CPU replay](src/algorithm_graphs/core/cpu_replay.jl) reruns fresh state and verifies results. A fingerprint cannot supply a missing intermediate array. | Cycles, buffers and timestamps support transport. Reconstructing a seeded scientific trajectory requires an application recording contract. | [Targeted replay][it-replay] can replace stored outputs with data sources, retain needed producers, restore recorded seeds and [pre-roll][it-preroll] stateful dependencies. |

**Concrete distinction.** Suppose A feeds C while B is independent.
AOS readiness allows C to start while B runs. PipeWire can signal C at
the corresponding dependency transition if these are separate synchronous
nodes, although a shared loop may still be occupied by B. In a single
ITERAS process with A and B at one level and C at the next, the host
visits that first level before C. Placing B on another rank changes
where that host work occurs. The same longest-path calculation therefore
serves different purposes in AOS and ITERAS. AOS decides who goes next
on fixed workers. ITERAS uses [upward rank][it-rank] to seed a placement
search. Its rank includes communication cost as well as node work.

**GPU-aware MPI changes the placement model.** The
[SPECULA MPI guide](https://specula.readthedocs.io/en/latest/running_simulations.html#running-with-mpi)
describes the opt-in `ITERAS_MPI_GPU_DIRECT=1` path. It requires a CUDA-aware
MPI installation. The nonblocking path can send and receive device buffers.
The [sender][it-send] still snapshots an evolving output on the GPU and
waits for the stream before MPI reads it. Buffered sends use host storage.
[Polling][it-progress] controls how MPI progresses during GPU waits.
The [allocator][it-machine] checks `mpi_gpu_direct` on both GPU endpoints.
On Leonardo the guide reports 2 MiB inter-node transfers of 0.11 ms
versus 0.51 ms staged, and intra-node transfers of 0.04 versus 0.58 ms.
These are measurements of those links. Passing a GPU buffer alone does
not establish which physical transport an MPI implementation used.

A future AOS distributed comparison should distinguish local shared
products, explicit host staging and verified GPU-aware links. Include the
snapshot, transfer, consumer wait, progress work and outstanding buffer
lifetime in the edge cost. Check actual MPI support and round-trip
correctness before admitting a direct path. Our phase 6 host cuts use
CPU consumers, for which MPI device buffers would not remove the need
to access the data on the host. The Radeon and GeForce runs are separate.

The closest comparison to AOS model time is a fixed ITERAS loop with
objects at several rates. For example, [windowed integration][it-window]
can publish on multiples of the base step. AOS can visit only the
declared boundaries, including irregular captured timestamps. Freshness
alone cannot decide whether a camera should integrate a held photon
rate over an interval. Keep the exposure clock and the rule for when
its output becomes available explicit in both designs.

### Findings and roadmap decisions

- **GR-01 · high priority, measured.** Cold startup and warm verification
  are separate costs. The current [restart driver](examples/integrations/multirate/instruments/restart.jl)
  passes fingerprints on every repetition. Address these costs in
  [phase 5.8](#phase-58-proposal). Neither requires a different ready queue.
- **GR-02 · addressed in [phase 5.9](#phase-59-graph-diagnostics).**
  Through 5.8 the tuner exposed completed trials but omitted pilot
  estimates and screening reasons. The cost profile measured isolated
  node work and omitted time eligible but waiting.
  Adopt PipeWire's distinction between readiness, start and completion
  and ITERAS's breakdown of work. Start with a cold, inspectable report
  of direct and delayed edges, ranks, candidate decisions, resource
  limits, cache misses and unsupported capture paths. Add bounded opt-in
  tracing separately. Check A → C with slow B, failure drains, and a
  two-rate exposure schedule. Measure observer overhead with tracing off
  and on. No logging or per-event allocation in the default executor.
- **GR-03 · measurement started in 5.9c, qualification open.** Two REVOLT loops
  selected a single graph worker and four FFTW threads. These cases
  do not test distributed placement. Before a solver, collect activation
  counts across a complete multi-rate cycle or finite horizon, link
  sizes and rates, host preparation, device work, wait times, memory
  high-water marks, pinned state and legal transfer points. Use these
  to [estimate placement cost][it-cost] for a few explicit splits of a
  branched workload. Compare predictions with synchronized runs, a
  single-device baseline and identical scientific outputs. Reject plans
  exceeding memory or changing command visibility. Keep automatic
  partitioning deferred until the ordering of alternatives is predictive.
- **GR-04 · instrument driven.** Targeted replay could help diagnose
  a divergence such as Copper exposure 140. Recording only the detector
  can replay the RTC given correct initial controller and feedback
  state. It cannot reproduce the closed-loop optical response to changed
  commands. Require complete, ordered records or deterministic pre-roll
  for the affected state, including RNG and delayed products. Keep this
  separate from performance caching and lossy monitoring.
- **GR-05 · preserve scope.** Keep version 1 YAML static, the prepared
  graph single-rate, multi-rate orchestration in Julia and pacing and
  IPC in the HIL application. Retain the explicit one-outstanding-frame
  contract. Test the cost of distributed workers first on independent
  cases. A general dynamic event runtime, automatic device partitioning
  and a new scheduler dependency have no demonstrated need in 5.8.

[it-loop]: https://github.com/ArcetriAdaptiveOptics/SPECULA/blob/de9e632be2629188b85c3e4da88a154c5e4323d4/iteras/loop_control.py#L217-L284
[it-ready]: https://github.com/ArcetriAdaptiveOptics/SPECULA/blob/de9e632be2629188b85c3e4da88a154c5e4323d4/iteras/base_processing_obj.py#L71-L100
[it-order]: https://github.com/ArcetriAdaptiveOptics/SPECULA/blob/de9e632be2629188b85c3e4da88a154c5e4323d4/iteras/simul.py#L170-L252
[it-links]: https://github.com/ArcetriAdaptiveOptics/SPECULA/blob/de9e632be2629188b85c3e4da88a154c5e4323d4/iteras/connections.py
[it-delay]: https://github.com/ArcetriAdaptiveOptics/SPECULA/blob/de9e632be2629188b85c3e4da88a154c5e4323d4/iteras/processing_objects/delay_line.py
[it-allocator]: https://github.com/ArcetriAdaptiveOptics/SPECULA/blob/de9e632be2629188b85c3e4da88a154c5e4323d4/iteras/allocator/__init__.py
[it-solver]: https://github.com/ArcetriAdaptiveOptics/SPECULA/blob/de9e632be2629188b85c3e4da88a154c5e4323d4/iteras/allocator/solver.py
[it-rank]: https://github.com/ArcetriAdaptiveOptics/SPECULA/blob/de9e632be2629188b85c3e4da88a154c5e4323d4/iteras/allocator/model.py#L160-L170
[it-window]: https://github.com/ArcetriAdaptiveOptics/SPECULA/blob/de9e632be2629188b85c3e4da88a154c5e4323d4/iteras/processing_objects/windowed_integration.py
[it-cost]: https://github.com/ArcetriAdaptiveOptics/SPECULA/blob/de9e632be2629188b85c3e4da88a154c5e4323d4/iteras/allocator/cost.py
[it-send]: https://github.com/ArcetriAdaptiveOptics/SPECULA/blob/de9e632be2629188b85c3e4da88a154c5e4323d4/iteras/base_processing_obj.py#L183-L202
[it-progress]: https://github.com/ArcetriAdaptiveOptics/SPECULA/blob/de9e632be2629188b85c3e4da88a154c5e4323d4/iteras/mpi_progress.py
[it-machine]: https://github.com/ArcetriAdaptiveOptics/SPECULA/blob/de9e632be2629188b85c3e4da88a154c5e4323d4/iteras/allocator/machine.py#L118-L167
[it-profile]: https://github.com/ArcetriAdaptiveOptics/SPECULA/blob/de9e632be2629188b85c3e4da88a154c5e4323d4/iteras/allocator/profiler.py
[it-accel]: https://github.com/ArcetriAdaptiveOptics/SPECULA/blob/de9e632be2629188b85c3e4da88a154c5e4323d4/iteras/accelerator.py
[it-trace]: https://github.com/ArcetriAdaptiveOptics/SPECULA/blob/de9e632be2629188b85c3e4da88a154c5e4323d4/iteras/tracing.py
[it-report]: https://github.com/ArcetriAdaptiveOptics/SPECULA/blob/de9e632be2629188b85c3e4da88a154c5e4323d4/iteras/allocator/report.py
[it-replay]: https://github.com/ArcetriAdaptiveOptics/SPECULA/blob/de9e632be2629188b85c3e4da88a154c5e4323d4/iteras/simul.py#L851-L1018
[it-preroll]: https://github.com/ArcetriAdaptiveOptics/SPECULA/blob/de9e632be2629188b85c3e4da88a154c5e4323d4/iteras/simul.py#L773-L822
[pw-driver]: https://gitlab.freedesktop.org/pipewire/pipewire/-/blob/7a6955a25a458a842dc763470931b86af5b325c2/doc/dox/internals/driver.dox
[pw-target]: https://gitlab.freedesktop.org/pipewire/pipewire/-/blob/7a6955a25a458a842dc763470931b86af5b325c2/src/pipewire/private.h#L642-669
[pw-links]: https://gitlab.freedesktop.org/pipewire/pipewire/-/blob/7a6955a25a458a842dc763470931b86af5b325c2/src/pipewire/impl-link.c#L1549-1642
[pw-schedule]: https://gitlab.freedesktop.org/pipewire/pipewire/-/blob/7a6955a25a458a842dc763470931b86af5b325c2/doc/dox/internals/scheduling.dox
[pw-recalc]: https://gitlab.freedesktop.org/pipewire/pipewire/-/blob/7a6955a25a458a842dc763470931b86af5b325c2/src/modules/module-scheduler-v1.c#L568-968
[pw-stamps]: https://gitlab.freedesktop.org/pipewire/pipewire/-/blob/7a6955a25a458a842dc763470931b86af5b325c2/src/pipewire/private.h#L579-597
[pw-xrun]: https://gitlab.freedesktop.org/pipewire/pipewire/-/blob/7a6955a25a458a842dc763470931b86af5b325c2/src/pipewire/impl-node.c#L1387-1462

## Phase 5.8 proposal

**Recommendation.** Deliver two independent opt-in improvements. First
remove repeated hashing in a long-lived process. Then reduce compilation
on a cold cache hit. Use both with the existing 5.7 scheduler. A budget
cache saves search, a scientific reference saves regeneration and a
Julia package image can save compilation. Each needs its own lifetime
and validity checks. No graph or controller policy change is proposed.

### Evidence from a fresh process

The [5.7 restart data](benchmarks/results/platform/2026-12-24-staged-replay/runs.csv)
charge 49.61 s of compilation to the first Classic policy invocation and
46.77 s to Copper, followed by zero reported compilation on the warm hits.
Allow another 2.6 s of compilation during reference loading in each
process. The [cold wall times](benchmarks/results/platform/2026-12-24-staged-replay/cold.csv)
were 62.30 and 80.72 s. Using only the policy compilation time gives
roughly 80% and 58% of wall time. These ratios indicate opportunity.
They do not predict how much code a package image can retain.

A fresh diagnostic on the same CPU, affinity, Julia 1.13.5, default depot
and instrument environment as 5.7 used separate processes for import
timing, cache population and compilation tracing. Start with the
[restart commands](examples/integrations/multirate/README.md#cold-revolt-restarts).
For import attribution use `using InteractiveUtils` followed by
`@time_imports include("examples/integrations/multirate/instruments/restart.jl")`.
For the trace, populate the Classic staged slot 0 and add
`--trace-compile=classic.trace --trace-compile-timing` before the reader
script. Both traced 200-frame runs hit the decision, read the same
reference, generated zero serial frames and passed. Use the uninstrumented
5.7 data for elapsed comparisons.

The AOS import line reported 35 ms and PipeWireAORTC 410 ms. Those are
individual entries, excluding separate dependency and extension lines.
The reader reported 49.34 s compilation in its first policy invocation,
zero on reuse. Of 1,566 trace entries, 31 were marked as recompilations.
Individual compilation requests included the following. They can cover
callees and are not additive or equivalent to warmed execution times.

| Classic trace entry | Reported seconds |
|---|---:|
| `Main.run_frames!` | 5.62 |
| `FilterGraphAlgorithms.process!` | 4.06 |
| `replay_graph_cpu!` keyword wrapper with the application callback | 2.79 |
| `Main.baseline!` | 2.59 |
| `FilterGraphs.prepare_scheduled_inputs` keyword call | 1.72 |
| `FilterGraphs.replace_properties!` | 1.31 |
| `YAML.parse_stream_start` marked as recompiled | 0.93 |

**GR-06 · observed compilation crosses packages.** The script defines
specializations in `Main` and calls into concrete optical and controller
types. AOS already enables package precompilation and uses bounded
workloads in the [YAML](ext/AdaptiveOpticsSimYAMLExt.jl) and
[Proper](ext/AdaptiveOpticsSimProperExt.jl) extensions. An AOS-only
workload cannot exercise the application callbacks and full RTC graph
without adding inappropriate dependencies. There is no evidence here
that invalidations explain most of the first-call cost. Trace Copper
independently before selecting its workload.

### Same-process verification experiment

A local diagnostic used [direct serial histories](examples/integrations/multirate/instruments/benchmark.jl)
for both 200-frame instruments with native FFTW and one FFTW and BLAS
thread. Make an independent deep copy of each product. Warm both checks,
collect garbage once, then alternate order over six pairs. Time the
[5.7 fingerprint comparison](examples/integrations/multirate/instruments/reference_cache.jl)
and a direct comparison of the copies. For the latter check frame count,
product keys, element types and axes, then compare
`reinterpret(UInt8, vec(a)) == reinterpret(UInt8, vec(b))` on the dense
host arrays. No plant steps, copies, digest construction for the
reference, startup or disk access are inside these timings.

| History | Retained reference by `Base.summarysize` | Fingerprints, median (range) | Direct bytes, median (range) |
|---|---:|---:|---:|
| Classic | 96,074,440 B | 525.05 ms (524.73–526.36) | 30.96 ms (30.89–31.00) |
| Copper | 186,424,040 B | 1,020.67 ms (1,019.47–1,021.98) | 60.14 ms (60.09–60.27) |

The comparison alone cost about 94% less on both histories. Julia
reported 633,600 versus 102,400 allocated bytes per check and no GC.
This was a validation experiment, not a 17-fold simulation speedup.
Both checks rejected a change to each of the four products in turn
at exposure 140. The direct check also distinguished signed zero,
type and shape. The old array equality check in the 5.6 controls
does not distinguish signed zero. Keep exact storage comparisons for
these finite dense products. Preserve the application-specific oracle
for other numerical contracts.

The fresh Classic comparison history had digest prefix `97852797`,
whereas the trace writer produced `b7a7d815`. In a separate fresh
process, importing that writer's serial wisdom before direct generation
reproduced its full digest and all 800 product hashes. Copper's fresh
history matched the 5.7 digest. These observations support retaining the
plan identity and checks. They do not identify which FFT operation
caused the Classic difference.

### Proposed implementation and acceptance

**5.8a · retain one verified reference.** Let the application own a
private session with an explicit retained-byte limit and one active
scientific identity. On an empty cache keep the newly generated direct
history if it fits. On a cold hit restore trusted plans and check the
first complete trajectory against the file. Only after all checks pass,
take exclusive ownership of that private history as the in-memory
reference for the same key. If the caller also needs the products,
make a distinct copy and account for it. Never use a borrowed graph
output, a mutable result exposed to a caller or a rejected attempt as
the reference. Keep a fresh destination for subsequent attempts.

On warm reuse compare every recorded product with those reference bytes
and check acquisition IDs, timestamps, availability and control decisions
as before. Reuse the verified identity instead of hashing the history
again. Retain the disk record for restarts. With insufficient memory
fall back to 5.7 checks. Evict the session on a scientific key change,
plan change, integrity failure or explicit close. Changing a performance
knob alone still requires budget admission and full validation. Keep
fresh state, RNGs, failed-sibling drains and serial retry semantics.
Never let a failed attempt replace the known-good reference.

**5.8b · precompile the application path.** Move the repeatable parts
of the instrument example into a small, optional Julia package with
stable named entry points. Leave argument parsing, tests, CSV output
and measurement wrappers in scripts. Keep generic graph code in AOS
and the actual instrument configuration downstream. Establish a
package-only baseline before adding compile workloads.

1. Use the existing PrecompileTools approach in the owning package.
   Exercise a short, deterministic, offline CPU path through graph
   preparation, RTC parameter binding, scheduled input preparation,
   at least two feedback exposures, accepted decision reconstruction
   and byte comparison. Match the concrete topology, port types,
   precision and policies that reached the trace. Confirm coverage by
   tracing a real restart again. A small graph with different concrete
   types may leave most of the original compilation in place.
2. Keep live controllers, FFT handles, Julia tasks, RNG state and
   mutable buffers out of persisted package state. Avoid writing user
   caches, measuring budgets or depending on a sibling checkout during
   package precompilation. Use disposable fixtures. If a call requires
   restricted instrument files or unsafe process initialization, cover
   its decoded signature or use an explicit application build step.
3. Only if substantial costs remain, trial a separately built application
   sysimage with the exact Julia version, dependencies, source revisions
   and CPU target. Measure build duration, size, rebuild frequency and
   the first and subsequent launches. Keep normal Julia startup available.
   Break-even launches equal incremental build time divided by measured
   positive savings per launch, rounded up. A long-lived Julia worker
   can amortize compilation for a batch but does not improve a true
   cold restart.

**Proposed gates.** Keep 5.7 as the paired control. Measure memory
reuse alone, precompilation alone and both together. For both instruments
alternate at least five fresh reader processes per condition under the
same affinity and prebuilt package caches. Separately time an empty
scientific cache, package build and an already-running process. Report
launch to first verified result, import, compilation, reference work,
selection, per-frame median and p95, total, retained memory, cumulative
allocation and peak RSS. Do not add trace times to uninstrumented totals.

- Require zero regenerated serial exposures on valid cold hits and no
  product hashing on valid memory hits. Require exact agreement on all
  200 exposures, unchanged frame-loop allocations and no more than a 5%
  increase in warmed median and p95 frame time against paired controls.
- Target at least 90% lower warm verification time and warm totals
  within 5% of the in-memory 5.6 controls. Target at least 30% lower
  median cold reader wall time on each instrument. These are proposed
  engineering gates. The comparison experiment measures one component.
- Exercise failure before promotion, signed zero, changed type, shape,
  seed, calibration, planner and horizon, late corruption, budget
  exhaustion, aliasing, eviction and replay after rejection. Check
  that a repeated invocation cannot mutate the reference. Verify
  allocation and memory limits at the same time as numerical agreement.

Keep CUDA qualification on rtc separate. The [graph priorities](docs/roadmap.md#graph-processing-priorities)
carry the scheduling diagnostics and phase 6 placement evaluation forward.

## Phase 5.8 REVOLT reuse

### Ownership and validity

The [application package](examples/integrations/multirate/instruments/src/REVOLTReplay.jl)
is local to the instrument project. The script control includes the same
loop, CPU policies and reference code. The core AOS project, graph
scheduler, staged search and candidate budgets are unchanged.

**5.8a.** A [session](examples/integrations/multirate/instruments/src/session.jl)
keeps at most one private history. Its byte limit covers retained
snapshots as measured by `Base.summarysize`. The active plant, the
fresh poisoned destination, timing data, compiler and transient copies
need separate memory. The caller receives timing and decision metadata.
No caller or active graph receives the retained arrays.

1. Check the pinned instrument and calibration files on every call.
   Validate the scientific key, checksums and serial and optimized
   wisdom, including the optimized snapshot bytes. Read the small records
   even on warm hits to detect replacement. Changes to the application
   sources and manifest require a new reference after this upgrade.
2. On a miss, generate the direct history and save the 5.7 fingerprints.
   Use the direct arrays for validation if they fit. On a disk hit the
   scheduled history must match all fingerprints before it can become
   a reference. Commit ownership only after the scheduler has accepted
   the run, checked its storage and completed cache writes.
3. For the same identity, compare names, types, shapes and dense storage
   bytes of raw pixels, command, constraint return and pupil OPD on each
   exposure. Keep the scheduled acquisition, timing, availability, command
   and feedback checks. A zero or insufficient budget uses the disk oracle.
4. A different scientific identity or FFTW snapshot, failure, rejection
   or explicit close releases the previous history. Serial recovery uses
   the original plans. Neither the rejected history nor its diagnostic
   retry becomes a reference. The harness writes completed attempt
   diagnostics on exceptions. Every attempt owns new closed-loop state.

**5.8b.** The optional [PrecompileTools workload](examples/integrations/multirate/instruments/src/workload.jl)
requires an explicit local build preference and the pinned inputs. A
normal package build needs no instrument checkout. Each fixture creates
three direct exposures and replays them twice through the actual scheduled
controller, first with hashes and then with bytes. A temporary directory
holds a seeded serial decision because a Julia package build may have one
thread. A missing decision fails before tuning. The application precompiles
the ordinary entry point as well. No live controller, mutable history,
task or FFT handle becomes a package constant. The workload leaves the
application to admit the real budget on the measurement host.

### Reproduction and controls

The [commands and field definitions](examples/integrations/multirate/README.md#building-and-measuring-the-application)
use a dedicated Linux process for each reader and one writer at a time.
The measured checkout was `~/workspaces/codex/AdaptiveOpticsSim.jl`,
`main` at `cd99678c` after merging `8aae1638` into `35da5480`, with
the changes recorded here. Two unrelated result directories
(`2026-12-14-fft-pairs` and `2026-12-17-propagation-traffic`) were already
untracked. The read-only sibling `adaptive-optics-simulations` was on
`main` at `83c846f` with local edits. Every launch validated both the
chosen declaration and its ordered calibration bytes against the
[fixture pins](examples/integrations/multirate/instruments/src/loop.jl).

- Ryzen 7 6800H, SMT enabled, powersave governor, Linux 6.12.117,
  affinity 2,4,6,8 within the inherited CPU set. Julia 1.13.5 release,
  four default threads, no interactive pool, one GC thread. The
  instrument project requires 1.13 and excludes LTS 1.10.14.
  AOS 0.4.25, FilterGraphs 0.12.1, FilterGraphAlgorithms 0.14.1,
  PipeWireAORTC 0.10.1, FFTW.jl 1.10.0 with native threading, BLAS
  and OpenMP limited to one thread, PrecompileTools 1.4.0 and
  Preferences 1.6.1. The existing dependency cache was warm.
- Cold means the shell timestamp just before a new Julia process
  through the first verified result. It includes imports and compilation.
  Warm means a second invocation with a new graph after an explicit
  collection outside the timer. Both include all file, plan, setup,
  snapshot and verification costs. The 5.7 control now also rereads the
  small records on each warm run. No trace or CSV printing is charged
  to an uninstrumented trajectory. Timings are unpaced simulations.
- Each trajectory spans 200 scheduled exposures, 2 ms of simulated time
  each, with a 2,000-frame tuning horizon. Test scripts with zero and
  192 MiB retention measure 5.7 and 5.8a respectively. The same limits
  with the workload built measure 5.8b alone and both together. Alternate
  build, retention and instrument order on successive trials. Each cell
  uses five fresh processes. There is one additional no-workload package
  control per instrument. The first Classic control pair straddled the
  application build, with the no-workload controls between them.
- The initial script imported graph types into `Main`. The package
  produced another CPU key and performed an extra search on the same
  scientific record. Moving the script imports into a private module
  allowed both builds to hit the same decision. The initial search chose
  serial for Classic and four FFTW threads for Copper. Both package
  searches chose one graph worker, four FFTW threads and one BLAS
  thread. Only these latter decisions and their matching wisdom were
  available to the paired readers. Check all eight input files by
  checksum between launches. Keep search misses out of the hit sample.

### Reader measurements

The [runs](benchmarks/results/platform/2026-12-24-revolt-reuse/runs.csv)
and [attempts](benchmarks/results/platform/2026-12-24-revolt-reuse/attempts.csv)
use `series=reader` for this comparison. Times are medians of five
processes with ranges for cold and warm totals. Frame columns summarize
the median and nearest-rank p95 of each warm 200-exposure run. Each
row reports a first cold hit followed by the first in-process reuse.

| Instrument | Phase | Cold wall s | Warm total s | Warm check ms | Warm frame median / p95 ms |
|---|---|---:|---:|---:|---:|
| Classic | 5.7 | 62.36 (62.13–62.58) | 4.60 (4.55–4.63) | 528.2 | 10.52 / 11.19 |
| Classic | 5.8a | 62.76 (62.35–62.96) | 4.14 (4.13–4.18) | 87.7 | 10.19 / 11.07 |
| Classic | 5.8b | 9.65 (9.61–9.69) | 4.53 (4.52–4.54) | 528.7 | 10.13 / 10.91 |
| Classic | Both | 9.67 (9.63–9.86) | 4.04 (4.02–4.08) | 43.4 | 10.20 / 10.99 |
| Copper | 5.7 | 81.44 (81.11–81.99) | 26.32 (26.06–27.88) | 1,040.3 | 116.01 / 120.29 |
| Copper | 5.8a | 81.61 (81.48–81.82) | 25.67 (25.06–25.81) | 123.1 | 117.26 / 120.60 |
| Copper | 5.8b | 32.57 (32.28–32.65) | 26.13 (25.81–28.27) | 1,042.9 | 116.20 / 119.84 |
| Copper | Both | 32.45 (32.17–32.77) | 25.26 (24.91–25.44) | 87.5 | 116.40 / 119.98 |

Script or package loading is timed at script entry. Compilation below
is Julia's reported time inside the replay call. Reference preparation
includes checking saved records and restoring plans. Selection covers
the CPU decision lookup. Compilation overlaps both, so these columns
cannot be added. Allocation is cumulative inside the cold and warm calls.
Peak RSS is the largest observed process high-water mark in the cell.
All GB are decimal.

| Instrument | Phase | Import s | Cold compile s | Cold reference / selection ms | Allocated cold / warm GB | Peak GB |
|---|---|---:|---:|---:|---:|---:|
| Classic | 5.7 | 3.09 | 53.93 | 663 / 1,040 | 6.69 / 0.984 | 2.19 |
| Classic | 5.8a | 3.09 | 54.28 | 666 / 1,043 | 6.69 / 1.000 | 2.40 |
| Classic | 5.8b | 3.35 | 0.99 | 39 / 235 | 1.03 / 0.984 | 1.69 |
| Classic | Both | 3.36 | 0.99 | 39 / 240 | 1.03 / 0.983 | 1.79 |
| Copper | 5.7 | 3.11 | 51.23 | 664 / 1,133 | 7.65 / 1.110 | 2.29 |
| Copper | 5.8a | 3.13 | 51.56 | 666 / 1,125 | 7.66 / 1.126 | 2.45 |
| Copper | 5.8b | 3.38 | 2.46 | 39 / 256 | 1.27 / 1.110 | 1.96 |
| Copper | Both | 3.37 | 2.33 | 39 / 256 | 1.27 / 1.109 | 2.08 |

### Application build and startup

With dependencies already compiled, time a fresh `using REVOLTReplay`
process including Julia launch, compilation of this package and import.
The ordinary build took 7.00 s, wrote 365,998 bytes of .ji and .so
files and reached 0.95 GB peak RSS. With the workload enabled it took
112.89 s, wrote 76,436,555 bytes and reached 3.61 GB peak RSS.
The no-workload package readers took 62.63 and 80.62 s cold and 4.57
and 25.58 s warm. Packaging alone left 54.34 and 51.44 s of compilation
in the cold calls. The workload accounts for the large reduction.

Against the script, 112.89 s divided by 52.68 s or 48.99 s saved per
combined restart rounds up to **three launches** on either instrument.
The incremental build over the ordinary package was 105.89 s. Budget
for rebuilds when Julia, target, dependencies, sources or workload
preferences change. The estimate excludes the shared dependency build
and assumes valid scientific records. A single persistent process pays
for compilation once and can choose 5.8a independently.

### Empty scientific cache and tuning

The [setup series](benchmarks/results/platform/2026-12-24-revolt-reuse/runs.csv)
includes an empty-cache launch per instrument with the script and the
workload build, plus the two extra package searches described above.
Each empty start generated all 200 direct exposures and then completed
200 scheduled exposures. Each instrument reproduced the same digest
across all measured setups and readers. The
[search records](benchmarks/results/platform/2026-12-24-revolt-reuse/search.csv)
list confirmed candidates. Selection time includes screening. All times
below are seconds, with the package build billed separately.

| Instrument | Empty start | Reference | Selection | Wall | Warm reuse | FFTW threads |
|---|---|---:|---:|---:|---:|---:|
| Classic | 5.7 | 43.86 | 9.65 | 75.36 | 4.58 | 1 |
| Classic | Both | 5.06 | 10.37 | 23.89 | 3.98 | 2 |
| Copper | 5.7 | 76.06 | 26.72 | 144.55 | 27.35 | 4 |
| Copper | Both | 36.65 | 23.56 | 91.57 | 26.39 | 4 |

These are independent starts with new FFT planning and one search
observation each. The faster first result chiefly reflects less Julia
compilation. There is no evidence here for a faster search algorithm.
Counting the entire build before a single empty start gives **136.78 s**
for Classic or **204.46 s** for Copper. Use the ordinary path for one
launch when the workload cache would have to be built just for it.

### Phase 5.8 review

- **MR-45 · combined targets met.** Median launch to verified result
  fell 84.5% on Classic and 60.2% on Copper. First warm verification
  fell 91.8% and 91.6%. Warm totals fell 12.1% and 4.0%. The resulting
  4.04 and 25.26 s are within 5% of the historical 5.6 controls
  (4.003 and 25.584 s). Those controls came from an earlier run. Use
  the paired 5.7 measurements for current speed comparisons.
- **MR-46 · correctness and storage passed.** All 84 reader trajectories
  (16,800 exposures including the plain package checks) hit the same
  decision per instrument, generated zero serial frames and passed in
  one attempt. No input record changed. The first cold pass checked
  800 product fingerprints. Memory hits used direct comparisons and
  no product hashes. Classic retained 96,074,440 B and Copper
  186,424,040 B per session. The warm frame loop allocated 44,800 B
  with zero recorded GC time in every reader. The 192 MiB setting is
  a measurement choice. Use a zero limit where this storage would
  crowd out the plant or other trajectories.
- **MR-47 · frame latency passed for combined reuse.** Across individual
  matched trials the largest increase in either warmed median or p95
  was 1.22% with both features. All cell medians stayed within the
  5% regression limit. One 5.8b-only Copper pair exceeded that limit.
  In trial 2 the median rose 7.03% and p95 rose 6.82%, with the same
  CPU decision and no frame-loop GC. The cause is unresolved. Keep
  the outlier in the sample. These data establish no deadline guarantee.
- **MR-48 · two review findings corrected.** Optimized wisdom can change
  under one generation on a new search. The session now checks the
  snapshot digest and drops a retained history on replacement. A
  terminal failure could also lose completed attempt records. The
  caller now owns those diagnostics before starting the replay.
  The [fault checks](examples/integrations/multirate/instruments/test_reference_cache.jl)
  cover replacement under an unchanged generation, interruption after
  verification, a rejected attempt with a successful retry and terminal
  failure. The real three-exposure Classic test changed the last raw
  product, checked the failed exposure, required eviction and a new
  CPU search, then changed the tuning horizon and checked miss and hit.
  All 111 checks passed. The separate [controller integration tests](examples/integrations/multirate/instruments/runtests.jl)
  passed 14 checks across both instruments.
- **MR-49 · compilation target met without a custom sysimage.** Separate
  real restarts with `--trace-compile-timing` recorded 161 Classic and
  174 Copper entries, including 8 and 10 recompilations. Both traced
  cold and warm trajectories passed. The Classic trace included a
  355 ms driver call and 162 ms CPU replay specialization. Copper
  included 806 ms for `prepare_wfs_optics` and 359 ms for
  `run_frames!`. The three-frame serial build leaves some work for
  the actual four-thread choice. With about 1.0 and 2.3 s of measured
  cold compilation left inside replay, defer a separate sysimage.
  Revisit it only with a launch target that justifies its build and
  version management costs.
- **MR-50 · memory alone misses the first-reuse verification target.**
  The script saved 83.4% and 88.2% on the first byte check. These runs
  still compiled code for a median 56 and 58 ms during reuse. One
  additional process per instrument (`series=steady`, trial 6) repeated
  the warm pass. Check times fell from 98.7 to 42.9 ms on Classic and
  from 120.0 to 63.6 ms on Copper, with zero reported compilation on
  the second pass. This supports a first-use cost. The two samples do
  not establish a distribution. Use both features when the first warm
  check matters.
- **MR-51 · retain serial recovery.** An exploratory run changed source
  files between invocations. This forced a new scientific identity and
  new plans. Copper's four-thread attempt differed in raw and command
  at exposure 100. The fresh serial retry and direct diagnosis matched
  the regenerated reference. This observation does not identify the
  responsible FFT. The pilot preceded the final validation changes and
  is excluded from the measured series. Restart Julia after source
  changes and keep inputs fixed throughout each run.

Across the three archived series all 102 scheduled trajectories
(20,400 exposures) passed without retry, with one digest per instrument.
Keep the application features opt-in. The controller and calibration
checks ran entirely on private CPU arrays. Hardware transport, hardware
deadlines and CUDA on rtc remain unqualified by this experiment.

## Phase 5.9 graph diagnostics

The [definition of done](#definition-of-done) separates explaining a
schedule, observing an execution and validating a proposed placement.
The [usage guide](docs/runtime-dataflow.md#graph-diagnostics) covers the
qualified APIs. The Julia coordinator still owns model time. The
prepared graph retains one outstanding frame. No changes to the static
file format, execution defaults, ranking formula or admission thresholds.

### 5.9a — Explain the choice

The [execution report](src/algorithm_graphs/core/reports.jl) uses the
same dependency construction and reverse path calculation as the ready
queue. It preserves port multiplicity, depth, order, groups, admitted
lanes, delayed edges, capture requirements and owner capability. For a
direct edge i → j, rank(i) is cost(i) plus the maximum successor rank,
with zero for an empty successor set. Only a frozen cost profile supplies
nanoseconds. Unit costs show graph structure. A delayed link affects
the next frame. A deferred optical sum carries a logical array but
requires no separate intermediate field. DOT export labels the ranks
and edge bytes.

The caller can retain [search evidence](src/algorithm_graphs/core/cpu_diagnostics.jl)
independently of executable state. The staged search records the incumbent,
remaining-path and work estimate, three-step pilot, confirmed measurements
and the reason for each decision. It retains the original lookup outcome
through a scientific rejection and distinguishes the rejected team from
the final accepted budget. A key miss is distinguishable from a malformed
record. The digest alone cannot identify a changed input. An invalid
candidate list fails before starting a search. Cached decisions never
acquire fabricated historical trials.

### 5.9b — Observe the execution

The [trace](src/algorithm_graphs/core/tracing.jl) reserves a prefix of
whole submissions. The coordinator selects the frame before waking any
helper. A CPU node has a unique slot. Initial reservations, queue releases
and batch joins use their existing synchronization. A lane is a logical
worker and can migrate between physical cores. A slow independent B
holds C behind the level barrier in the A → C example. Under readiness C
can start after A publishes while B is still blocked. A join consuming
B and C waits for both.

Measure admission to claim, dispatch to start, work to finish and time to
publication separately. Never infer a physical time from these stamps.
The application can associate a model timestamp with each retained frame.
A failed frame has a terminal stamp, including its drain, and no sequence
commit. Unreached stages remain zero. Reading or clearing while a ticket
is outstanding fails. The normal reset keeps the graph trace for diagnosis.
Clearing it has no scientific effect. Excess frames increment a saturating
loss counter. Export and allocation of snapshots happen after execution.

The [simulation profile](src/simulations/execution.jl) counts actual
successful actions even when the retained prefix overflows. A failed
boundary can have completed earlier actions. Its last published time
stays unchanged and rates are unavailable. The event trace distinguishes
the action hook and boundary work, including the precise location reported
by a failing optical branch. Simulation reset clears this run's profile.

### 5.9c — Measure placement inputs

The [finite example](examples/integrations/multirate/profile.jl) records
the activation count of each prepared graph, its device and logical
external payload, host preparation and submission, completion waits,
Julia storage, process high-water mark and the known WFS transfer. The
[AMDGPU extension](ext/AdaptiveOpticsSimAMDGPUExt.jl) prepares two timed
HIP events per traced graph and reuses them on the prepared stream.
Read elapsed time only after the normal synchronization succeeds. The
span includes device work between markers, including stream stalls.
It excludes later status checks. A grouped execution joins its lanes
before the second marker. Grouped and captured execution report the
whole frame. No extra device wait or per-kernel instrumentation is added.

Sum logical bytes over successful retained frames separately from copies.
Direct data links have zero copy cost in the current binding. Delayed
state copies count once per completed frame. Explicit graph input copies
count submitted bytes over the full collection interval, even on overflow.
Copies hidden inside owners, traffic due to status and validation,
bandwidth and a device-to-device transfer model remain unmeasured.

### REVOLT protocol

The source checkout was `~/workspaces/codex/AdaptiveOpticsSim.jl`, branch
`main`. The initial pull merged `0499868e` with `35df718e` at `4fbeac85`.
That merge is the 5.8 control in a detached worktree. The 5.9 measurement
adds the source in this commit. The same two unrelated result directories
from the [5.8 protocol](#reproduction-and-controls) were already untracked.
The read-only instrument checkout remained at `83c846f` with local edits.
Both cases checked pinned declarations and ordered calibration bytes.
The application manifests matched byte for byte.

Use the [application workload](examples/integrations/multirate/README.md#building-and-measuring-the-application)
and [trace switch](examples/integrations/multirate/README.md#tracing-a-verified-revolt-loop).
The Ryzen 7 6800H, Linux 6.12.117, powersave governor, affinity 2,4,6,8,
four Julia workers, one GC thread, native FFTW, single-threaded BLAS and
OpenMP match the preceding protocol. Julia 1.13.5, AOS 0.4.25,
FilterGraphs 0.12.1, FilterGraphAlgorithms 0.14.1, PipeWireAORTC 0.10.1
and FFTW.jl 1.10.0. Julia LTS 1.10.14 is excluded by project compatibility.
One measurement process ran at a time. Precompile the application before
the timed launches. Use 192 MiB for the private reference, a 2,000-frame
search horizon and 200 exposures per trajectory. Each exposure simulates
2 ms. The outer frame timer covers optical propagation, scheduled RTC,
command checks, feedback and snapshots. The graph trace covers the plant. Both 5.9 modes collect the cold
CPU decision evidence, including when frame tracing is disabled.
The wall timer also includes plan loading, fresh setup, verification and
any trace reduction. CSV writes are outside that timer.

Start each release with a completely empty application directory. Trial 0
includes generation of the independent serial reference and the actual
search. Reconstruct the plant and controller for the second call. These
are single observations, separate from the repeated reader sample.

| Instrument | Version | Serial reference s | Selection s | First verified result s | Second call s | Graph / FFTW / BLAS |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| Classic | 5.8 | 5.032 | 7.483 | 20.909 | 3.915 | 1 / 4 / 1 |
| Classic | 5.9 | 5.103 | 7.728 | 21.544 | 4.039 | 1 / 1 / 1 |
| Copper | 5.8 | 36.546 | 23.286 | 90.831 | 26.166 | 1 / 4 / 1 |
| Copper | 5.9 | 36.463 | 23.818 | 92.054 | 26.349 | 1 / 4 / 1 |

All four searches passed on the first attempt. Classic's 5.9 serial
incumbent was 9.698 ms. The four-thread pilot of 9.601 ms did not predict
enough savings to repay confirmation over the supplied horizon. The
two-thread FFTW option passed screening but lost confirmation. For both
instruments the two-worker estimate failed the profile screen and the
combined team lacked a confirmed outer control. See the
[screening decisions](benchmarks/results/platform/2026-12-24-graph-diagnostics/decisions.csv) and
[confirmed trials](benchmarks/results/platform/2026-12-24-graph-diagnostics/search.csv).

### Matched readers

Separate the observed tuning decision from the cost of observing the
scheduler. The Classic four-thread estimate missed confirmation by
6.371 ms over the whole horizon. It projected 195.244 ms of savings
against 201.615 ms for 21 confirmation frames. That margin is small
enough for pilot variation to affect which teams reach confirmation.
No scheduling threshold was changed.

Use the [paired control](benchmarks/results/platform/2026-12-24-graph-diagnostics/paired.jl)
with fresh directories. Run the ordinary writers from the application
guide under the corresponding projects, with `p58` and `p59` below the
experiment directory. For each `revolt-classic` and `revolt-copper`, run
`paired.jl collect ROOT EXPERIMENT NAME` under 5.8 and
`paired.jl verify ROOT EXPERIMENT NAME` under 5.9. ROOT is the instrument
checkout. Keep the temporary inputs private on this host. The control
checks the old decision and plan records, imports the two sets of FFTW
wisdom, regenerates all 200 direct serial exposures under 5.9, requires
the same history digest, then verifies another 200 scheduled exposures
before recording the fixed choice. Only the matched comparison uses this
choice. The independent 5.9 writer and its decisions stay intact.

Use separate processes for 5.8, matched 5.9 and matched 5.9 with
`REVOLT_TRACE=1`. Copy only the two verified 5.9 case directories from
`matched` to the fresh trace directory. Check all eight input files per
directory by checksum between launches. Alternate case order and rotate
the three configurations. Repeat five times. Run the independently
selected Classic team in five additional processes. The selected Copper
team already has the matched thread counts. Shell launch to verified
result measures a cold process with a warm filesystem. A second new
plant in the same process after collection measures warm reuse.
The temporary 5.8 driver also reports p99 and maximum from the same
sorted stamp differences after the timer. Its original writer lacks
these two fields. Keep all outliers in the sample.

The [run totals](benchmarks/results/platform/2026-12-24-graph-diagnostics/runs.csv)
and [attempts](benchmarks/results/platform/2026-12-24-graph-diagnostics/attempts.csv)
use `writer`, `reader` and `selected` to separate these populations.
Round 0 is a new process and round 1 reuses the verified history.
The [trace summaries](benchmarks/results/platform/2026-12-24-graph-diagnostics/traces.csv)
are computed after timing the frame loop. Summed node work can overlap
on separate workers. Here it represents just one graph lane.

Cold and warm columns give the median and range across five launches.
Frame times are medians of the warm 200-frame median, nearest-rank p95 and
p99, followed by the largest single warm frame across the five launches.
All matched rows used one graph worker, four FFTW threads and one BLAS
thread. The separate Classic result uses the selected serial budget.

| Loop | Build | Cold s | Warm s | Median ms | p95 ms | p99 ms | Max ms |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Classic | 5.8 | 9.680 (9.547–9.700) | 4.019 (3.861–4.050) | 10.201 | 11.098 | 11.403 | 12.613 |
| Classic | 5.9 | 9.798 (9.747–9.825) | 3.931 (3.919–3.942) | 10.542 | 11.153 | 11.504 | 13.180 |
| Classic | 5.9 traced | 9.747 (9.709–9.769) | 3.933 (3.919–3.954) | 10.439 | 11.242 | 11.601 | 13.461 |
| Copper | 5.8 | 32.299 (31.934–32.331) | 24.950 (24.522–25.030) | 114.808 | 119.609 | 121.010 | 140.631 |
| Copper | 5.9 | 32.712 (32.226–32.926) | 24.829 (24.556–25.302) | 113.196 | 117.533 | 119.691 | 142.193 |
| Copper | 5.9 traced | 33.193 (32.999–33.331) | 24.973 (24.569–25.578) | 113.969 | 119.405 | 123.004 | 136.593 |

Classic with the independent serial decision took 9.869 s cold and
4.004 s warm. Its warm median and p95 were 10.586 and 10.914 ms.
The selected team has a slightly higher median and lower p95 than the
fixed four-thread team in these runs. Retain both observations. The
open-loop tuner does not optimize the whole controller and verification
interval.

| Loop | Matched 5.9 vs 5.8 median / p95 | Trace vs matched 5.9 median / p95 | Cold compile s, 5.8 / 5.9 / trace | Peak RSS MiB, 5.8 / 5.9 / trace |
| --- | ---: | ---: | ---: | ---: |
| Classic | +3.35% / +0.50% | −0.98% / +0.80% | 0.99 / 1.08 / 1.04 | 1713 / 1732 / 1741 |
| Copper | −1.40% / −1.74% | +0.68% / +1.59% | 2.35 / 2.54 / 3.02 | 1942 / 1981 / 1992 |

Each traced trajectory retained 200 frames and 1,000 CPU node slots in
78,464 Julia bytes of timing storage. Classic had 237,363,200 logical
edge bytes and Copper 556,236,800. Neither graph committed delayed-edge
copies. These counters exclude snapshots and all controller-side data
movement. Median total node work was 1.984 s and 22.844 s respectively.
The measured queue intervals include immediate admission on a serial
stream. Do not interpret them as proof of worker contention. Single-lane
REVOLT runs cannot establish a benefit from adding graph workers.

### Multi-rate resource observations

The [profile driver](examples/integrations/multirate/profile.jl) used the
default 8 × 8 pupil and 4 × 4 WFS, single-threaded FFTW and BLAS and seed
17. Run each target in a separate process, warm up once, collect, then
time a newly constructed trajectory through 10 ms. These are single
accounting samples. The two local path environments load this checkout
despite old AOS version metadata in their existing manifests. Proper
0.4.9 and AdaptiveOpticsCalibration 0.18.9 were used. The device was a
Radeon 680M, gfx1030, HIP device 1, AMDGPU.jl 2.13.1 with scalar indexing
disabled.

| Path | Setup ms | Run ms | Julia bytes during run | Retained Julia bytes | Host submission ms | Completion wait ms | HIP span ms |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| CPU native | 2.471 | 0.289 | 0 | 175,185 | 0.180 | 0.005 | — |
| CPU Proper | 2.858 | 0.383 | 1,728 | 176,327 | 0.299 | 0.005 | — |
| AMDGPU native | 33.266 | 10.652 | 11,552 | 123,660 | 3.646 | 2.735 | 4.175 |

The [per-graph sample](benchmarks/results/platform/2026-12-24-graph-diagnostics/graphs.csv)
records 40 atmosphere steps, 20 mirror applications including the initial
command, 59 pupil updates, 59 evaluations of each optical path, 20 WFS
frames and one science frame. The 19 adopted commands cause additional
optical refreshes between atmosphere samples. For example, the proposed
cost of moving the science input must use 59 fields, even though the
camera reads once. The actual device fixture stages 20 × 64 B of detector
pixels to the host. The RTC remains on the CPU. No graph placement changed.

The [resource sample](benchmarks/results/platform/2026-12-24-graph-diagnostics/resources.csv)
reports peak RSS in bytes and 59,380 B peak used by the HIP memory pool.
These peaks include warmup. Other pools, driver memory, native FFT
workspaces and the controller are outside the HIP pool metric. Host
submission includes CPU computation. Device spans can overlap host
intervals. Adding them would double count work. Use measured transfers
and synchronized trials to evaluate any proposed cut.

### Phase 5.9 review

- **MR-52 · evidence corrected.** Source review found that a deferred
  OPD sum could be counted as a small wrapper. The admitted shape and
  precision now determine logical payload. Tests cover Float32 and
  Float64. Grouped host execution now returns only supported frame
  stamps. Three existing private benchmark constructors now carry the
  graph's connection metadata. Those historical experiments were not
  rerun.
- **MR-53 · allocation corrected.** The level scheduler initially boxed
  its trace wrapper at two handoffs and allocated 96 B on the five-node
  test. Passing a prepared job by reference reduced the same check to
  zero. The native fixture and warmed Proper interval both allocate zero.
  Proper's 1,728 B of first-use storage after reset matched its untraced
  control. The standalone profiler uses a typed function boundary after
  an initial measurement included 16 B at the call site.
- **MR-54 · recovery passed.** The independent review and gated tests
  checked producer publication, joins and drain ordering. Rejected budgets
  remain distinct from the verified choice. Invalid candidates keep the
  original validation errors. The cache test rejected an altered final
  Classic exposure, retained the attempt and recovered on fresh state.
  Injecting a HIP completion error and a failed reset left the simulation
  stopped. The failed frame had no elapsed-device claim. A successful
  reset then reproduced the reference.
- **MR-55 · scientific and storage gates passed.** All 70 reader
  trajectories (14,000 exposures) hit their decision and required no
  regenerated serial exposures or retries. Every instrument retained a
  single digest across both versions. Each cold reader checked 800
  product fingerprints. Warm verification compared the four complete
  arrays per exposure. Retained histories were 96,074,440 and
  186,424,040 B. All warm loops reported 44,800 B and zero GC time.
  All 32 input files across the four directories retained their checksums.
- **MR-56 · latency gates passed at the specified aggregation.** Classic's
  largest individual matched median increase was 5.45% in trial 5,
  despite identical budgets and no frame-loop GC. The cause remains
  unresolved. All aggregate increases fell below 5%. The largest
  individual increase with tracing was 4.93% for Copper p95, below the
  10% target. Median cold startup rose by 0.118 s on Classic and 0.413 s
  on Copper with tracing off. Warm byte comparison also rose from 31.4
  to 37.5 ms and 63.1 to 86.0 ms respectively. These are small samples
  on an unpaced host. Treat small gains and regressions as observations
  and retain the existing defaults.

- **MR-57 · nested optical execution corrected.** Instrumenting each
  nested owner changed its concrete configuration. The ranked test
  rejected the disposable profile factory. Collecting both jobs at the
  enclosing rate graph keeps the child types unchanged, preserves
  activation counts and avoids duplicate timing. The same test passed
  after the correction, together with a tuned budget and reset.

### Verification and decision

On Julia 1.13.5 with four default threads and one GC thread, run the
following from the project root. Use a test environment with the package
and its test extras for the first three checks. The two integration
projects use the local AOS path.

```bash
julia --startup-file=no --project="$test_env" --threads=4,0 --gcthreads=1 test/runtests.jl quality algorithm-graphs
julia --startup-file=no --project="$test_env" --threads=4,0 --gcthreads=1 test/runtests.jl graph-input-copy
julia --startup-file=no --project="$test_env" --threads=4,0 --gcthreads=1 -e 'using AdaptiveOpticsSim, Test; include("test/reviewed_supported_api.jl"); include("test/ci/test_impact_planner.jl")'
p=examples/integrations/multirate
julia --startup-file=no --project="$p" --threads=4,0 --gcthreads=1 "$p/runtests.jl"
julia --startup-file=no --project="$p" --threads=4,0 --gcthreads=1 "$p/branches.jl" --native
julia --startup-file=no --project="$p/amdgpu" --threads=4,0 --gcthreads=1 "$p/amdgpu/runtests.jl"
julia --startup-file=no --project="$p/amdgpu" --threads=4,0 --gcthreads=1 "$p/amdgpu/recovery.jl"
julia --startup-file=no --project="$p/instruments" --threads=4,0 --gcthreads=1 "$p/instruments/test_reference_cache.jl" ../adaptive-optics-simulations
```

These selectors passed, including 161 graph diagnostic checks, 275
optical branch checks, 604 isolated device recovery checks and 116
reference and cache checks. An independent JSON reader verified 236
complete events exported using JSON.jl 1.14.0 from 59 two-branch
evaluations. DOT text was checked directly. GUI rendering and import
into Perfetto were not exercised.

**Decision.** The local CPU milestone meets gate A. The additional
HIP measurements and recovery checks support the synchronous paths
exercised on this host. Gate B still requires CUDA on rtc and separate
overlap qualification. Gate C needs explicit alternative placements,
measured cut costs and held-out validation of predicted ordering.
The two REVOLT cases validate software controllers with private arrays.
They establish neither hardware timing nor multi-device scaling.

## Phase 6 explicit placement and overlap

Start from the 0.5.0 tree `12ceaa9c` (tag `daab9390`, merged at
`1b0fbeb3`). The pull was current. Implementation `0e897027` on
`codex/phase-6-amdgpu` in the main AdaptiveOpticsSim.jl checkout
preserves the two unrelated untracked benchmark
directories for FFT pairs and propagation traffic. This phase tests the
placement contract at application boundaries. Keep graph selection explicit,
the serial default, one trajectory writer and the existing graph schemas.

### 6a — Completion and failure

Use the same six CPU/device trajectories, shutter checks and transfer
oracles on each accelerator. Require capture of native optical trains.
Record stream events only for traced frames and read them after the
existing wait. A failed synchronization cannot report device time.
Interrupt after submission, reject ticket reuse, inject a completion error
and fail the first reset. No product is available from a failed simulation.
Require a fresh serial trajectory after recovery. Keep device timestamps
separate from host stamps and from the simulation clock.

### 6b — Place the two rate branches

Keep the atmosphere, mirror, composition, Pyramid, WFS integration and WFS
detector on one exact device. Keep the controller and its command queue
on the host. A successful composition freezes one pupil. Allow the science
graph, shutter and detector to stay there or move together to the CPU.
The latter reserves one additional n × n Float32 pupil before execution
and copies it once per refresh. Reject a cut larger than its explicit
byte budget. Integrate each old rate before replacing it.

For each placement compare sequential execution with a Pyramid ticket
held across the independent science work. Only the two readers can overlap.
The submitting task joins in a finally block, including when the other
branch fails. Both rates must retire before the next event. The published
time, command and frame sequence must match the single-device reference.
Require identical WFS pixels and commands, a relative science error below
8 × 10⁻⁴ and exact same-placement reset. Test native and Proper paths.

### 6c — Prediction and acceptance

Measure the branch work, transfers, synchronization and storage on disposable
inputs. Predict serial costs by addition and overlapped costs by the longer
of the independent paths plus unavoidable launch and join work. Freeze the
prediction before replaying held-out trajectories. Record actual ordering,
including inversions. Treat event interval intersection as a bound on
possible simultaneous kernel work. Evaluate synchronized total latency
separately. Gate each device independently.

For full REVOLT Classic and Copper runs retain the authored plant, the
500 Hz command order and the scheduled CPU controller. Require all 200
exposures on each accepted run to match the corresponding backend's 0.5.0
control for raw pixels, command, constraint feedback and pupil OPD. Reject
any changed history or memory violation. Report setup and first use
separately. Use repeated unpaced runs with nearest-rank tails. A candidate
must improve both median and p95 by at least 5% on held-out runs before
recommending a change. Retain outliers. No automatic placement, feedback
pipelining across exposures or hardware deadline claim follows from this test.

### Reproduction and interpretation

Use the [two isolated projects and commands](examples/integrations/multirate/README.md#compare-placement-costs-and-full-revolt-trajectories)
with Julia 1.13.5. The 1.10.14 LTS line is outside the projects’ Julia 1.13
compatibility range. The results use AOC 0.18.9, Proper 0.4.11,
FilterGraphs 0.12.1, FGA 0.14.1, FFTW.jl 1.10.0, PipeWireAORTC 0.10.2
and PipeWireAO_jll 4.0.13+0. The driver checks the pinned declarations
and all ordered calibration inputs from `adaptive-optics-simulations`
(`83c846f2` with existing local edits and `c9add75` on rtc). Neither
instrument checkout was changed. The two source trees use the same
driver, parser artifact, resolved manifests and fixtures on each host.
The application runs on private arrays without starting a PipeWire
service. The CPU fallback and device cases keep the same command scale
of 10⁻⁶ m per µm OPD.

| Host | CPU and affinity | Accelerator |
| --- | --- | --- |
| rtc-devel | Ryzen 7 6800H, 2/4/6/8 | Radeon 680M, gfx1030, HIP device 1, AMDGPU 2.13.1, ROCm_Runtime 10.2.2 |
| rtc | Ryzen 9 9950X3D, 8/10/12/14 | GeForce RTX 3080 10 GiB, device 0, CUDA.jl 6.6.0, runtime 13.5.0, driver 620.70.10 |

Use four Julia compute threads, no interactive pool, one GC thread and
one FFTW and BLAS thread for device runs. Disable scalar indexing. Run
one experiment per host at a time. No hard isolation, clock locking or
cross-host speed comparison. Each process starts with the Classic case.
First use includes remaining compiler work, while imports and fixture
hashing precede measurement. Device pool high water is an absolute
process counter with an 8 GiB rejection threshold. It can include earlier
owners awaiting collection and excludes some native library storage.
The threshold checks observed use after a trial. Only the configured
pupil allocation limit is enforced before preparation.

The [four-way experiment](examples/integrations/multirate/placement.jl)
measures a 10 ms native trajectory at 128 × 128. For seed 17, use the
median of seven complete serial runs at each location and 31 isolated
refreshes after warmup. Each trajectory has 59 rate activations and 20
WFS readouts (1,280 B). The CPU science option moves 3,866,624 B of OPD
through one 65,536 B buffer. Freeze the two serial medians and these
optimistic predictions before switching to seed 29.

```text
R = measured serial cycle − 59 × (submit + wait + pupil copy + science)
predicted overlap = R + 59 × (submit + max(wait, pupil copy + science))
```

Only the observed post-submit wait can be hidden. The model assumes
no contention and no extra join cost. Compare 20 untraced held-out runs
per placement after trial zero, alternating order and preparing fresh
state outside each timed region. Check readout, applied command, model
time, counts and science image against the device control. A separate
traced pass checks event order, science rates, camera publication and
command identity at the boundaries. Compare only events on the same
device clock. The host intervals include any time waiting on the driver.

The [REVOLT driver](examples/integrations/multirate/instruments/accelerator.jl)
retains the five-node plant and 277 command coordinates. `whole` captures
it as one graph. `split` prepares separate atmosphere and mirror graphs
and a captured composition, WFS and detector tail. The tail borrows both
completed products. `overlap` defers the atmosphere wait across the mirror.
`host_mirror` also moves the mirror to the CPU and stages its surface.
Split setup includes the instrument loader building the original captured
plant before extracting its definition. Treat setup and pool peaks as
costs of this experiment.

Frame time includes the 1,108 B command upload for a device mirror,
detector download, rounding, scheduled controller, feedback, next command
and diagnostic snapshots. Detector and pupil downloads together are
726,016 B on Classic and 937,984 B on Copper. A separate pass over the
snapshots compares each first attempt with the same backend’s whole
control. The control must have the release SHA-256 for the concatenated
history. Digest work follows the timing window. Each accepted case then
runs three more times with fresh setup and alternating order. Report
the median of the three run medians, p95s and p99s, plus the largest
individual frame. All first frames count. Three runs can expose large
effects but provide little precision for tails. These are explicit
placements with no online tuning or cache lookup.

### Full REVOLT results

The [AMDGPU controls](benchmarks/results/platform/2026-12-24-accelerator-placement/amdgpu/release/runs.csv),
[AMDGPU trials](benchmarks/results/platform/2026-12-24-accelerator-placement/amdgpu/candidate/runs.csv),
[CUDA controls](benchmarks/results/platform/2026-12-24-accelerator-placement/cuda/release/runs.csv)
and [CUDA trials](benchmarks/results/platform/2026-12-24-accelerator-placement/cuda/candidate/runs.csv)
retain trial zero, rejections, Julia allocations and pool counters. Each
adjacent `frames.csv` contains the individual unpaced exposures. Setup
and 200-frame columns below are separate warm medians. Peak includes
trial zero.

| Device | Loop | Execution | Setup ms | 200 frames ms | Median ms | p95 ms | p99 ms | Max ms | Peak MiB |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| AMDGPU | Classic | 0.5.0 | 161.2 | 399.5 | 1.577 | 1.710 | 1.809 | 92.201 | 400 |
| AMDGPU | Classic | whole | 155.9 | 398.8 | 1.530 | 1.699 | 1.727 | 91.683 | 400 |
| AMDGPU | Classic | split | 272.3 | 411.5 | 1.571 | 1.714 | 1.734 | 92.990 | 777 |
| AMDGPU | Classic | overlap | 360.4 | 314.3 | 1.542 | 1.700 | 1.733 | 3.698 | 777 |
| AMDGPU | Copper | 0.5.0 | 361.4 | 10774.9 | 53.574 | 54.206 | 55.491 | 127.363 | 904 |
| AMDGPU | Copper | whole | 327.2 | 10796.3 | 53.610 | 54.210 | 55.909 | 124.621 | 904 |
| AMDGPU | Copper | split | 654.6 | 10688.1 | 53.293 | 54.050 | 55.318 | 134.463 | 1807 |
| AMDGPU | Copper | overlap | 660.1 | 10723.8 | 53.495 | 54.106 | 55.531 | 57.348 | 1807 |
| CUDA | Classic | 0.5.0 | 38.7 | 80.1 | 0.382 | 0.426 | 0.582 | 0.677 | 318 |
| CUDA | Classic | whole | 37.2 | 76.9 | 0.380 | 0.423 | 0.428 | 0.591 | 318 |
| CUDA | Classic | split | 45.1 | 78.4 | 0.390 | 0.395 | 0.405 | 0.636 | 614 |
| CUDA | Classic | overlap | 45.1 | 76.2 | 0.379 | 0.383 | 0.390 | 0.600 | 614 |
| CUDA | Copper | 0.5.0 | 81.7 | 1012.7 | 5.057 | 5.087 | 5.094 | 5.288 | 572 |
| CUDA | Copper | whole | 63.6 | 1011.0 | 5.054 | 5.060 | 5.069 | 5.312 | 572 |
| CUDA | Copper | split | 85.4 | 1014.0 | 5.068 | 5.075 | 5.097 | 5.325 | 1153 |
| CUDA | Copper | overlap | 86.1 | 1012.9 | 5.059 | 5.086 | 5.099 | 5.333 | 1153 |

**Release agreement.** All 64 accepted trajectories matched their
backend’s release history, 12,800 exposures in total. The four CPU mirror
trials completed 200 exposures apiece but failed the acceptance check.
On AMDGPU the first changed product was pupil OPD at frame 2 on Classic
and 3 on Copper. Both histories also failed numerical equality. On CUDA,
OPD first differed at frames 2 and 9 respectively. The histories compared
numerically equal but differed in signed zeros. A CPU mirror also changes
the inbound payload from 1,108 B to 230,400 or 921,600 B per exposure.
These trials combine a placement change with a deferred wait. They do
not isolate a transfer penalty. No assumption of bitwise equivalence
between GPU vendors or between CPU and GPU plants is required.

**Setup and allocation.** On AMDGPU the first Classic whole setup and
run took 54.58 and 5.97 s on 0.5.0 and 54.61 and 6.07 s on the candidate.
The corresponding CUDA pairs were 45.92 and 3.56 s, then 46.08 and
3.49 s. Copper ran second. Its whole candidate setup and run took
16.54 and 13.86 s on AMDGPU and 8.93 and 2.94 s on CUDA. Later variants
share compilation. Median warmed allocations per 200 frames were
44,800 B for Classic and 44,896 B for Copper on AMDGPU, 51,200 B on CUDA
for both. The extra split graph owners roughly doubled the observed
pool peaks. No trial exceeded the pool limit.

**Outliers and payoff.** The six warm AMDGPU Classic whole runs across
both builds had first frames of 82.3–92.2 ms. No later frame exceeded
2.34 ms. Julia recorded zero collection time in these runs. The cause
of the first-frame delay remains open. All three warm overlap maxima
were below 3.70 ms but trial zero reached 60.8 ms. The median of the
paired setup plus run totals rose from 571 to 675 ms for Classic and
from 11.13 to 11.39 s for Copper versus 0.5.0. On CUDA the corresponding
totals rose from 119 to 121 ms and 1.094 to 1.098 s. Comparing the warm
Classic overlap frames with 0.5.0 on CUDA, p95 fell 10.0% but the
median fell just 0.6%. Neither instrument cleared both 5% thresholds on
either host. Keep the whole graph. A 2 ms model step implies no claim
about sustained delivery or a worst-case deadline on either machine.

### Held-out placement results

The [AMDGPU predictions](benchmarks/results/platform/2026-12-24-accelerator-placement/amdgpu/placement/predictions.csv)
and [CUDA predictions](benchmarks/results/platform/2026-12-24-accelerator-placement/cuda/placement/predictions.csv)
both ranked CPU science with a deferred wait first. The
[AMDGPU runs](benchmarks/results/platform/2026-12-24-accelerator-placement/amdgpu/placement/replays.csv)
and [CUDA runs](benchmarks/results/platform/2026-12-24-accelerator-placement/cuda/placement/replays.csv)
ranked it last by median. The differences between the two CPU science
modes were small, and both trailed the device-only paths. Setup and
Julia allocation columns give medians across fresh held-out runs.

| Device | Science | Pyramid wait | Predicted ms | Median ms | p95 ms | Max ms | Setup ms | Julia B/run |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| AMDGPU | device | immediate | 48.849 | 39.275 | 40.960 | 41.116 | 61.244 | 11,552 |
| AMDGPU | device | deferred | 44.908 | 39.980 | 41.312 | 41.464 | 61.396 | 11,552 |
| AMDGPU | CPU | immediate | 46.603 | 47.689 | 49.993 | 50.951 | 53.183 | 11,392 |
| AMDGPU | CPU | deferred | 35.330 | 47.721 | 48.895 | 50.574 | 53.041 | 11,392 |
| CUDA | device | immediate | 14.206 | 14.398 | 14.605 | 14.616 | 22.062 | 128,960 |
| CUDA | device | deferred | 13.085 | 13.917 | 14.032 | 14.048 | 22.101 | 104,976 |
| CUDA | CPU | immediate | 19.536 | 19.551 | 19.811 | 19.853 | 21.870 | 115,440 |
| CUDA | CPU | deferred | 12.628 | 19.583 | 19.677 | 19.819 | 21.898 | 126,480 |

The worst relative science image errors with CPU science were
1.85 × 10⁻⁹ on AMDGPU and 1.45 × 10⁻⁷ on CUDA. Both device-only modes
reproduced the image exactly. The largest observed pool readings,
including preparation and probing, were 101.71 and 89.42 MiB.
The original device control already missed its AMDGPU prediction by
9.57 ms. The probes measured resets and isolated stages while the paired
runs started with fresh calibration. Additional seeds and paired probes
would be needed to separate lifecycle and run-to-run effects.

The [HIP intervals](benchmarks/results/platform/2026-12-24-accelerator-placement/amdgpu/placement/intervals.csv)
and [CUDA intervals](benchmarks/results/platform/2026-12-24-accelerator-placement/cuda/placement/intervals.csv)
show zero intersection between the two device graphs on all 59 refreshes
with either wait policy. Deferral reduced the summed final Pyramid wait
from 26.187 to 0.033 ms on AMDGPU and from 8.805 to 0.016 ms on CUDA.
Between submission and that wait the coordinator spent 39.305 and
10.105 ms respectively. This window includes preparing the science field
on the caller stream and fencing it before the captured science graph.
With CPU science on CUDA the same window lasted 15.843 ms for just
2.729 ms inside the science graph. An isolated 10.45 µs pupil copy
does not predict the cost of accessing a borrowed device buffer while
another graph is in flight. The timestamps alone cannot identify the
individual wait causing the discrepancy.

### Independent kernel traces

A separate warmed replay with graph timing off checked actual dispatch
timestamps. Run [rocprofv3 with the two ranges](examples/integrations/multirate/README.md#capture-a-warmed-hip-trace)
and the [CUPTI activity trace](examples/integrations/multirate/README.md#capture-a-warmed-cuda-trace).
For each case sort the kernels by start time and intersect positive-duration
intervals on distinct streams. The
[activity counts](benchmarks/results/platform/2026-12-24-accelerator-placement/dispatches.csv)
exclude setup, reset and host-side API durations.

- On the 680M both cases recorded 1,529 dispatches from eight streams
  on a single reported queue. Each range included 59 `hipGraphLaunch`
  calls, 201 `hipMemcpyWithStream` calls and 1,129 `hipStreamSynchronize`
  calls. API counts alone cannot identify blocking duration.
- On the RTX 3080 both cases recorded 1,287 kernels from eight streams.
  The device-to-host activity included 118 four-byte transfers and
  twenty 64-byte readouts. Counting only the WFS payload misses the
  small per-interval status traffic.
- No kernel pair on distinct streams intersected in any of these four
  traces. This finding covers the two device-only rate graphs in the
  measured application. It does not rule out concurrency on other
  workloads, including the separate REVOLT root graphs. Profiling also
  perturbs execution, so only the unprofiled measurements inform the
  performance decision.

### CPU control and tuning on rtc

This supplementary [release](benchmarks/results/platform/2026-12-24-accelerator-placement/cpu/release/runs.csv)
and [candidate](benchmarks/results/platform/2026-12-24-accelerator-placement/cpu/dev/runs.csv)
comparison used the same instrument driver with the 0.5.0 or phase 6
package source. Use [session.jl](examples/integrations/multirate/instruments/session.jl)
with the plain build, a 201,326,592 B retention limit, fresh directories
and two warm rounds. Trial zero includes serial reference generation,
a search, verification and any retry. First wall time includes process
launch and imports. The two reuse columns are complete in-process times.
These runs use the CPU graph and its own serial reference. They should
not be used to estimate a GPU speedup.

| Loop | Build | Reference s | Select s | First wall s | Reuse 1 s | Reuse 2 s |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Classic | 0.5.0 | 27.38 | 6.57 | 46.84 | 2.322 | 2.417 |
| Classic | Phase 6 | 27.44 | 6.56 | 46.91 | 2.294 | 2.365 |
| Copper | 0.5.0 | 44.68 | 16.01 | 121.76 | 19.343 | 18.555 |
| Copper | Phase 6 | 44.61 | 16.13 | 122.78 | 19.783 | 21.985 |

**Classic planning control.** Both selections used four FFTW threads.
Each verified against its own 200-frame serial reference, but the two
independently planned serial histories had different digests. Use the
[paired control](benchmarks/results/platform/2026-12-24-graph-diagnostics/paired.jl)
with the release cache in the script’s `p58` slot. Transferring the
release serial and optimized FFTW wisdom to the candidate reproduced
the release digest and verified the four-thread result. No history
or generated optical products were transferred. Compare only these
[matched runs](benchmarks/results/platform/2026-12-24-accelerator-placement/cpu/matched/runs.csv)
with the release when requiring the same trajectory. Their two warm
frame medians averaged 5.457 ms against 5.393 ms for the release. The
corresponding p95s averaged 5.917 and 5.919 ms.

**Copper fallback.** Both fresh searches tried four FFTW threads and
rejected the first attempt at exposure 140 for changed raw pixels and
command. Both recovered with a new serial plant and stored the serial
decision. The release and candidate serial digests agree. Each first
reuse verified with hashes and the next used retained bytes. The
[release attempts](benchmarks/results/platform/2026-12-24-accelerator-placement/cpu/release/attempts.csv)
and [candidate attempts](benchmarks/results/platform/2026-12-24-accelerator-placement/cpu/dev/attempts.csv)
keep the rejected timings separate. Trial zero’s 21.985 s warm
candidate result warranted a reversed-order check. Reopen the same
decisions in fresh processes, candidate first, with one warm round
each (trial one). No new serial reference was generated. Warm medians
were 85.649 ms on the candidate and 86.035 ms on the release. Whole
verified reuse took 18.554 and 18.648 s. The slower sample did not
repeat. Its cause is unresolved and the observations do not establish a
CPU speedup or a persistent regression.

### Phase 6 review

- **MR-58 · high, confirmed and corrected.** Source review found that
  a rejected Pyramid submission could be reported as a science failure
  because it set neither the failed flag nor a ticket. The boundary now
  records science errors inside that operation using its own ordinal.
  Exhausting a submission identifier exercises the early rejection.
  The submitting task drains the Pyramid even on science failure.
  If both operations throw, the failed wait takes precedence so the
  failed stream must be recovered. Products stay unavailable through
  failed reset. The injected completion error follows real backend
  synchronization and cannot simulate every hardware fault.
- **MR-59 · high, confirmed and corrected.** Independent review identified
  an uninitialized CPU mirror staging buffer in the REVOLT driver.
  [Capture warmup](src/algorithm_graphs/core/captured_execution.jl)
  executes the tail before frame one. The driver now zeroes and fences
  the entire surface first. The other cut inputs are reset by the
  atmosphere and mirror owners. The reported CPU mirror rejections
  persisted with initialized storage.
- **MR-60 · high, observed and corrected.** The initial numerical
  comparison would have timed both CUDA CPU mirror cases as valid.
  Independent history digests differed. The driver now checks each
  product with `isequal`, checks the digest and records the first
  different product and frame. No rejected history enters the warm set.
- **MR-61 · medium, observed and corrected.** The original CUDA shutter
  check allocated 576 B in a warmed interval. Raw launch and status
  readback probes both allocated. Reusing the backend’s packed argument
  tracking and prepared stream readback removed the status overhead.
  Passing 128 as a static kernel parameter still allocated 144 B in
  the regression. Passing the same size at launch on CUDA restored zero
  bytes for 4, 8 and 128 grids. Keep the existing HIP launch. The
  zero-allocation claim covers the interval check only.
- **MR-62 · gate B passed for the tested paths.** The six CPU/device
  trajectories on each host included native and Proper optics. Worst
  absolute applied tilt and OPD errors across both hosts were
  1.43 × 10⁻¹⁴ m and 2.14 × 10⁻¹⁴ m or less. Relative WFS and
  science errors stayed below 2.16 × 10⁻⁷ and 1.13 × 10⁻⁷.
  The [common checks](examples/integrations/multirate/accelerator_tests.jl)
  and [placement checks](examples/integrations/multirate/placement_tests.jl)
  cover transfer order, ownership, interrupted submission, stale
  tickets, exact replay, held commands and a one-byte cut budget miss.
- **MR-63 · gate C failed on both devices.** The explicit placements
  are useful experiments. Neither the order prediction nor the REVOLT
  payoff supports changing defaults. Before considering an allocator,
  measure staging and field preparation with the producer ticket
  pending, including array ownership waits. Compare an explicit,
  event-ordered field preparation on a private stream with the current
  fenced path. Repeat the held-out ranking and full closed loops before
  promoting any placement. Keep distributed GPU-aware MPI and hardware
  transport as separate experiments.

### Verification

- Both device projects passed 10,518 assertions in `runtests.jl` and
  1,212 in a separate `recovery.jl` process (606 per wait policy).
  The CUDA synchronous kernel completion and prepared context selectors
  passed another 37 checks. Each real-device run disabled scalar indexing.
- The CPU multi-rate `runtests.jl` passed 806 checks and
  `branches.jl --native` passed 275. The instrument `runtests.jl`
  passed 14 and `test_reference_cache.jl` with the instrument root passed
  116. These focused suites cover the changed ownership boundaries.
- Recomputed run medians, nearest-rank tails and maxima from the frame
  CSVs. Checked every 200-frame sequence, all release digests, rejection
  labels and pool limits. Each placement has 20 warm samples plus trial
  zero and 59 traced refreshes on each backend. The exercise covers
  software simulation on two individual hosts. No hardware-in-the-loop,
  MPI or cross-host latency measurement was made.

## Phase 6.1 event-ordered field formation

### Hypothesis and contract

MR-63 found that two pending graph submissions could spend nearly all
their time executing in sequence. In phase 6 the Pyramid acquired the
pupil before the caller requested it for field formation. The caller
also waited for the field before submitting the science graph. Check
whether moving field formation ahead of the Pyramid kernels and
releasing the science graph with a stream event permits concurrent work.

Keep `RatePlacement()` unchanged. The opt-in
`RatePlacement(overlap=true, field_event=true)` admits native device
science with a single submitting task. Proper has its own formation
path. CPU science still requires a host-visible pupil. Reject either
combination with the field event. Preserve the exposure calculation,
control epochs, physical units, one outstanding step per graph and one
writer per mutable product.

1. Complete pupil composition and preflight the science owner before
   touching its input. A pending or stopped consumer still owns its
   bound field. A rejected submission must not overwrite it.
2. Reserve the Pyramid frame. In its private stream enqueue the existing
   asynchronous field formation kernel, record a prepared event and
   continue with the Pyramid kernels. Both operations read the same
   completed pupil. The field is an application-owned input to science.
   No Pyramid graph output is consumed before publication.
3. Reserve the science frame. Wait for the field event on the science
   stream and launch the native captured optical train. The event adds
   no caller-stream fence, host copy or extra pupil. Both prefixes share
   GraphCore’s normal preflight, enqueue failure drain and ticket
   lifecycle. No new public scheduler API is needed.
4. Retire science and join Pyramid even on failure. Do not reuse an
   event generation, field or pupil until both branches retire. A failed
   producer or consumer stops publication. Reset drains failed owners
   before releasing their bindings and prepares a fresh event.

### Experimental protocol

The phase 6 control was `97028f82`. The pull fetched `21c7bba1`,
including compiled-optics CPU profiling changes. The two histories
had diverged. Merge `093c18aa` joined them on `codex/phase-6.1` in
the main AdaptiveOpticsSim.jl checkout. The two pre-existing untracked
FFT and propagation benchmark directories stayed untouched.
The [reproduction commands](examples/integrations/multirate/README.md#compare-against-phase-6)
use the same pinned fixtures, hosts, CPU affinity, single-thread
numerical libraries and device projects as phase 6. Julia 1.13.5 ran on
both hosts. The examples exclude Julia 1.10.14 LTS. Use the Radeon
primarily for portability and the RTX 3080 on rtc for CUDA. Evaluate
each change within its own host.

Run the original phase 6 controls again. For native science repeat
the seed 17 serial and branch probes and measure 31 refreshes with
the Pyramid ticket pending at each placement. Time the actual CPU
staging or device formation call and subsequent fence separately.
The device formation call itself includes synchronization in the
original path. The probes include host submission and driver waits.
Replace the isolated refresh with a complete pair on the same frozen
input. Use medians for each measured term. Keep the original optimistic
estimate for comparison. An event replaces the serial device pair.

```text
predicted trajectory = serial trajectory + 59 × (paired refresh − serial refresh)
```

Freeze all predictions before timing 20 fresh seed 29 trajectories
per mode after first use. Each covers 10 ms of model time. Reverse
the order on alternating trials. Include
all waits and leave tracing off. Compare to the original branch modes
again in the same process. Require unchanged WFS readout and command,
exact native device rates and image, and the existing CPU science
tolerance. Keep the 8 GiB pool limit and report setup separately.

REVOLT has an atmosphere and a mirror feeding composition, followed
by one WFS and detector. It has no independent science camera. Compare
the original whole capture, the phase 6 split with a deferred atmosphere
wait, and the existing grouped stream executor. Submit the independent
roots to two lanes. An event after the command upload orders the second
lane before the mirror reads it. The grouped executor joins the roots
before composition. Preserve one complete scheduled decision and the
explicit detector and diagnostic pupil downloads per exposure. Reject
any change in the 200-exposure history against the corresponding
phase 6 whole digest, including the sign of zero. Retain rejected
attempts outside the warm comparison. Require at least 5% improvement
in both median and p95 before proposing a change of default.

Use ROCprofiler and CUPTI on separate warmed executions. For REVOLT
run 8 warm exposures, trace exposures 9–20, finish the trajectory and
verify the full history again. For the two-rate case trace the complete
second trajectory after reset. Graph event intervals include work and
waits in prefixes. A marker
intersection is insufficient to claim concurrent kernels. For each
trace intersect actual kernel intervals on distinct streams using a
single device clock. Count the union of positive intersections once,
including when three kernels coincide. Exclude transfer records and
same-stream intersections. Retain stream identities and durations
separately from unprofiled latency.

### Measured refresh costs

The [Radeon probes](benchmarks/results/platform/2026-12-24-event-handoff/amdgpu/phase61/placement)
and [RTX probes](benchmarks/results/platform/2026-12-24-event-handoff/cuda/phase61/placement)
show where the old deferred wait reappears. All entries are medians in
µs. The isolated device column includes **all** science work. With
Pyramid pending, the next two columns measure just the formation call
and the explicit fence that follows it. Host columns measure the full
pupil staging operation, including synchronization.

| Device | Isolated device science | Pending formation | Following fence | Isolated host copy | Pending host copy |
| --- | ---: | ---: | ---: | ---: | ---: |
| Radeon | 69.11 | 451.20 | 0.40 | 28.72 | 426.20 |
| RTX | 19.16 | 145.50 | 0.31 | 10.72 | 153.52 |

Most of the extra host time was inside formation or staging. These
measurements do not separate buffer ownership, queue delay and execution
inside those calls. The no-copy device probe's staging column in
`pending.csv` contains only the conditional and timestamp overhead.

### Held-out two-rate results

Times are ms per complete trajectory. Each observed entry gives median
and nearest-rank p95 across 20 fresh runs. Phase 6 uses the original
driver. Phase 6.1 includes the same controls in the event process.
Predictions below use phase 6.1 probes and the paired estimator, with
measured serial medians for the two sequential modes.

| Backend | Placement | Phase 6 | Predicted | Phase 6.1 |
| --- | --- | ---: | ---: | ---: |
| AMDGPU | Device serial | 39.038 / 39.946 | 48.029 | 39.175 / 40.349 |
| AMDGPU | Device deferred | 39.603 / 40.195 | 46.373 | 39.304 / 40.587 |
| AMDGPU | Field event | — | 45.654 | 38.492 / 39.694 |
| AMDGPU | CPU science serial | 49.414 / 50.504 | 45.626 | 47.789 / 49.373 |
| AMDGPU | CPU science deferred | 47.753 / 49.499 | 45.224 | 48.666 / 51.342 |
| CUDA | Device serial | 14.568 / 14.755 | 14.401 | 14.487 / 16.789 |
| CUDA | Device deferred | 14.025 / 14.115 | 14.050 | 14.045 / 18.269 |
| CUDA | Field event | — | 13.342 | 13.484 / 18.271 |
| CUDA | CPU science serial | 20.215 / 20.597 | 19.663 | 20.238 / 25.784 |
| CUDA | CPU science deferred | 20.093 / 20.455 | 19.719 | 20.204 / 20.533 |

The optimistic model picked CPU science with a deferred wait on both
devices (34.528 and 12.619 ms). Pairing correctly picked the CUDA event
and separated CPU science from the three faster placements. It reversed
the two CPU placements, whose medians differed by 0.034 ms. On AMDGPU
it still picked CPU science. The reset-based device serial probe alone
overstated fresh trajectory time by 8.85 ms.

Against the same-process deferred control the event won 18 of 20 paired
trials on each GPU. The median reduction was 2.1% on AMDGPU and 4.0% on
CUDA. Median event setup was 61.79 and 23.13 ms respectively. The
replay still allocated host memory. Median bytes per trajectory rose
from 11,552 to 50,256 on AMDGPU and from 104,976 to 162,960 on CUDA.
There was no additional pupil transfer. The highest recorded placement
pool readings including probes were 101.71 and 89.42 MiB. Native
science reproduced the serial image numerically on every replay.
CPU science relative error stayed below 1.46 × 10⁻⁷.

CUDA latency varied between processes. The [pilot](benchmarks/results/platform/2026-12-24-event-handoff/cuda/pilot/replays.csv)
preceded the paired predictor. It measured 13.592 / 13.824 ms with the
event and 14.186 / 14.303 ms with a deferred wait. In the primary run
trials 14 and 15 slowed together across several modes. A [fresh repeat](benchmarks/results/platform/2026-12-24-event-handoff/cuda/repeat)
measured 13.572 / 15.020 ms with the event, 14.078 / 14.280 ms deferred
and 14.697 / 15.748 ms serial. Other CPU jobs ran on rtc. GPU checks
sampled only our process during active runs and an idle GPU before and
after the repeat. Neither those samples nor the zero reported GC time
establish the cause. Keep all trials. Only the median advantage over serial repeated consistently.

### Full REVOLT comparison

The [AMDGPU](benchmarks/results/platform/2026-12-24-event-handoff/amdgpu) and [CUDA](benchmarks/results/platform/2026-12-24-event-handoff/cuda) records
include raw frame latency, first use, setup, bytes, history digests and
rejection details. The `phase6` directory contains the rerun of the
original four policies. The table compares whole capture, split capture
with deferred wait (`overlap`) and the new grouped experiment. There is
no field event in this single-camera instrument topology.

Each entry is median / p95 in **ms per exposure**, taking the median
of three per-run statistics. Each run prepares a new plant then executes
all 200 exposures, with forward, reverse, forward policy order. Include
the first exposure. The diagnostic downloads cost 726,016 B per Classic
exposure and 937,984 B per Copper exposure including the detector.
The command upload is 1,108 B. No autotuning runs in the timed loop.

| Device | Loop | 6 whole | 6 overlap | 6.1 whole | 6.1 overlap | 6.1 grouped |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Radeon | Classic | 1.533 / 1.678 | 1.527 / 1.681 | 1.535 / 1.680 | 1.517 / 1.685 | 2.121 / 2.410 |
| Radeon | Copper | 53.570 / 54.715 | 53.518 / 54.288 | 53.558 / 54.681 | 53.203 / 53.794 | 53.772 / 55.012 |
| RTX | Classic | 0.381 / 0.418 | 0.379 / 0.386 | 0.388 / 0.399 | 0.388 / 0.433 | Rejected at 52 |
| RTX | Copper | 5.117 / 5.163 | 5.098 / 5.190 | 5.116 / 5.179 | 5.104 / 5.168 | 5.167 / 5.261 |

The following medians in **ms per run** separate warm preparation and
complete loop time. First-use columns are **seconds** for whole capture,
including remaining compilation. Copper follows Classic in each process.
Trial zero for the grouped mode also includes its first specialization.

| Device | Loop | 6 whole setup / run | 6.1 whole setup / run | 6.1 grouped setup / run | 6 first setup / run (s) | 6.1 first setup / run (s) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Radeon | Classic | 155 / 396 | 157 / 399 | 236 / 517 | 54.09 / 5.95 | 54.27 / 6.09 |
| Radeon | Copper | 328 / 10,817 | 315 / 10,812 | 569 / 10,766 | 16.35 / 13.90 | 15.67 / 13.89 |
| RTX | Classic | 36.9 / 77.3 | 38.1 / 77.9 | Rejected | 50.32 / 3.64 | 52.59 / 3.90 |
| RTX | Copper | 81.7 / 1,024 | 85.1 / 1,025 | 92.7 / 1,036 | 9.35 / 3.01 | 9.97 / 3.18 |

All 21 Radeon warm frames over 70 ms occurred at exposure 1, including
the 136.41 ms maximum. The corresponding maximum on CUDA was 5.74 ms.
No warm run reported GC time. The first-frame cost can reverse an
ordering based on medians. For example grouped Radeon Copper had a
slightly shorter total and a slower median than whole capture. CUDA
Copper's grouped warm execution allocated 916,224 host bytes at the
median compared with 51,200 for capture. Across measured placements
device pool peaks stayed below 1,808 MiB on AMDGPU and 1,153 MiB on
CUDA. These are process pool counters with the same exclusions as phase 6.

### Device kernel overlap

The [analysis script](benchmarks/summarize_multirate_activity.py)
uses [ROCprofiler dispatches](benchmarks/results/platform/2026-12-24-event-handoff/amdgpu/activity)
and [CUPTI activity](benchmarks/results/platform/2026-12-24-event-handoff/cuda/activity).
The tables use the union of all measured kernel intervals as the busy
time. An intersection means that two profiled kernel lifetimes overlapped.
These traces do not measure simultaneous instruction issue, occupancy
or time saved. Kernel traces, graph markers and latency measurements
came from three separate runs.

Both the serial and deferred two-rate policies recorded **zero**
cross-stream kernel intersection on both devices. Adding the event
produced a graph marker intersection on 59 of 59 refreshes per backend.
The independent kernel traces located it in the following operations.

- **CUDA.** Each case recorded 1,287 kernels. Streams 58 and 59 in the
  event case ran 590 and 236 kernels respectively. There were 255
  positive intersections, totaling 510.123 µs of 9,982.488 µs busy
  (5.11%). Pyramid binning overlapped science FFTs and intensity,
  and Pyramid intensity overlapped the science phase copy. The longest
  single intersection lasted 5.09 µs. The distinct graph-marker pass
  measured 797.841 µs total.
- **AMDGPU.** Each case recorded 1,529 dispatches across eight streams
  on one reported queue. All 59 intersections were between Pyramid
  binning on stream 41 and the science phase copy on stream 42.
  They covered 18.880 ms of 25.807 ms busy (73.16%). The [individual
  durations](benchmarks/results/platform/2026-12-24-event-handoff/amdgpu/activity/durations.csv) show why this
  percentage needs care. The phase copy grew from 3.17 µs deferred to
  314.91 µs with the event at the median, nearly as long as binning
  at 321.44 µs. A separate graph-marker pass recorded only 3.741 ms
  total intersection. The high share of overlapping intervals under
  ROCprofiler does not establish equivalent progress on both streams.

For REVOLT the original deferred split already ran atmospheric motion
and mirror kernels concurrently on both GPUs. Whole capture had no
cross-stream intersections in any of these four traces. The table
gives total concurrent µs across 12 exposures and the fraction of
kernel-active time for each policy. All policies were traced in the
phase 6.1 build to keep the profiler and driver fixed.

| Device | Loop | Deferred split | Grouped |
| --- | --- | ---: | ---: |
| Radeon | Classic | 682.36 µs (4.70%) | 0 |
| Radeon | Copper | 3,593.12 µs (0.56%) | 0 |
| RTX | Classic | 156.48 µs (9.07%) | 104.74 µs (4.97%, rejected) |
| RTX | Copper | 190.53 µs (0.32%) | 140.64 µs (0.24%) |

CUDA Copper's captured tail alone accounted for 58.76 ms of summed
kernel time in the 12-exposure split trace. Its two roots could hide
little of the full cost. The Radeon grouped runs used separate streams
but showed no overlapping kernel intervals in this window.

### Phase 6.1 review

- **MR-64 · ownership and failure, passed on both devices.**
  The [submission helper](src/algorithm_graphs/core/execution.jl)
  keeps both prefixes inside the existing graph reservation, preflight
  and failure drain. The [placement tests](examples/integrations/multirate/placement_tests.jl)
  poison the input field, compare the formed field and rates at every
  boundary, preserve a busy consumer's input and interrupt submission
  immediately after recording the event. The [failure suite](examples/integrations/multirate/device_recovery.jl)
  checks synchronization failure, failed reset and complete recovery.
  The contract still assumes one submitting task.
- **MR-65 · high, confirmed and excluded.** CUDA Classic grouped
  execution failed the bitwise admission test. A separate
  [one-stream experiment](benchmarks/results/platform/2026-12-24-event-handoff/cuda/streams/differences.csv)
  reproduced the grouped digest over all 200 exposures using ordinary
  node execution. At exposure 52, pupil OPD differed by up to
  2.96 × 10⁻¹² m, two raw pixels by one count each and the returned
  command by up to 4.79 × 10⁻¹¹ m. Constraint feedback stayed identical.
  The new command affects the next exposure. The discrepancy therefore
  exists upstream of that command and needs no parallelism to reproduce.
  Both ordinary modes use different execution paths from capture for
  [atmosphere motion](src/algorithm_graphs/nodes/atmosphere.jl) and
  [detector acquisition](src/algorithm_graphs/nodes/detectors.jl).
  This comparison cannot identify a particular kernel or rounding
  operation. Keep grouped execution experimental. Before any promotion,
  compare atmospheric motion and pre-detector rates with a fixed command
  sequence around exposure 52.
- **MR-66 · measurement limits, addressed.** The independent review
  identified the distinction between policy timing and isolated event
  overhead. Grouped execution also changes node implementations. Treat
  the full-loop measurements as policy comparisons. Check device
  activity separately from marker intersections. Preserve the
  distinction between numerical equality for native science and
  byte-exact histories for REVOLT.
- **MR-67 · gate C remains open.** Keep both the event and grouped
  paths opt-in. Pairing improves the CUDA ranking but reverses the CPU
  science choices in the primary run and still misses the fastest
  placement on AMDGPU. No eligible REVOLT policy cleared the 5% median
  and p95 threshold. Preserve whole capture for these loops. For further
  CUDA tuning, measure host allocations and wait time on the event path
  under controlled load. Continue using AMDGPU for portability and
  numerical checks. No automatic placement, transport, hardware timing
  or multi-GPU claim follows from these software runs.

### Verification

Implementation commit `66654d0f` passed 11,715
assertions in `runtests.jl` and 1,818 in isolated `recovery.jl` runs
on each GPU with scalar indexing disabled. On rtc, the CPU multi-rate and native
threaded branch selectors passed 806 and 275 checks. The resolved
instrument and backend environments were byte-identical between
revisions on each host. The extra `streams` diagnostic ran on CUDA
to investigate the rejection.

Recomputed medians, nearest-rank tails and maxima from every sequence
of 200 frame times. Checked all 97 comparison runs, including trial zero
and rejected histories, plus six CUDA diagnostic runs. All 69
warm histories matched the backend-specific phase 6 references. All
12 profiled histories matched their corresponding unprofiled attempts,
including the rejected CUDA Classic case. An independent sweep of
kernel start and stop times reproduced busy and concurrent durations
for all 18 traces. The interval calculation also passed 1,000 generated
cases including same-stream and multiway intersections.

## Phase 6.2 CUDA correctness and latency

The phase 6.1 control was `fe1f3d75` on
`codex/phase-6.1`. The pull found divergent histories. Merge
`fc234386` brought in upstream `fd43180e` (AOS 0.5.1, including
single-worker FFTW and BLAS tuning) on `codex/phase-6.2` in
`~/workspaces/codex/AdaptiveOpticsSim.jl`. The untracked FFT pairs
and propagation traffic result directories present at entry stayed
untouched. Tests and timings used disposable source copies.

Use [the same pinned REVOLT fixtures](examples/integrations/multirate/instruments/src/loop.jl)
as phase 6.1. The [commands](examples/integrations/multirate/README.md#compare-against-phase-61)
use Julia 1.13.5, CUDA.jl 6.6.0 and one RTX 3080 on rtc, four Julia
threads on CPUs 8, 10, 12 and 14, one GC thread and one thread per
numerical library. Both revision builds used AOC 0.18.9, FilterGraphs
0.12.1 and FilterGraphAlgorithms 0.14.1. The placement project used
Proper 0.4.11 and KernelAbstractions 0.10.9. The instrument project
used PipeWireAORTC 0.10.2 and PipeWireAO_jll 4.0.13+0. Julia 1.10.14
LTS is outside the projects' Julia 1.13 bounds. Check for other CUDA
users before each session and serialize the workloads. CPU load and GPU
clocks varied. These are unpaced software runs on a shared host.

### 6.2a Moving screens

The [6.1 rerun](benchmarks/results/platform/2026-12-24-cuda-qualification/phase61/runs.csv)
reproduced MR-65. Grouped Classic failed at exposure 52 with the same
history digest as the earlier one-stream failure. The prior diagnostic
localized the first difference to the 5 km layer's coarse y origin.
Separate Float32 scaling and subtraction gave 634.9214 pixels where
a fused operation gave 634.92145. The diagnostic substitution restored
the history. A one-count detector change here feeds the next command.

Use the [existing device motion and renderer](src/algorithm_graphs/nodes/atmosphere.jl)
for both ordinary accelerator submissions and capture. Both advance
the native and coarse offsets exactly once on device. The host clock
still advances on submission for ordinary steps and on completion for
capture. Reset restores both states. CPU rendering, epoch selection,
feedback and detector rounding are unchanged. This intentionally
changes some previously streamed accelerator results. Whole capture
remains the numerical reference.

The [moving-screen checks](examples/integrations/multirate/screen_tests.jl)
compare every OPD through the failing step, midpoint sampling with
an off-axis source, integrated displacements, independent CPU rendering
and reset. On [archived 6.1](benchmarks/results/platform/2026-12-24-cuda-qualification/phase61/screen_mismatches.csv)
the isolated single-layer endpoint case differed on step 52 alone
(44,677 pixels, maximum 1.30 × 10⁻¹¹ m). The midpoint case differed on
12 of 17 steps. Both matched exactly on every 6.2 step. The
[single-stream control](benchmarks/results/platform/2026-12-24-cuda-qualification/streams/runs.csv) now requires
the same byte-exact history as capture and grouping. The instrument
benchmark fails on a rejected phase 6.2 trial, including trial zero.
The [profiled executions](benchmarks/results/platform/2026-12-24-cuda-qualification/activity/checks.csv) must also match.

### 6.2b Placement costs

The [qualification driver](examples/integrations/multirate/qualify.jl)
compares complete trajectories. The older isolated branch estimator
remains a diagnostic. It omits setup, reset and waits elsewhere in the loop.
Keep each trial's timings together in the [cost model](examples/integrations/multirate/rate_costs.jl).

```text
Tᵢ(N) = prepareᵢ + freshᵢ + (N − 1) × (resetᵢ + reuseᵢ)
amortized cost = (medianᵢ Tᵢ(N) + search) / N
```

Each run covers 10 ms of model time and 59 rate refreshes at 128 × 128.
Measure all five policies in alternating order. Use the same seed,
check the final feedback state, require identical native science images
and bound CPU science relative error by 8 × 10⁻⁴. Each policy must also
replay exactly after reset. Fence before returning. Save comparisons,
bytes, GC and scheduling diagnostics outside the trajectory timer.
Keep GC enabled and collect between sets of four trials.

In each process measure 40 paired training blocks at seed 17, freeze
the predictions, then test on 100 new blocks at seed 29. Save the
first use of each policy on each seed separately as trial zero.
Repeat with reversed process order (6.1, 6.2, 6.2, 6.1) and invert
the starting policy order. The table pools 200 held-out trials per
cell across the two processes per revision. Values are median / nearest-rank
p95 in **ms per complete trajectory**, excluding setup and reset.

| Policy | 6.1 fresh | 6.2 fresh | 6.1 after reset | 6.2 after reset |
| --- | ---: | ---: | ---: | ---: |
| Serial device | 13.487 / 14.513 | 7.336 / 7.454 | 13.325 / 14.336 | 7.213 / 7.289 |
| Deferred device | 13.049 / 14.107 | 7.125 / 7.225 | 13.018 / 13.939 | 7.010 / 7.077 |
| Field event | 12.487 / 13.466 | 6.357 / 6.499 | 12.404 / 13.343 | 6.230 / 6.303 |
| CPU science | 18.667 / 19.889 | 12.794 / 13.053 | 18.479 / 19.587 | 12.641 / 12.813 |
| CPU science deferred | 18.679 / 19.829 | 12.766 / 13.010 | 18.528 / 19.501 | 12.640 / 12.783 |

Across the [control](benchmarks/results/platform/2026-12-24-cuda-qualification/phase61/placement)
and [candidate](benchmarks/results/platform/2026-12-24-cuda-qualification/phase62/placement) runs,
CPU science error stayed below 1.46 × 10⁻⁷. Peak reported pool use
was 124.1 MiB against an 8 GiB ceiling. Native library allocations can
fall outside this counter. Across the ten policy/process combinations
in 6.2, the largest absolute prediction errors relative to held-out
values were 0.86% for run medians and 4.04% for p95 (rounded up).
Median preparation and reset errors reached 3.02% and 20.23%.
The held-out event medians for preparation and reset were 22.363
and 2.477 ms. Training ranked the event, deferred device and serial
device correctly in all four fresh/reuse comparisons. The two slower
CPU science choices exchanged order twice on held-out inputs. Treat
differences this small as ties. Retain separate setup measurements.

Require a 5% reduction in both median and p95 for the relevant run
(fresh for N = 1, reused otherwise), no fresh p95 regression, a lower
amortized cost and positive lower-quartile paired savings after search.
Compare each alternative with untuned serial execution, then with the
best admitted policy, charging search only once. Prefer the earlier
policy in close comparisons. Quartiles describe observed spread.
They provide no population confidence bound.

The full 6.2 calibration cost 43.03 and 41.01 s, including disposable
first uses, residual compilation, validation, data recording and GC.
Timing starts after driver loading and stops before ranking. Charging
this full amount against a warmed serial control is conservative.
Shared first-use compilation also benefits serial execution. Both
forecasts kept serial for 1, 20, 200 and 2,000 trajectories. Rescoring
with search already paid chose the event for 20, 200 and 2,000
trajectories in both processes. They disagreed for one fresh run.
There is no persistent GPU cache or runtime retuning. The driver
reports a recommendation only.

### 6.2c CUDA execution and latency

[Prepare the field submission and wait callbacks once](examples/integrations/multirate/plant.jl).
The single submitter updates the diagnostic timestamp before launch.
The existing reservation, producer signal, consumer wait, failure
drain and reset still own the execution sequence. Allocation profiles
of ten warmed refreshes showed a 544 B callback and a 32 B allocation
at the pending-step call in the old event path. Both disappeared.
The isolated warmed event and deferred probes went from 1,856 and
1,280 B to 1,392 B each. CUDA argument handling and the tiled kernel
launch still allocate. Across whole fresh trajectories the median
event allocation fell from 162,960 to 140,608 B. Serial and deferred
allocations grew from 128,960 and 104,976 B to 140,192 and 140,384 B.
These trajectory counts include activity outside the refresh probes.

The [earlier profile](benchmarks/results/platform/2026-12-24-event-handoff/cuda/activity/durations.csv)
showed a long serial summation per output. For Float32 sampling from
256 × 256 to 4 × 4 only, on CUDA compute capability 8.6 with 5 MiB L2,
[choose a tile at preparation](ext/AdaptiveOpticsSimCUDAExt.jl).
[Each group](src/wfs/pyramid/stages.jl) loads 4,096 values into 16 KiB
of shared memory using 256 lanes. One lane folds in the original order
so reassociation cannot change detector inputs. Other geometries,
backends and the synchronous operator keep the original implementation.
The [poisoned-output test](examples/integrations/multirate/cuda/binning.jl)
checks a host fold that distinguishes the two possible iteration orders.

Six alternating [device timing pairs](benchmarks/results/platform/2026-12-24-cuda-qualification/binning.csv) of 200 calls per
implementation gave median times of 127.60 µs direct and 13.78 µs tiled.
The [CUPTI durations](benchmarks/results/platform/2026-12-24-cuda-qualification/activity/durations.csv) show 59 calls in the
event trajectory, with median kernel duration falling from 133.825 to
13.344 µs. The [event trace](benchmarks/results/platform/2026-12-24-cuda-qualification/activity/pairs.csv) had 262 intersecting
kernel pairs, particularly binning with the science FFT and intensity
kernels. Two or more streams were active for 498.044 µs of 3,036.348 µs
busy (16.40%). In 6.1 they overlapped for 510.123 µs (5.11%). Most of
the change in percentage came from the shorter total busy time. Serial
and deferred traces still had no concurrent kernels.

Within 6.2 the event reduced fresh median and p95 by **10.8% and
10.0%** relative to deferred submission. Both processes cleared 5%
on both statistics. The larger reductions of 49.1% and 51.7% against
the 6.1 event include the shared optical and motion changes. Fresh
event p99 and maximum were 6.610 and 7.171 ms, compared with 13.622
and 13.874 ms in 6.1. Neither revision recorded any GC time in these
event runs. The largest 6.2 event run-queue delay was 38.42 µs on
the submitting thread. That counter excludes waits inside the device
and driver.

#### Science completion waits

Use a separate process to compare blocking synchronization, yielding
after each unsuccessful poll and yielding after 16 unsuccessful polls.
Both polling paths retain GC safepoints and a final synchronization.
Alternate order across 200 reset runs per policy. Each run checks 59
captured science completions and the numerical reference. The extra
counters and reused plant change the measurement conditions.

The [first diagnostic](benchmarks/results/platform/2026-12-24-cuda-qualification/waits.csv) had a common slow interval.
All policies exceeded 10 ms for trials 1–46 and cooperative polling
also exceeded 10 ms on trial 47. Median latency was 5.79 ms for all
three, with p95 between 29.49 and 29.71 ms. No run recorded GC and
the largest measured run-queue delay was 98.1 µs. The captured waits
accounted for at most 5.25 ms in any single run. Changing that wait alone
cannot explain the slowdown. No concurrent clock or contention log
was available for that interval.

The [repeat](benchmarks/results/platform/2026-12-24-cuda-qualification/repeat/waits.csv)
had no comparable slow interval. Median / p95 were 5.763 / 6.235 ms
cooperative, 5.763 / 6.224 ms bounded and 5.782 / 6.238 ms blocking.
The [one-second samples](benchmarks/results/platform/2026-12-24-cuda-qualification/repeat/wait_monitor.csv)
saw one compute process during the timed blocks. They cannot exclude
shorter disturbances or establish the cause of the earlier cluster.
Bounded polling reduced median yields from 1,368 to 308 at the cost
of increasing polls from 1,427 to 5,509. No wait change cleared the
5% threshold. Retain blocking completion for capture.

### 6.2d Full REVOLT loops

Run both revisions twice on rtc, reversing revision order for the
[second pair](benchmarks/results/platform/2026-12-24-cuda-qualification/repeat). In each process discard trial zero only
from the warm statistics, then prepare a fresh plant for each of
three alternating policy passes. Each history includes all 200
exposures. Include the 1,108 B command upload, detector and diagnostic
pupil downloads (726,016 B Classic, 937,984 B Copper), scheduled
controller, constraint feedback and command application. Verify the
recorded phase 6.1 whole digest including the sign of zero. Neither
instrument has the two-rate science branch. No placement search or
transport runs in these loops.

The [first control](benchmarks/results/platform/2026-12-24-cuda-qualification/phase61/runs.csv) and
[first candidate](benchmarks/results/platform/2026-12-24-cuda-qualification/phase62/runs.csv) include trial-zero setup and
first-use costs. The second pair used new Julia processes with the same
bindings and affinity. Report the median of six warm run medians and
the median of their nearest-rank p95s in **ms per exposure**. Setup
and elapsed loop time are separate six-run medians in **ms per 200
exposures**. No imputation for rejected histories.

| Loop | Policy | 6.1 median / p95 | 6.1 setup / run | 6.2 median / p95 | 6.2 setup / run |
| --- | --- | ---: | ---: | ---: | ---: |
| Classic | Whole | 0.382 / 0.420 | 38.27 / 77.64 | 0.400 / 0.422 | 38.74 / 80.82 |
| Classic | Deferred | 0.382 / 0.424 | 48.09 / 78.20 | 0.400 / 0.421 | 47.14 / 80.83 |
| Classic | Grouped | rejected | — | 0.455 / 0.477 | 43.74 / 92.43 |
| Copper | Whole | 5.070 / 5.101 | 67.52 / 1015.13 | 5.058 / 5.093 | 77.42 / 1013.11 |
| Copper | Deferred | 5.066 / 5.098 | 91.53 / 1014.49 | 5.060 / 5.094 | 99.03 / 1013.30 |
| Copper | Grouped | 5.117 / 5.161 | 84.15 / 1025.08 | 5.103 / 5.152 | 90.78 / 1022.50 |

Classic whole capture slowed from 0.384 / 0.424 to 0.415 / 0.452 ms
in the first pair. The reverse-order comparison was 0.382 / 0.420
versus 0.385 / 0.420 ms. The larger slowdown did not repeat. The
aggregate still favors 6.1 on Classic. The Copper whole p95 difference
also changed sign between pairs. These runs establish no repeatable
end-to-end speedup for either instrument.

Classic whole capture ran first in each process. First setup took
48.23–49.27 s for 6.1 and 47.44–48.61 s for 6.2, including compilation.
First Copper setup followed Classic and took 9.25–9.37 s and
8.99–9.73 s respectively. Warm whole and deferred runs allocated
51,200 B per loop. Grouped Classic allocated 1,226,624 B in 6.2
and grouped Copper rose from 916,224 to 1,156,224 B. No warm run
recorded GC. Peak reported device pool usage reached 1,153 MiB
in the Copper split. All runs stayed within budget.

CUPTI covered exposures 9–20 after eight warm frames, then the runs
finished and verified the digest again. The [kernel intervals](benchmarks/results/platform/2026-12-24-cuda-qualification/activity/activity.csv)
showed zero intersection for both whole captures. Classic overlapped
166.43 µs (9.61% of busy time) with the deferred split and 120.86 µs
(6.05%) grouped. Copper overlapped 171.42 µs (0.29%) and 118.59 µs
(0.20%). The [split Copper tail](benchmarks/results/platform/2026-12-24-cuda-qualification/activity/streams.csv) alone
ran 58.56 ms of kernels over 12 exposures. Its modulation and FFT work
dominates. Copper retains the general binning kernel. The two-rate
tile result does not extrapolate to this sampling.

### Phase 6.2 review

- **MR-68 · correctness, closed.** Both 6.1 grouped Classic attempts
  failed on raw frame 52. All 48 phase 6.2 attempts matched the same
  four-product reference for every exposure. An independent review
  identified padded layered Fresnel as another affected path. Added
  checks of moving OPD, amplitude and replay after reset on both GPUs.
- **MR-69 · cost selection, addressed.** Independent review found that
  a fast reused path could hide a large first-run latency regression.
  Added a separate fresh p95 guard and a counterexample. Recomputed
  the 80 archived forecast rows with the final guard. Every selection,
  verdict, amortized cost and paired quartile was unchanged.
- **MR-70 · latency, scoped.** The cooperative load preserves the
  addition order and benefits the measured geometry. Event callbacks
  retain one submitting task and the same drain obligations. Track
  remaining launch allocations and the shared wait outliers. Keep
  the existing completion policy and the measured tile restriction.
- **MR-71 · gate C remains open.** The event is useful for repeated
  two-rate runs with an established placement. Calibration is expensive,
  CPU science ranking remains uncertain and neither REVOLT alternative
  cleared both 5% thresholds. Keep whole capture for REVOLT and explicit
  placement for the two-rate example. Profile the Copper optical tail
  before investing in further root overlap. A smaller reusable search
  would need separate validation of reset cost and cache validity.
  This work makes no transport, deadline or distributed execution claim.

#### Verification

The implementation commits are `cac2090b` and `a33f80d5`. The CUDA
sources on rtc matched the committed Julia files. The CUDA selector
passed 12,006 checks, including 291 moving-screen checks. The Radeon
680M with AMDGPU.jl 2.13.1 passed the original 11,715 device checks
plus the same 291 screen checks, including a separate rerun for
padded Fresnel. Each GPU passed 1,818 isolated recovery checks with
scalar indexing disabled. The CUDA operator passed 19 checks.
The local CPU passed the atmosphere (397) and Pyramid/Bi-O-edge
(719) selectors, the multi-rate fixture (806), native branches (275)
and final standalone cost tests (15). AMDGPU served as a portability
check only. No broad package or hardware-in-the-loop suite ran.

Recomputed the median, nearest-rank p95 and p99 and maximum for all
96 recorded 200-exposure attempts, including six diagnostic runs comparing capture,
one stream and grouping across both instruments and two rejected 6.1 attempts.
Checked every valid digest against the stored control. An independent
sweep of the nine CUPTI traces reproduced all busy and concurrent
interval unions. Retain [the measured samples and trace summaries](benchmarks/results/platform/2026-12-24-cuda-qualification)
alongside the reproduction commands.

## Phase 6.3 CUDA placement reuse and native modulation

The control is `727378f1` on `codex/phase-6.2` (AOS 0.5.1). The initial
pull found divergent histories. Merge `143d0f5f` on `codex/phase-6.3`
incorporated upstream `1bf6e413` (0.5.2) in
`~/workspaces/codex/AdaptiveOpticsSim.jl`. Two existing untracked
directories for FFT pairs and propagation traffic were left untouched.
Use disposable source copies for measurements. The
[commands](examples/integrations/multirate/README.md#compare-against-phase-62)
keep acquisition, controller, exposure count and sampling unchanged.
Placement selection remains an offline application choice.

### 6.3a Staged two-rate search

For [the native fixture](examples/integrations/multirate/cuda/staged.jl),
set the allowed OPD transfer to zero. This rules out the two CPU science
placements before measurement. Seed 17 trains on the original 128 × 128
grid, 10 ms model interval and 59 refreshes. Run device serial, deferred
join and field event on independent owners. Check their final states,
readouts and complete science images. Alternate order for four resets.
A policy must save 5% on the reset trajectory median to advance. A short
screen can reject a candidate but cannot authorize it.

Keep the control and run 20 paired blocks of fresh preparation, execution,
reset and execution on each survivor. Use the phase 6.2 cost equation,
median and p95 margins, fresh p95 guard and lower-quartile savings after
charging the measured search. Keep costs paired within each block. The
timing window covers preparation of screening owners through compilation
of the scoring path, including validation and result recording. Initial
calibration and the serial check have separate timers. The old 41–43 s
qualification included first uses, five policies and twice the training
blocks. Its total and the new search timer have different boundaries.

On a miss below 2,000 requested trajectories keep serial and skip search.
This conservative cutoff reflects the earlier break-even experiment. It
does not promise a win at 2,000. The actual choice still depends on
measured savings. Use seed 29 for the independent serial product, the
selected trajectory and all 100 reset checks per attempt. This fixture
checks final state and products. The full REVOLT tests below check every
exposure.

#### Placement costs on rtc

The [empty-cache run](benchmarks/results/platform/2026-12-24-cuda-reuse/resident/miss/sessions.csv) at 20,000 expected
trajectories chose the field event. Only serial and event reached
paired training. The median / p95 fresh trajectory fell from
7.188 / 7.233 to 6.209 / 6.254 ms and the reset trajectory from
7.181 / 7.235 to 6.198 / 6.262 ms. The table separates costs through
the first selected trajectory. Total starts after module loading and
source hashing (15–28 ms for the latter), includes calibration and any
new serial check, and ends before measuring the 100 resets. The
trajectory column summarizes those 100 held-out executions, excluding
their resets. No row pools the cold first execution into warm latency.

| Attempt | Horizon | Calibration s | Serial check s | Search s | Total s | Trajectory median / p95 ms |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Cold miss | 20,000 | 11.002 | 17.410 | 2.300 | 30.957 | 5.757 / 5.817 |
| Warm hit | 20,000 | <0.001 | 0 | 0 | 0.009 | 5.761 / 5.817 |
| New process, hit | 20,000 | <0.001 | 0 | 0 | 23.476 | 5.798 / 6.246 |
| Warm hit after restart | 20,000 | <0.001 | 0 | 0 | 0.009 | 5.739 / 5.791 |
| Short serial, first call | 20 | <0.001 | 0 | 0 | 0.316 | 6.636 / 6.687 |
| Changed horizon | 20,001 | <0.001 | 0 | 1.322 | 1.332 | 5.757 / 5.818 |
| Warm process, empty cache | 20,000 | 5.220 | 0.014 | 0.879 | 6.121 | 5.762 / 5.823 |

The [fresh-process hit](benchmarks/results/platform/2026-12-24-cuda-reuse/resident/restart/sessions.csv) skipped both
calibration and serial regeneration. Setup took 18.06 s and the first
execution including compilation took 5.01 s. In-process lookup took
0.19–0.23 ms plus 8–15 µs to read and verify calibration. A
[changed horizon](benchmarks/results/platform/2026-12-24-cuda-reuse/resident/restart-retune/sessions.csv) kept the
scientific products and trained again. The subsecond warm search
target was reached on the last empty-cache sample but missed on the
horizon change. The short run measured a serial trajectory under the
same seed and calibration. All ten attempts and their 1,000 resets
matched the same digest.

### 6.3b Restart and reuse contract

The [decision store](examples/integrations/multirate/decision_cache.jl)
belongs to one application writer in a trusted local directory. Hash
AOS sources and extensions, both active manifests, the fixture code and
configuration once per invocation. Pin REVOLT declarations, controller
parameters and FITS inputs in declared order. Include Julia, CPU affinity,
thread counts, numerical providers, GPU UUID and capability, driver,
runtime, compiler, cuFFT, math mode and the controller installation path.
Hash the candidate set, horizon and device pool limit into the placement
key. Start a new invocation after changing files or process configuration.
This relies on immutable installed dependencies and a fixed controller
installation within a session.

In the two-rate example keep the 4 × 2 reference signal and 1 × 8
reconstructor in a bounded 96-byte file including its checksum. The
serial product digest covers those inputs through its key and has its
own 64-byte record. Changing a placement horizon preserves both. In an
early restart experiment both the event and the independent serial retry
failed the saved digest. The final implementation retains the exact
calibration bytes and uses integer model time in the digest. This
establishes reproducibility for the tested process pair. The early
failure alone does not isolate which input differed. Across the
[pilot and final cold calibrations](benchmarks/results/platform/2026-12-24-cuda-reuse/resident/calibrations.csv)
five reference values differed by up to 8.94 × 10⁻⁸ and the inverse
entries by up to 6.58 × 10⁻¹⁴. The final fresh calibration and the
independent empty-cache regeneration agreed exactly. No claim of
universal bitwise reproducibility across new calibrations follows.

For REVOLT use the separately pinned 6.2 whole-history digest. A timing
record contains the selected strategy, reference digest, median, p95,
peak device pool usage and search time. Check the key, allowed names,
bounds and checksum before use. Read at most 4,097 bytes. No pointers,
Julia objects, live plans or captures cross the process boundary. Each
hit prepares a new plant. A reset reuses a prepared graph, clears the
command and installs a fresh controller with its own scheduled inputs.

An incorrect history, an unavailable callback or excessive pool usage
invalidates an optimized decision and allows one fresh serial retry.
A failed serial control stops the run. A thrown execution error or
failed reset invalidates the decision and propagates the failure.
Publish atomically only after the reset checks. Never continue a
partly executed trajectory. No measurement or search runs in a live
feedback path.

### 6.3c Copper modulation

Phase 6.2 measured little overlap in the independent roots and a long
Pyramid tail. The [layout sweep](benchmarks/results/platform/2026-12-24-cuda-reuse/screen/strategies.csv) tested the
actual 480-sample input, 32 modulation points and 1024 × 1024 grid.
Changing the axis decomposition, packing columns or using the existing
packed callbacks changed the first raw frame at exposure 149 or 151.
The fastest rejected layout took 3.946 ms per exposure. Reducing the
batch limit to 16, 8 or 4 first differed at 149, 151 or 66 respectively.
These remain rejected. The sweep identifies the first observable
difference without assigning a numerical cause.

The [CUDA extension](ext/cuda_pyramid_fft.jl) can now keep the native
two-dimensional cuFFT order and apply the complex mask in the forward
store. A second variant scales the inverse field and writes intensity
in a separate real buffer. The existing ordered point reduction is
unchanged. Keep the mask and callback resources bound to the prepared
sensor. Reject a changed mask or resize and prepare again. Restrict
these private trials to ComplexF32, default math, the measured geometry,
SM 8.6 with 5 MiB L2 and available callbacks. The ordinary FFT policy,
public graph APIs and other devices keep their defaults.

The [instrument search](examples/integrations/multirate/instruments/cuda_reuse.jl)
first validates a whole capture, then screens whole and deferred execution.
A Pyramid plant can also try the native callbacks. Check all 200 exposures
even during screening. Require a 5% median win before training. When a
challenger survives, measure three alternating full-loop blocks, keeping
the simpler incumbent unless both the median of the medians and the
median of the p95s improve by at least 5%. Include screening, preparation,
synchronization, verification, reclamation of trial owners and logging in
search time. Charge the initial whole validation separately in first-use
elapsed time. Prepare a new selected plant and check three resets. Repeat
the lookup, new preparation and three resets in the same process.

### 6.3d Complete REVOLT measurements

Use [the pinned input list](examples/integrations/multirate/instruments/src/loop.jl)
against adaptive-optics-simulations `c9add750`. Both revisions used
Julia 1.13.5, CUDA.jl 6.6.0, FFTW.jl 1.10.0, FilterGraphs 0.12.1,
FilterGraphAlgorithms 0.14.1, PipeWireAORTC 0.10.2 and PipeWireAO_jll
4.0.13+0. The placement project used AOC 0.18.10, KernelAbstractions
0.10.9 and Proper 0.4.11. The projects exclude Julia 1.10.14 LTS.
Use the RTX 3080 on rtc, driver 620.70.10, runtime 13.5 and cuFFT 12.5.
Disable scalar indexing, pin four Julia threads to CPUs 8, 10, 12 and
14, use one GC thread and one thread per numerical library. Check for
other GPU processes and serialize runs. CPU load and GPU clocks vary.
The host was shared. These unpaced software loops use private arrays.
No transport, hardware or real-time deadline was tested.

One exposure includes the command upload, moving atmospheric layers,
mirror, pupil composition, sensor and noisy detector, detector download,
scheduled CPU controller, constraint feedback and snapshot of all four
products including pupil OPD. Each cold process runs one instrument.
First tune Copper then Classic, run the archived Classic then Copper
controls, then restart Classic then Copper. Both controls use whole
capture and the same driver and reset boundaries. Each measured session
does one fresh preparation plus three resets twice. On reset the GPU
plant is reused and the CPU controller is rebuilt. The first pass uses
the 6.2 SHA-256 check over every raw frame, command, feedback vector
and pupil including signed zero. No deliberate collection before a live
lookup or reset. Keep profiling separate.

#### Startup and tuning

[Script measurements](benchmarks/results/platform/2026-12-24-cuda-reuse/verified) in seconds through the first
verified selected run, including imports, input verification, setup,
JIT, tuning and measurement output. This clock starts at script entry
after launching Julia. It stops before the three qualification resets
and publication. Search is a subset of that time. Cold lookup includes
first-call compilation of the device identity and cache code. The warm
lookup is a second decision in the same process using the already
computed source identity. The last column includes a new plant and full
SHA-256 verification on that second decision.

| Instrument | Process | First verified s | Search s | Cold lookup ms | Warm lookup ms | Warm fresh s |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Classic | 6.2 whole | 60.17 | — | — | — | 0.721 |
| Classic | 6.3 miss | 63.93 | 3.10 | 200 | 0.765 | 0.536 |
| Classic | 6.3 restart | 60.39 | 0 | 201 | 0.767 | 0.724 |
| Copper | 6.2 whole | 54.49 | — | — | — | 1.835 |
| Copper | 6.3 miss | 85.13 | 28.86 | 261 | 0.763 | 1.922 |
| Copper | 6.3 restart | 53.96 | 0 | 262 | 0.769 | 2.168 |

Each restart spent about 38 ms computing the source identity once.
The Classic and Copper restart preparations still took 46.29 and
40.17 s respectively. A hit eliminates the search but leaves much
of the cold Julia and device work. Even in the same process a fresh
Copper preparation took 601 ms on the restart versus 107 ms for
the control. That sample lost time overall despite faster frames.
Treat these single startup measurements as observations, not stable
estimates of launch variability.

#### Reusing the prepared plant

Each row summarizes six separate 200-exposure reset runs within the
named process. Report the median of per-run medians, nearest-rank
p95s and p99s in ms per exposure. Maximum is the worst individual
observation across the six runs. Report median reset, loop and
verification times separately in ms per 200 exposures.

| Instrument | Process | Median | p95 | p99 | Max | Reset | Loop | Verify |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Classic | 6.2 whole | 0.3792 | 0.3833 | 0.3893 | 0.613 | 21.3 | 76.1 | 368.5 |
| Classic | 6.3 miss | 0.3797 | 0.3838 | 0.4031 | 0.637 | 21.5 | 76.3 | 369.0 |
| Classic | 6.3 restart | 0.3800 | 0.3840 | 0.3906 | 0.637 | 22.3 | 76.2 | 368.4 |
| Copper | 6.2 whole | 5.0548 | 5.0617 | 5.0658 | 5.253 | 40.0 | 1,011.1 | 716.4 |
| Copper | 6.3 miss | 4.2292 | 4.2357 | 4.2412 | 4.392 | 19.5 | 846.0 | 730.9 |
| Copper | 6.3 restart | 4.2310 | 4.2375 | 4.2458 | 4.430 | 52.3 | 846.4 | 715.5 |

Classic kept whole capture. The [Copper training runs](benchmarks/results/platform/2026-12-24-cuda-reuse/verified/fresh-copper/runs.csv)
measured 5.061 / 5.070 ms for whole, 4.615 / 4.620 ms for mask
and 4.227 / 4.234 ms for both stores. The independent
[restart](benchmarks/results/platform/2026-12-24-cuda-reuse/verified/hit-copper/runs.csv) reduced both median and p95
by 16.3% versus the [6.2 control](benchmarks/results/platform/2026-12-24-cuda-reuse/verified/control-copper/runs.csv).
Using paired sums of reset, execution and verification within each run,
the median fell from 1,767 to 1,614 ms. Classic moved from 466 to
467 ms. All 36 warm loops allocated 51,200 host bytes each during
execution with no measured GC time. The largest reported CUDA pool
peak in these six processes was 1,973 MiB during Copper tuning.
Pool counters exclude some native library storage.

At 165 ms saved per 200 frames, 28.86 s of search alone takes about
176 such loops to recover. This estimate excludes differences in
preparation, verification and publication. Skip offline search for a
one-off job unless the decision will be reused elsewhere.

#### Optical validation and kernel activity

A separate [captured CUDA test](examples/integrations/multirate/cuda/native_mask.jl)
poisoned the photon-rate destination before each of eight moving
exposures. The whole, mask and two-store layouts returned identical
finite rates with nonzero signal. All three finished 200 exposures and
matched the four-product digest again. The test also checked workspace
selection, refusal to resize and the pool ceiling. Keep the [checks](benchmarks/results/platform/2026-12-24-cuda-reuse/activity/checks.csv)
and [CUPTI summaries](benchmarks/results/platform/2026-12-24-cuda-reuse/activity/activity.csv) apart from the latency runs.

CUPTI covered exposures 9–20. Whole capture used 324 kernels and
59.302 ms of device busy time. Mask fusion used 312 kernels and
54.003 ms. Both stores used 312 and 49.431 ms. Each trace used one
stream. The separate mask kernel disappeared and the median ordered
intensity kernel fell from 389 to 201 µs with both stores. This is a
reduction in work along the optical path. It adds no root overlap.
An independent interval sweep reproduced the three busy-time unions
and counted twelve separate mask launches only in the control.

#### Application startup

As in phase 5.8 the application package can precompile with pinned local
inputs. The optional [host workload](examples/integrations/multirate/instruments/src/workload.jl)
compiles the typed preparation call and exercises controller setup and
one scheduled exposure on each instrument. Package generation creates
no CUDA context. The build and first import took 28.44 s on rtc.
On subsequent fresh processes the same saved decisions were hits.
The first verified loop took [41.24 s on Classic](benchmarks/results/platform/2026-12-24-cuda-reuse/verified/app-classic/sessions.csv)
and [39.31 s on Copper](benchmarks/results/platform/2026-12-24-cuda-reuse/verified/app-copper/sessions.csv), down
from 60.39 and 53.96 s with script loading. The two observed savings
together exceeded this build cost. A changed application or environment
may require another build. The cold GPU still needs preparation and
capture. The loaded application alone did little for warm SHA-256 cost.

#### Bounded verification in one process

The first comparison exposed substantial time in SHA-256. The second
pass adds the [optional bounded history](examples/integrations/multirate/instruments/device_history.jl)
to the precompiled application. Give it a separate empty placement
cache and a 192 MiB host retention limit. Each process still hashes the
first complete history against the independent 6.2 digest. Save a deep
copy only on success and within budget. Compare all bytes of the four
products at each exposure, including the sign of zero, before accepting
the saved digest. Oversize histories keep using SHA-256. Retention is
scoped to one invocation and instrument. It never crosses a process
boundary. No timing candidate can alter the reference.

[Classic](benchmarks/results/platform/2026-12-24-cuda-reuse/retained/fresh-classic/runs.csv) retained 96,074,440 B.
[Copper](benchmarks/results/platform/2026-12-24-cuda-reuse/retained/fresh-copper/runs.csv) retained 186,424,040 B.
On the six resets following cold search, median verification fell from
369.0 to 17.6 ms on Classic and from 730.9 to 34.6 ms on Copper.
Search took 2.36 and 19.59 s respectively. Both chose the same
strategies as the hash-only driver. Startup through the first selected
loop including search took 44.00 and 60.46 s. Precompilation and
retention both changed between the two search passes. The difference
in total time cannot be attributed solely to verification.

Fresh-process hits with retention took [41.58 s for Classic](benchmarks/results/platform/2026-12-24-cuda-reuse/retained/hit-classic/sessions.csv)
and [39.52 s for Copper](benchmarks/results/platform/2026-12-24-cuda-reuse/retained/hit-copper/sessions.csv). The second
decision took 0.77 ms each. Including fresh preparation, execution
and verification in that same process took 363 and 1,039 ms respectively.
Reusing the prepared plant cut the median paired sum of reset, execution
and verification to 114 and 901 ms per 200 frames. The six reset loops
per instrument had median / p95 frame times of 0.380 / 0.384 ms and
4.221 / 4.228 ms respectively. Separate verification savings from
frame latency when choosing a memory budget.

### Phase 6.3 review

- **MR-72 · cache publication, closed.** Independent review found that
  the first implementation published before validating resets. The
  writer now waits for every check. Injected failures leave a miss
  unpublished and invalidate a hit. Corruption, oversized records,
  disallowed strategies, changed identity and invalid timings are
  covered by [local tests](examples/integrations/multirate/decision_tests.jl).
- **MR-73 · budget and recovery, closed.** A digest match alone could
  accept a cached choice above the 8 GiB device pool limit. Enforce
  the live limit as well as the stored one, check the fresh serial
  retry, propagate execution errors and recheck after reset. The
  over-budget and changed-output cases were injected in software.
  No measured hardware run required recovery.
- **MR-74 · reference lifetime, closed.** A decision used to carry
  the only copy of the two-rate serial digest. It is now independently
  keyed and checked. Changing horizon retained the calibrated input
  and serial comparison. The optional in-process verifier copies the
  validated history before the measured loop can overwrite it. Tests
  cover a final signed-zero change, an initially wrong history and
  insufficient memory.
- **MR-75 · performance and scope.** Accept native store fusion for
  this opt-in CUDA workload. Whole capture remains the general default.
  Keep the faster but divergent layouts excluded. The cost of preparing
  and validating new owners remains material, especially for one-off
  runs. The search is offline and tied to a specific machine and inputs.
  A hit proves neither continued optimality under load nor a deadline.
  Requalify after changes to the installed environment or workload.
  No time limit forces periodic retuning.
- **MR-76 · gate C remains open.** The event advantage repeated within
  this device-resident fixture. A zero OPD cut budget excludes CPU
  science. The full REVOLT loops lack the independent science branch
  and validate a different choice. These results do not establish a
  general heterogeneous placement model, automatic migration or MPI
  transport. Keep AMDGPU as a portability check.

#### Verification

Implementation `0642c77d` passed the following focused checks on
Julia 1.13.5. CPU multi-rate passed 845 checks including tuning and
decision recovery. The CPU reference and replay selector passed 122,
including the final-exposure rejection and retained-reference tests.
The RTX 3080 and the local Radeon 680M (AMDGPU.jl 2.13.1) each passed
12,006 device and 1,818 isolated recovery checks with scalar indexing
disabled. The native CUDA callback and trace selector passed 54.
No full package, distributed or hardware-in-the-loop suite ran.

The [archived samples](benchmarks/results/platform/2026-12-24-cuda-reuse) include the matched driver with SHA-256,
the precompiled process pair, the subsequent bounded-verifier experiment,
two-rate qualification, rejected layouts and trace summaries.
[Process measurements](benchmarks/results/platform/2026-12-24-cuda-reuse/processes.csv) include Julia launch,
both attempts, all validation resets, record publication and exit.
The first instrument pass preceded the optional bounded-verifier
addition. The final retained pass exercised that addition on both
instruments with an empty cache and then on fresh-process hits.
Recomputed medians, nearest-rank p95 and p99, maxima and selection
from the recorded rows. All 130 measured full-loop attempts (26,000
exposures) agreed with the pinned 6.2 references, without retries.
Rejected exploratory layouts are separate. Recomputed all three
two-rate rankings from their paired costs and measured search times.

## Phase 6.4 CUDA startup and heterogeneous placement

Start from `8448148e` (phase 6.3, AOS 0.5.2) on `codex/phase-6.3`.
The initial pull found divergent histories. Merge `89a9f96b` on
`codex/phase-6.4` integrated upstream `240250bb` (AOS 0.6.0) in
`~/workspaces/codex/AdaptiveOpticsSim.jl`. The pre-existing untracked
FFT pair and propagation traffic directories were unchanged. Update the
multirate CUDA example's AOS bound to match the new release. The control
and candidate share the same controller and optical inputs. The release
change is part of the comparison.

Keep AOS selection opt-in and outside the frame path. One task owns a
simulation and the controller. Do not overlap consecutive feedback
exposures. The ordinary graph executor, capture defaults, CPU library
thread controls and graph schema remain unchanged. Evaluate the CUDA
work on rtc. AMDGPU covers portability of the explicit placements.

### 6.4a Startup and session lifetime

Time a fresh process from script entry through its first verified
200-exposure loop. Track imports, input and source checks, setup, the
first execution, verification, and the separate one-time build. A
second lookup and new plant in the same process measure warm preparation.
Three full resets after each lookup measure prepared reuse. Keep all
outliers and record complete process wall time separately. Separate
Julia package installation and compilation during project construction
from a fresh process with an existing package cache.

The optional REVOLTReplay workload now exercises controller reset,
history hashing and bounded byte comparison in addition to controller
construction and the typed preparation call. No GPU state is created
during the workload. Use [the startup driver](examples/integrations/multirate/cuda/startup.jl)
to collect a fresh compilation trace and setup timing. Copper is first
in this diagnostic. Classic shares the initialized context in the same
process. The main benchmark always starts each instrument independently.
The isolated plan pair, NVRTC mask compilation and linked callback pair
are probes. The linked pair itself compiles callbacks, so the durations
overlap in scope and should never be added to the preparation time.

A [prepared session](examples/integrations/multirate/instruments/device_session.jl)
retains one captured plant and host controller. Reset the plant, clear
the command, reset FilterGraphs, zero input and feedback storage and
prepare fresh scheduling state. Preserve calibration and immutable
configuration. Refuse concurrent use, recursion and cross-task access.
On failure retire the session, invalidate any affected placement and
propagate the error. Explicit close releases the owner reference. The
application controls the CUDA context lifetime.

### 6.4b Progressive qualification

On rtc phase 6.3 saved about 165 ms per 200 Copper frames during
execution for a 19.59 s search. Use 120 loops as a conservative prior
for deciding whether to start an offline campaign in this example.
An unspecified horizon means one loop. An already paid optimization
can serve a shorter campaign. Keep decisions to stay on whole capture
keyed by horizon so that a short campaign cannot suppress a later
search. Discard any changed or damaged record under the 6.3 rules.

1. Establish a complete independent whole-capture history against the
   pinned digest. Include that initial run in elapsed time. Begin the
   search timer before constructing disposable competitors.
2. Measure the first 32 exposures per option. Compare all products
   against the saved history. Exclude the first eight launches from
   the ranking. Advance candidates whose median matches or improves
   on whole capture. Compare the next 32 exposures and keep candidates
   at least 5% faster than the corresponding whole median.
3. In increasing order of estimated latency, reset and qualify a
   finalist on two complete 200-frame runs against two complete
   control runs. A late failure cannot eliminate another candidate.
   Require exact histories and 5% lower median and p95 in both pairs.
   Require each paired saving in reset, execution and verification
   to cover the accumulated search cost divided by campaign length.
4. Prepare the selected plant independently. Validate the full run
   and all three resets before publishing. The second lookup, fresh
   plant and three additional resets check reuse. Short prefixes
   never authorize execution.

The only search storage is private to the invocation. Record the
aggregate high-water mark across co-resident candidates and preserve
the 8 GiB pool limit. The optional host verifier caps its additional
copy at 192 MiB. Each measured owner also carries a full writable
history. The verifier's limit does not bound the entire process.

### 6.4c Native modulation input

For the existing opt-in 480-pixel pupil, 32-point, 1024² ComplexF32
qualification path, retain the native 2-D cuFFT plans and inverse
intensity store. Add a forward load callback that reads a compact
480 × 480 × 32 complex pupil and returns zeros outside the centered
support. Materialize the sampled field with the existing Julia tilt,
incident-field and centering operations. Keep point order, transform
direction, normalization and accumulation unchanged. The callback
synthesizes padding only. The compact input adds 56.25 MiB of private
device storage. The original 256 MiB stack remains the FFT destination.
This trades capacity for reduced input traffic.

Keep the pinned input in the same owner as the plan. Check the exact
device target, reject a resize and build a new owner for another grid.
Use the existing default math, GPU family, compiler, transform and
workspace checks. An unavailable layout is ineligible. Execution
failures propagate. No entry in the general FFT tuner or change to the
ordinary optical policy follows from this trial.

Use [the separate optical probe](examples/integrations/multirate/cuda/endpoints.jl)
to poison the rate map before each of eight exposures and compare
continuous rates with whole capture before detector sampling. Then
finish the same evolving trajectory. Compare all 200 raw frames,
commands, feedback and pupil OPD maps bit for bit with the pinned
history. Keep cuFFTDx optional and diagnostic. Use a different process
for activity tracing, with the profiler disabled for selection.

### 6.4d Test of gate C

[Placement qualification](examples/integrations/multirate/placement_gate.jl)
keeps the atmosphere, composition, Pyramid, command updates and
readout on their original owners. The only legal cut is the frozen
pupil OPD after composition. Enumerate sequential and overlapping
device science, the native field event where supported, and sequential
and overlapping CPU science. The latter two require one complete
Float32 pupil transfer per activation. Test the exact per-transfer
budget and one byte less. These two admission decisions share observations
for the common alternatives. A tight budget excludes the host before
ranking. It does not trigger a second benchmark of the same device plans.

Each training block measures synchronized wall time for a complete
10 ms model interval, including staging, waits, overlap and readout.
Measure reset separately. Use 64² and 128² grids with native and
Proper science. The smaller grid closes the science camera at 5 and
10 ms, the larger at 10 ms. The 19 effective commands add a refresh
only where the source did not already refresh at that time. On seed
17, source periods of 250,000 and 125,000 ns give 59 and 99 refreshes.
Freeze the following estimate independently for each mode, grid and
science prescription before running seed 29 at 166,667 ns (79 refreshes).

```text
T̂ₚ(N) = Tₚ(59) + (N − 59) × [Tₚ(99) − Tₚ(59)] / 40
```

Use p = 50 and 95 separately. Do not extrapolate. The peak estimate
is the greater observed training pool peak. This is an empirical model
of the complete placement. Isolated cut timing would count the same
transfer twice if added here. Require the whole co-resident experiment
to fit within 8 GiB each of device pool usage and host process peak RSS.
The pool counter excludes some driver and library allocations.

Discard trial zero for timing only and alternate the order on every
reset. Check the held-out command demand, applied command, timestamps,
statistics and WFS readout at every event against sequential device
execution. Compare each science exposure within relative L₂ error
8 × 10⁻⁴, require exact final device products and exact repeatability
within each placement. A different history or a memory violation stops
the experiment.

Choose the lowest predicted median among admissible modes that improve
both median and p95 by at least 5% over sequential device execution.
Otherwise keep that control. Require all the following on held-out data.

- Median regret relative to the fastest legal alternative ≤5%.
- Absolute relative prediction errors ≤10% for median and ≤15% for
  p95 on every legal alternative.
- No reversed pair on either metric where the observed faster mode
  took less than 95% of the slower mode's time.
- Every promoted choice still improves both metrics by at least 5%.

The [scoring functions](examples/integrations/multirate/placement_costs.jl)
report the per-case decision and per-alternative errors separately.
A case passes only if all its rows pass. Success here would qualify
interpolation within these measured branches. A REVOLT controller
trajectory alone cannot qualify the independent science cut.

### Platform and protocol

Follow the [reproduction instructions](examples/integrations/multirate/README.md#compare-against-phase-63)
with pinned `adaptive-optics-simulations` revision `c9add750`. On rtc
the GPU was a GeForce RTX 3080 (10 GiB, sm_86), driver 620.70.10,
CUDA.jl 6.6.0, runtime 13.5 and cuFFT 12.5. Use Julia 1.13.5, four
Julia threads on CPUs 8,10,12,14, one GC thread and one FFTW, BLAS
and OpenMP thread. Both instrument trees resolved AOC 0.18.10,
FilterGraphs 0.12.1, FilterGraphAlgorithms 0.14.1, PipeWireAORTC
0.10.3, PipeWireAO_jll 4.0.13+0, FFTW 1.10, Proper 0.4.11 and
KernelAbstractions 0.10.9 where applicable. The resolved manifest
differences were AOS, its removed extensions and project hashes.
Local placement checks used a Radeon 680M, AMDGPU.jl 2.13.1,
AOC 0.18.9 and KernelAbstractions 0.10.10 with CPUs 2,4,6,8.
Julia LTS 1.10.14 falls outside the integration projects' compatibility.

Check the compute process list twice before using CUDA. Another
workload was present initially, so the runs waited. Sample the process
list every two seconds during the main comparisons. This cannot exclude
brief interference or shared CPU load. Keep compilation, trace collection
and application timings in separate processes. The complete REVOLT loops
exercise private software controllers and 200 simulated 2 ms exposures.
Each frame includes its command transfer, evolving atmosphere and mirror,
pupil, sensor, seeded detector, download, scheduled controller, constraint
feedback and four history products. No transport or hardware is involved.
The 2 ms model period is independent of the wall times below.

### Optical and startup diagnostics

The [first load callback](benchmarks/results/platform/2026-12-25-cuda-placement/exploratory/native.csv)
computed tilt, incident field and centering inside NVRTC. Relative rate
error reached 6.86 × 10⁻⁸ and raw detector frame 50 changed. Its
3.633 ms median is ineligible. Moving the physical product back into
Julia and retaining only padding in the callback restored exact rate
maps and the complete history. This isolates a numerical difference
in the combined implementation. It does not identify the rounding of
any one instruction.

[The separate optical sweep](benchmarks/results/platform/2026-12-25-cuda-placement/compact/native.csv)
omits the eight poisoned frames from timing. All four full histories
matched. MathDx 0.1.2 used a confirmed Dx workspace, retained the noisy
detector history and changed the continuous rate. Keep it diagnostic.

| CUDA strategy | Median ms | p95 ms | Maximum sampled relative rate error |
| --- | ---: | ---: | ---: |
| Whole | 5.051 | 5.073 | 0 |
| Mask and intensity stores | 4.227 | 4.249 | 0 |
| Compact pupil and both stores | 3.670 | 3.698 | 0 |
| Optional cuFFTDx single | 3.246 | 3.285 | 7.53 × 10⁻⁸ |

A [separate CUPTI pass](benchmarks/results/platform/2026-12-25-cuda-placement/activity/activity.csv)
covered frames 9–20. Device busy time per frame decreased from 4.945 ms
for whole capture to 4.120 ms for intensity and 3.566 ms for compact
input. Intensity and compact input each launched 312 kernels on one
stream with no kernel overlap. The [modulation kernel median](benchmarks/results/platform/2026-12-25-cuda-placement/activity/durations.csv)
fell from 423.7 to 133.6 µs. This accounts for part of the saving.
The [pool peak](benchmarks/results/platform/2026-12-25-cuda-placement/trace/checks.csv) increased from
742,891,252 B to 801,873,660 B in the isolated comparison, consistent
with the extra 56.25 MiB buffer. The remaining savings include a
different cuFFT load path. This profile does not measure DRAM traffic.

In the [instrumented setup](benchmarks/results/platform/2026-12-25-cuda-placement/startup/startup.csv), CUDA import
took 1.929 s and first context synchronization 0.100 s. Copper setup
took 22.525 s, of which Julia attributed 21.180 s to compilation.
The second setup took 154 ms. With that process already running,
Classic took 7.598 s, including 7.032 s compilation. The
[trace summary](benchmarks/results/platform/2026-12-25-cuda-placement/startup/compile.csv) groups 1,247 statements by
first matching category. Treat the categories as diagnostics.
Their durations can overlap with reported setup times. The [plan probe](benchmarks/results/platform/2026-12-25-cuda-placement/startup/fft.csv)
took about 8 ms to compile the mask IR and 55 ms for both linked plans.
Faster plan creation alone cannot account for seconds of startup.

The first PackageCompiler 2.4.7 trial embedded both REVOLTReplay and
CUDA. It built a 1,304,814,328 B image in 490.41 s but Julia rejected
it before script entry. The shared object required the device-only
`cudaGraphSetConditional` symbol. Reject that build. The revised
builder embeds only the host application, excludes device-specific
trace lines and verifies that a clean process can import the application.
CUDA and the device extensions load at runtime.

### Gate C review

**Pass within the tested CUDA envelope.** Both fresh processes made
the same eight choices and passed all 28 allowed mode comparisons.
Each process ran 40 paired repeats per mode and period after trial
zero, or 2,214 trajectories including warmups. The held-out cadence
and seed were excluded from fitting. Independent recomputation from
[the first samples](benchmarks/results/platform/2026-12-25-cuda-placement/gate/samples.csv) and
[repeat samples](benchmarks/results/platform/2026-12-25-cuda-placement/repeat/samples.csv) reproduced all legal modes,
predictions, quantiles, orders and decisions. The first process saw
a transient CUDA PID during Julia package loading, before the output
directory existed. The [second process](benchmarks/results/platform/2026-12-25-cuda-placement/repeat/checks.csv) used
the final extension and had no competing PID at the sampling interval.

The table uses the repeat's measured median / p95 in ms for the entire
model interval. Each tight budget is one byte below the exact fit.
`Event` hands off the field on the device. `CPU` uses sequential CPU
science after transferring the complete OPD. `Device` denotes
sequential device science.

| Grid | Science | Device control | Tight choice | Exact cut B | Exact-fit choice | Exact-fit median / p95 |
| --- | --- | ---: | --- | ---: | --- | ---: |
| 64² | Native | 9.900 / 9.973 | Event | 16,384 | Event | 8.683 / 8.779 |
| 64² | Proper | 12.363 / 12.439 | Device | 16,384 | CPU | 10.601 / 10.669 |
| 128² | Native | 9.635 / 9.763 | Event | 65,536 | Event | 8.299 / 8.378 |
| 128² | Proper | 11.988 / 12.616 | Device | 65,536 | Device | 11.988 / 12.616 |

The 64² Proper choice saves 14.26% median and 14.23% p95, including
1,294,336 B of staging over 79 refreshes. For 128² Proper the same
cut moves 5,177,344 B and sequential CPU science takes 18.367 ms.
Device overlap's 11.634 ms is within the 5% margin, so the model keeps
sequential execution. Likewise, a tight budget at 64² Proper excludes
the useful CPU option. Both native event choices and the CPU promotion
beat the control on both metrics in each process.

| Evidence | Worst median regret | Maximum median error | Maximum p95 error | Material reversals |
| --- | ---: | ---: | ---: | ---: |
| [First CUDA run](benchmarks/results/platform/2026-12-25-cuda-placement/gate/checks.csv) | 3.31% | 3.46% | 5.34% | 0 |
| [Repeat CUDA run](benchmarks/results/platform/2026-12-25-cuda-placement/repeat/checks.csv) | 3.10% | 3.74% | 3.39% | 0 |
| [AMDGPU portability](benchmarks/results/platform/2026-12-25-cuda-placement/amdgpu/checks.csv) | 5.26% | 5.74% | 4.06% | 0 |

Commands and detector readouts agreed at every checked event. Maximum
relative science error was 2.18 × 10⁻⁷ on CUDA and 1.07 × 10⁻⁷ on
AMDGPU. CUDA peaked at 555 MiB of device pool and 2.60 GiB process
RSS or less. Held-out trajectory allocations ranged from 164,896
to 461,456 B, without measured GC time in the trajectory. Reset
medians were 1.82 ms and maxima reached 22.45 ms across the two
processes. Neither reset nor initial setup belongs to the ranking
of a running simulation. No deadline claim follows.

The portability run used 20 repeats. All product checks passed within
540 MiB of device pool and 7.32 GiB process RSS. One case exceeded the
regret bound. At 64² Proper with an exact cut the model kept the
device, losing 5.26% against measured host overlap. No AMDGPU
performance qualification follows.

This closes the design's explicit placement test for the measured
CUDA host, two grids, two prescriptions, pinned branch state, two cut
budgets and interpolated cadence. Training requires complete trajectories
on each eligible alternative. There is no claim of extrapolation to an
unmeasured graph, different transfer topology or accelerator. Preserve
explicit opt-in selection. The two REVOLT plants have no independent
science branch, so their latency cannot substitute for this test.
Hardware-in-the-loop deadlines, dynamic migration, multiple GPUs and
MPI transport remain separate work.

### Complete REVOLT comparison

Use [phase 6.3](benchmarks/results/platform/2026-12-25-cuda-placement/phase63) and [phase 6.4](benchmarks/results/platform/2026-12-25-cuda-placement/phase64)
with the host workload enabled, a private 192 MiB reference allowance,
one local cache per revision and 1,000 expected loops. The expectation
prices tuning. No extrapolated frames enter the results. The first
lookup uses an empty cache. A new Julia process uses the saved choice.
Attempt two in each process repeats lookup, builds a new plant and
runs a full verification. Each attempt also resets its own plant three
times. The following table uses the second lookup from the restart
process. Lookup is a subset of the time through its verified loop.

| Loop | Phase | First tuned loop s | Search within first loop s | Restart with hit s | Warm lookup ms | Warm new plant through check ms |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Classic | 6.3 | 47.058 | 2.529 | 44.069 | 0.810 | 350.1 |
| Classic | 6.4 | 44.430 | 3.403 | 40.752 | 0.761 | 375.6 |
| Copper | 6.3 | 60.316 | 19.710 | 41.509 | 0.800 | 1,041.6 |
| Copper | 6.4 | 56.786 | 16.241 | 39.020 | 0.781 | 1,456.7 |

First loop and restart begin at script entry and end after the first
selected run verifies. They include imports, source and input checks,
compilation and any search. Initial publication waits for all three
successful resets. [Process wall time](benchmarks/results/platform/2026-12-25-cuda-placement/wall.csv)
also includes Julia launch, both attempts, all six resets, shutdown
and up to about two seconds of monitoring delay. A first 6.3 Copper
launch included package compilation and another GPU PID before the
measurements. It took 187.73 s to first loop. Repeat with an empty
placement cache after precompilation for the reported 60.316 s.
A 6.4 staging pass inadvertently replaced the local preference. Keep
[those runs](benchmarks/results/platform/2026-12-25-cuda-placement/without-workload) separate. They took 59.86 s Classic
and 53.75 s Copper on cached restarts. The reported comparison verifies
the workload root before measuring the candidate.

For each row below use six complete resets in the restart process.
Report the median of the six per-loop quantiles and the largest
individual latency. Reset, execution and verification are separate
medians. Total is the median of their paired sums. This excludes
lookup and rebuilding a plant. Each execution allocated 51,200 host
bytes and showed no GC time in the measured frame loop.

| Loop | Phase | Frame median / p95 / p99 ms | Worst ms | Reset ms | Run ms | Verify ms | Total ms |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Classic | 6.3 | 0.3849 / 0.3965 / 0.4138 | 0.7074 | 22.63 | 77.43 | 17.91 | 117.97 |
| Classic | 6.4 | 0.3818 / 0.3853 / 0.3962 | 0.5577 | 2.26 | 76.49 | 17.66 | 96.39 |
| Copper | 6.3 | 4.2343 / 4.2837 / 4.3740 | 4.4654 | 20.89 | 849.22 | 34.60 | 904.48 |
| Copper | 6.4 | 3.6683 / 3.6743 / 3.6930 | 3.8968 | 1.92 | 733.76 | 34.51 | 770.09 |

Classic retained whole capture. Its main benefit is controller reuse.
Copper moved from intensity stores to compact pupil loading, reducing
frame median by 13.4% and p95 by 14.2%. Including reset and verification,
prepared loop time fell by 18.3% on Classic and 14.9% on Copper. Creating a new
plant within the same process took longer in
both restart samples. Copper preparation went from 160 to 687 ms in
these attempts, with substantial variation between processes. Reuse
the prepared plant when possible. These are single process starts per
condition. The cold differences do not establish a latency distribution.

#### Search costs

The [Classic prefixes](benchmarks/results/platform/2026-12-25-cuda-placement/phase64/fresh-classic/prefix.csv)
took 51 ms in total. Preparing the control and the
overlap candidate took 1.415 s. The remaining 1.937 s includes Julia compilation,
validation, scoring and reporting outside those timers. The second
overlap median missed the margin, so no paired training was needed.
The search was 0.874 s slower than 6.3 despite executing fewer frames.

The [Copper screen](benchmarks/results/platform/2026-12-25-cuda-placement/phase64/fresh-copper/prefix.csv)
rejected the split after 32 frames. For the second block, whole capture
took 5.052 ms median, mask 4.616 ms, intensity 4.231 ms and compact
input 3.667 ms. The first finalist qualified in both orderings.
Preparation cost 3.838 s and prefix execution 1.289 s.
[Four full training loops](benchmarks/results/platform/2026-12-25-cuda-placement/phase64/fresh-copper/runs.csv)
including reset and verification cost 3.795 s. The remaining 7.319 s
is outside these timers. The search cost decreased 17.6% from 6.3.
Measured savings against whole capture paid for the 16.241 s search in
70 and 59 complete loop equivalents respectively. That break-even
calculation excludes any difference in initial Julia startup and
rebuilding a selected owner.

A [single requested Copper loop](benchmarks/results/platform/2026-12-25-cuda-placement/short/short-copper/sessions.csv)
with an empty cache reached its first verified whole capture in
39.448 s and spent zero time searching on either attempt. A paid
decision can bypass that cutoff. The full search retained multiple
owners. Maximum observed pool usage across the matched Copper runs
grew from 1,973 to 4,352 MiB, within the 8 GiB cap. The verifier
retained 96,074,440 B for Classic and 186,424,040 B for Copper per
process. Whole-process host memory for REVOLT was not measured.

#### Host image economics

The [host-only build](benchmarks/results/platform/2026-12-25-cuda-placement/startup/build.csv) used 865 trace
statements, took 279.36 s inside `create_sysimage` and produced
1,014,052,304 B. Build script wall time including a launch test was
288.65 s. An additional 105.39 s was required for the first import
of the application and CUDA and a device check with this image.
Include both when pricing image reuse. The trace came from the
intensity diagnostic before revising the optional load kernel. The
host image excludes that extension and loaded the final CUDA code
at runtime. No plans, captures, references or device handles survive
a process boundary.

| Restart | Verified first loop s | Warm lookup ms | Warm new plant through check ms | Reset loop total ms | Frame median / p95 ms |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Classic image](benchmarks/results/platform/2026-12-25-cuda-placement/phase64/image-classic/sessions.csv) | 22.978 | 0.777 | 298.4 | 105.57 | 0.4247 / 0.4304 |
| [Copper image](benchmarks/results/platform/2026-12-25-cuda-placement/phase64/image-copper/sessions.csv) | 20.573 | 0.775 | 1,439.2 | 775.05 | 3.6806 / 3.6912 |

Both fresh processes hit the ordinary 6.4 cache, verified the original
digest and executed six resets. The image saved 17.77 and 18.45 s
to first verified loop. At those savings, the additional 394.04 s
would require about 23 Classic or 22 Copper starts to recover. This
estimate excludes generating the trace, installing the tools, the
failed combined build and any extra warm execution time. It applies
only to an existing cache. No tuning was performed with the image.
Both starts met the 25 s goal. Neither met the 15 s stretch goal.
Classic's warm median in this sample was 11% higher than the ordinary
restart. Keep the image optional for repeated launches on the same
host. Retaining a prepared session avoids this startup entirely.

#### Retuning and remaining costs

As a separate diagnostic, force two complete searches with distinct
empty caches per instrument in one ordinary Julia process. Use Copper
first. The [first Copper search](benchmarks/results/platform/2026-12-25-cuda-placement/retune/first-copper/sessions.csv)
took 16.462 s and the [second](benchmarks/results/platform/2026-12-25-cuda-placement/retune/second-copper/sessions.csv)
took 8.086 s. Classic followed, taking
[2.624 s](benchmarks/results/platform/2026-12-25-cuda-placement/retune/first-classic/sessions.csv) and
[1.355 s](benchmarks/results/platform/2026-12-25-cuda-placement/retune/second-classic/sessions.csv). Read `search_ns`
for each experiment. The script-entry timestamps accumulate across
all four invocations. The second screens reported zero Julia
compilation during candidate preparation. The saved time includes
first use and changes in setup and runtime behavior. It does not
attribute all the difference to compilation. One diagnostic Copper
reset reported 51,488 host bytes, 288 B above the other resets,
without GC or an output change. The source of this difference is
unresolved. No allocation-free claim applies to this driver.

Both searches missed the 8 s Copper and 1 s Classic targets even when
warm. Preserve the two complete pairs and full product checks.
Before pruning another option, measure prefix comparison, preparation
and time outside the inner timers independently. An already paid
record skipped the entire search. For repeated work prefer keeping
the verified controller and plant alive. Copper met the 4.0 ms median,
4.1 ms p95 and 3.7 ms stretch median targets on the retained owner.

For the original two-rate native resident fixture, repeat the 6.3
protocol with the 6.4 application sources. An [empty cache](benchmarks/results/platform/2026-12-25-cuda-placement/resident/fresh/sessions.csv)
at 20,000 expected trajectories took 11.169 s for calibration,
17.148 s for a serial reference and 2.248 s for search. A [changed
horizon](benchmarks/results/platform/2026-12-25-cuda-placement/resident/warm/sessions.csv) of 20,001 reused the two
scientific products and forced a new search in 0.842 s, meeting the
1 s warm target. Both selected the event. The 100 held-out resets
after the changed-horizon search had 5.758 / 5.813 ms median / p95
execution. This separate decision procedure is unchanged. The timing
is a regression check, independent of the gate C training matrix.

### Review and validation

Implementation `fe09b949` leaves the public API and normal execution
policies unchanged. The [integration commands](examples/integrations/multirate/README.md#compare-against-phase-63)
and [raw records](benchmarks/results/platform/2026-12-25-cuda-placement) cover the measured envelope. Review against
the design led to these decisions.

- **MR-77 · Late mismatches, resolved.** A winner chosen from a prefix
  could suppress a slower, accurate challenger. Rank the survivors,
  require two complete pairs and continue after rejection. A [test double](examples/integrations/multirate/campaign_tests.jl)
  changes the second full run of the fastest option and checks the
  exact call sequence and retained peak. The real divergent NVRTC
  load was removed. A matching noisy history alone did not qualify
  cuFFTDx for this comparison.
- **MR-78 · Reuse across campaigns, resolved.** Key an uneconomic
  whole-capture decision by expected count. Keep a paid optimization
  reusable at shorter horizons. Preserve the source, environment,
  geometry, reference and device checks. No timing choice can publish
  before independent selection and three validated resets. A short
  miss publishes nothing. The session checks task identity, recursion,
  failure retirement and idempotent close.
- **MR-79 · Resource limits, resolved for the fixture.** Multiple
  candidate owners stay live for screening and training. Stop adding
  candidates when less than 2 GiB of device pool headroom remains.
  Record the maximum across prefix and full trials. Check each live
  selection and reset. The reserve derives from these prior workloads.
  It cannot guarantee that another graph will fit before allocation.
  Calibration, tied state and the complete per-activation OPD cut remain
  explicit. The verifier budget limits only its private copy.
- **MR-80 · Gate C, closed for this CUDA fixture.** Regret alone can
  hide an inverted pair or a p95 regression. Independently require
  correct order outside the tie margin and both promotion benefits.
  Include insufficient and exact cut budgets and multiple science
  closes. Negative tests inject a tail regression, a ranking reversal
  and memory exclusion. The AMDGPU result is portability evidence.
- **MR-81 · Lifecycle and timing.** Separate the diagnostic's first
  Copper setup from Classic in the same process. Compare the two
  instruments independently for cold restarts. Preserve all measured
  tails. A cold lookup still has Julia compilation and CUDA preparation
  costs. Reusing a prepared plant is the reliable improvement here.
  Keep whole capture available and apply the campaign tuning threshold
  only to this opt-in application.

Focused validation used `julia --startup-file=no --threads=4,0 --gcthreads=1`
with the indicated integration projects. The CPU `runtests.jl` passed
880 checks. The instruments `test_reference_cache.jl` with the fixture
root passed 122, including the final exposure and retry. Both CUDA
and AMDGPU passed 12,006 device tests and 1,818 isolated recovery
checks each, with scalar indexing disabled. The CUDA `native_mask.jl`
selector passed 75, including poisoned rates, history hashes,
workspace resize rejection and budgets. No exhaustive package suite,
distributed, transport or hardware-in-the-loop validation ran.

Recomputed per-loop quantiles from every archived `frames.csv` and
checked 200 strictly ordered samples per run. All 193 full instrument
histories (38,600 exposures) in the control, matched, image, short,
workload-disabled and retuning campaigns passed their fixed reference.
There were no retries. The exploratory optical probes and partial
screens are separate. Independently checked prefix ranking, paired
savings, the two resident forecasts, all stored placement predictions
and both accelerator matrices. Retain compact CSV results. Rebuild
process-local artifacts from the commands above.

## Phase 6.5 CUDA campaigns and placement holdouts

### Scope and acceptance

The main worktree at `~/workspaces/codex/AdaptiveOpticsSim.jl` started at
`dd58ff85` on `codex/phase-6.4`. Two unrelated untracked results trees
(`2026-12-14-fft-pairs` and `2026-12-17-propagation-traffic`) stayed
untouched. On `codex/phase-6.5` the pull integrated upstream `7825a431`
in `5b450809`. This compares that application on AOS 0.6.1 with the
original phase 6.4 application on AOS 0.6.0. The upstream detector
changes are included. Neither the core scheduler nor its defaults
change here.

Test whether shorter searches preserve the full command and optical
histories of both REVOLT loops. Aim for a first verified cached result
in less than 15 s, first searches under 1 s Classic and 8 s Copper,
repeat searches in a warm process under 0.5 s and 5 s respectively,
and repeat lookups below 1 ms. Check warmed median and p95 alongside
startup. Keep AMDGPU as the portability target.

### 6.5a Application lifetime

[REVOLTReplay](examples/integrations/multirate/instruments/src/device.jl)
owns the typed device preparation, replay and reset methods in package
mode. The optional workload can compile the whole-capture entry with a
concrete target and no live device state. The script path includes the
same implementation. The context, streams, graph captures, FFT handles
and mutable scientific state live only in the running process.

Use an opt-in native host image with a local single-writer cache.
[The builder](examples/integrations/multirate/instruments/build_image.jl)
checks the Julia build, machine, CPU and flags, compiler, trace, local
package sources, project metadata, manifests and local preferences
before reuse. Verify image bytes on a hit. Refuse a stale or incomplete
destination. These checks assume trusted, immutable installed packages,
fixture bytes and load path. They do not track arbitrary external path
dependencies or inherited preferences. No CUDA device code is linked
into this image.

Three different reuse paths have different costs.

- A fresh process validates the input files, computes the application
  identity and reads the placement record. Build and validate live
  objects again.
- A second lookup within that invocation rechecks the device, profile
  and strategy, prepares a new owner and checks the full replay.
  Source hashing and reading the pinned input files happen once.
- [A prepared session](examples/integrations/multirate/instruments/device_session.jl)
  accepts groups of complete reset and replay operations in the
  submitting task. It retains the verified owner and reference.
  No lookup, graph selection, source scan or fresh application build
  occurs between those resets. Verify the products on every replay,
  retire on failure and close when done.

### 6.5b Campaign costs

[Screen one challenger at a time](examples/integrations/multirate/instruments/screen.jl).
Use previously successful choices first on an explicit refresh, then
unmeasured choices, then prior rejections. Without a profile, the
Pyramid declaration admits the previously measured endpoints,
intensity and mask alternatives before overlap. Whole capture is the
control. This is a bounded first-success policy. It makes no claim
to have found the fastest possible strategy.

Keep the phase 6.4 timing boundary. Charge the initial complete
control run to elapsed time. Start the search timer after verification.
Reuse its reset owner for screening only if a separate verified history
fits the caller's budget. Otherwise preserve that initial history and
prepare a different control. Compare each prefix byte for byte,
including signed zero. The first 32 frames can reject a slower median
after eight warmups. The next 32 require a 5% improvement. Log preparation,
compilation, comparison and elapsed times separately.

For each survivor use two complete pairs, control then challenger
and challenger then control. Require the same digest, median and p95
criteria as 6.4 in each order. If either fails, try the next option.
A new record can be published only after independent preparation and
verification of the selected loop and three resets. The minimum and
maximum of the two savings in reset, execution and verification give
a measured range. Two pairs cannot establish a confidence interval.

[A bounded profile](examples/integrations/multirate/campaign_profiles.jl)
retains those observations, rejection reasons, peaks, preparation
cost and measured search duration. A checksum protects the local
data record against accidental damage. The existing input, reference,
source, strategy, device and memory checks still apply. A previously
uneconomic but qualified alternative is eligible if the new horizon
times its smaller saving exceeds the search cost. Preserve a paid
choice on shorter runs. An unprimed horizon below 120 skips search
and publishes nothing. Force a new search explicitly to refresh stale
timing evidence. Use separate decision directories for different
compiler settings outside the fixed-policy experiment below.

### 6.5c Offline placement model

[Placement](examples/integrations/multirate/placement/Placement.jl) operates
on a supplied topological order of whole prepared regions. Each option
declares its execution target, workers, host and device storage, median
and p95 costs over the horizon, and any internal transfers. Group
overlapping subgraphs into a single empirically timed region so their
waits, copies and joins are counted once. For sequential regions, add
the costs and take the maximum worker requirement. Summing isolated
p95 values is an estimate to test, with no guarantee on the combined
tail.

Validate dependency order, a single writer per named state, target
bindings and finite nonnegative resource inputs before ranking. Bound
the Cartesian product before enumeration. A remote reader needs a
declared transfer of the complete producer product. A single frozen
copy can serve multiple remote readers of that product until they all
retire. Charge staging storage once and synchronized copy cost and
traffic per activation. Check the largest cut, total traffic, worker
count and both memory budgets. The first assignment is the required
control. Preserve it on ties or unless both forecast median and p95
improve by 5%. Report all assignments, including exclusion reasons.
No work migrates at runtime. The caller still supplies safe region
boundaries, product lifetimes and executable alternatives.

### 6.5d Gate D

[The holdout driver](examples/integrations/multirate/placement/gate_d.jl)
uses only seed 17 from phase 6.4 at source periods 250,000 and
125,000 ns. Pool the two CUDA training series and keep AMDGPU
training independent. Omit trial zero. Predict at 200,000 ns with
seed 29 and a 10 ms horizon. There are 50 source samples and 19
effective commands. Nine commands coincide with a sample, giving
60 distinct pupil refreshes. Interpolate between measured activation
counts, then linearly in pupil area for the unseen 96² case.
Test native and Proper on 64², 96² and 128² grids. This holds out
both a cadence and a resolution. It cannot establish extrapolation
outside these ranges.

[The additional branches](examples/integrations/multirate/placement/readers.jl)
share the live atmospheric and mirror OPD on 64² and 128² grids.
One case adds native and Proper cameras with 2.5 and 5 ms shutters.
Another adds two Pyramid sensors with 1 and 2 ms shutters. Each
owns independent integration, readout and optical storage. The primary
2 kHz sensor remains the sole controller input. The extra readers
are sequential, with no new parallel execution policy. Probe individual
branches on a frozen seed-17 pupil, including integration and readout.
Measure synchronized staging separately. Forecast all four assignments
of the two new branches before their joint seed-29 runs.

At each grid use an exact single-OPD cut and a cut one byte too small.
Freeze the control and proposed alternatives, deduplicate across the
two budgets, and run that shortlist first. Separately run the full
oracle. Check every command transition and readout in an untimed
replay, require exact resets and bound relative image error by
8 × 10⁻⁴. Each admitted assignment must have median error ≤10% and
p95 error ≤15%. Require ≤5% median regret, no reversed pairs outside
the 5% margin and confirmation of both promotion benefits on the
shortlist and oracle. Require at least 50% fewer full placements on
each physical case, zero warmed clock-only allocation, and no state,
command or memory violations. Count training and isolated probes
separately. Passing gate C for a two-rate fixture remains distinct
from qualifying these new placements.

### Measurement protocol

Follow the [reproduction instructions](examples/integrations/multirate/README.md#compare-against-phase-64).
The full loops use the instrument declarations, calibrations and both
FilterGraphs controllers from `adaptive-optics-simulations` `c9add750`.
These are unpaced software replays. They exercise neither hardware
transport nor a wall-clock deadline. Use Julia 1.13.5 on Linux x86-64
with no startup file, four Julia threads, one GC thread and one thread
each for FFTW, BLAS and OpenMP. Julia 1.10.14 LTS is outside the 1.13
compatibility bounds. AOC was 0.18.10, Proper 0.4.11, FilterGraphs
0.12.1, FilterGraphAlgorithms 0.14.1, FFTW 1.10.0, PipeWireAORTC
0.10.3 and PipeWireAO_jll 4.0.13+0. Use the RTX 3080 on `rtc`
(CUDA.jl 6.6.0, CPUs 8,10,12,14) and the local integrated Radeon 680M
(AMDGPU.jl 2.13.1, CPUs 2,4,6,8) with scalar indexing disabled.

Use the original phase 6.2 platform digests. The full digest includes
all 200 raw frames, commands, feedback vectors and pupil arrays.
The separate verifier has a 192 MiB limit. Use 1,000 expected loops
for the main searches. Log frame intervals, synchronized execution,
setup and verification separately. Start with an empty decision cache
for each revision. Use a new Julia process for each instrument and
condition. Precompile both applications first. A cold restart here
uses installed Julia packages, the system file cache and any existing
driver cache. It does not simulate a reboot or initial installation.
Run the baseline first, then reverse instrument order for the candidate.
These are single launch observations per condition.

Elapsed startup begins at script entry and ends after the first
independently verified selection. It excludes process launch, later
resets and profile publication. Whole-process wall time includes a
second lookup, a second live preparation, six total verified resets,
all reports and teardown. Warm retuning uses two independent empty
decision directories per instrument in one process. Count only the
second search as warm. The timer excludes the separate first complete
control replay in both revisions.

### Startup diagnostic

[The default trace](benchmarks/results/platform/2026-12-26-cuda-placement/startup/default/startup.csv) and
[the image trace](benchmarks/results/platform/2026-12-26-cuda-placement/startup/image/startup.csv) both run Copper
intensity first and then Classic whole capture in the same process.
They are diagnostic runs, separate from policy comparisons. The first
Copper setup fell from 22.317 to 14.549 s, including 21.147 and
13.346 s attributed to compilation. Classic then took 7.523 and
7.384 s. Both second setups had zero recorded compilation.

[Trace totals](benchmarks/results/platform/2026-12-26-cuda-placement/startup/compilation.csv) fell from 1,226 entries
and 34.426 s to 465 entries and 24.507 s. Group trace lines by the
first matching substring in this order, `GraphCore`, `Atmospheres`,
`WavefrontSensors`, `REVOLTReplay`, `CUDA` and `Main.`. The rest are
grouped as other. A type argument can determine the group. These
totals describe trace entries. They cannot isolate wall-clock time.
Graph-related entries still summed to 11.382 s and WFS entries to
3.972 s under the image. Future precompile work should isolate the
device-specialized graph preparation and capture methods.

The opt-in package build and first CUDA import took 45.915 and 16.293 s
on the candidate versus 59.057 and 20.738 s on the baseline. For the
additional image, PackageCompiler 2.4.7 used 850 filtered statements
and 289.16 s inside `create_sysimage`. The command took 297.72 s and
produced 1,013,942,256 bytes. Its first CUDA import took another
107.07 s. A second build verified the key and checksum and reused
the native image. Do not include these one-time costs in ordinary
per-restart savings.

### AMDGPU portability

[All ten physical cases](benchmarks/results/platform/2026-12-26-cuda-placement/amdgpu/coverage.csv) completed their
correctness checks at 20 timed repetitions per placement plus a warmup.
The [shortlist](benchmarks/results/platform/2026-12-26-cuda-placement/amdgpu/shortlist) ran 18 distinct placements
and the exhaustive audit ran 43, totalling 1,281 trajectories. The
largest per-readout relative error was 1.30 × 10⁻⁷ or less, and the
clock-only checks allocated zero bytes. The highest reported device
pool use was 478.89 MiB.

Two failures during development changed the measurement procedure.

- A host-only optical probe reported zero as the reset HIP pool high
  mark despite live input storage. [The measured counters](benchmarks/results/platform/2026-12-26-cuda-placement/amdgpu/probe_storage.csv)
  show a 16,384 B starting and ending allocation and a zero high mark
  for the first 64² host reader. Use the maximum of initial, final
  and high readings before subtracting initial storage.
- A first combined audit exceeded the 8 GiB process RSS guard during
  the 64² camera comparisons. The preceding reset recorded 8,555,524,096 B
  RSS and 331,784,388 B in the device pool. Keep the guard. Use a
  1 GiB Julia heap hint and reclaim discarded graphs between every
  four reader batches on AMDGPU, outside timed regions. The complete
  rerun peaked at 7,260,786,688 B RSS. The rerun changed both collection
  controls together and cannot attribute the improvement to one of them.

Only two AMDGPU cases met all the performance criteria. With 64²
cameras and an allowed cut, moving both extra readers to the host
cost 13.59% over the best measured median. The model had predicted
a promotion. The [complete comparisons](benchmarks/results/platform/2026-12-26-cuda-placement/amdgpu/checks.csv)
demonstrate why these forecasts should stay advisory. No CUDA timing
profile was used for AMDGPU.

### REVOLT search results

The [phase 6.4 control](benchmarks/results/platform/2026-12-26-cuda-placement/phase64) and
[phase 6.5 application](benchmarks/results/platform/2026-12-26-cuda-placement/phase65) both chose whole capture for
Classic and native load/store endpoints for Copper. The new
[Classic profile](benchmarks/results/platform/2026-12-26-cuda-placement/phase65/fresh-classic/profile.csv) rejected overlap
after 32 frames. The [Copper profile](benchmarks/results/platform/2026-12-26-cuda-placement/phase65/fresh-copper/profile.csv)
stopped after its first challenger passed both complete pairs. It
needed 43 loops to repay the search at the smaller saving of 172.95 ms
per 200-frame loop. The other order saved 277.40 ms. This is conditional
on these timings and the forecast 1,000-loop campaign. It does not
replace the conservative cutoff for starting a fresh search.

All times are seconds. The full process runs considerably more than the
first selected loop. The first control column sums preparation, replay
and verification of that separate history. The warm search column uses
the second fresh directory from [6.4](benchmarks/results/platform/2026-12-26-cuda-placement/phase64-retune) or
[6.5](benchmarks/results/platform/2026-12-26-cuda-placement/phase65-retune).

| Instrument | Phase | First control | First search | First verified selection | Whole process | Warm search |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Classic | 6.4 | 42.322 | 3.641 | 56.689 | 62.425 | 0.348 |
| Classic | 6.5 | 45.006 | 3.347 | 61.609 | 66.496 | 0.382 |
| Copper | 6.4 | 32.935 | 16.900 | 60.121 | 68.459 | 5.961 |
| Copper | 6.5 | 32.823 | 7.283 | 50.667 | 60.518 | 4.753 |

Copper saved 56.9% on first search and 20.3% on warm search. Its
fresh-process peak across the measured loops fell from 4,312.6 to
2,085.6 MiB. In the warm 6.5 search, preparing the control and
challenger took 0.410 s, executing prefixes 0.576 s and checking
prefix bytes 0.023 s. The four required runs took 3.742 s in total.
The remaining time includes reporting and work between timers.
The independent first control added 1.927 s before that warm
search. From lookup through the verified selection the warm call took
7.666 s, compared with 8.730 s in 6.4.

Classic missed its first-search target and took longer to reach
a verified selection. The cold overlap preparation took 1.422 s,
including 1.020 s reported as compilation. Warm search was below
target in both revisions. The separate first control took 0.539 s
before the 6.5 warm search and the complete warm selection took
1.081 s against 0.982 s in 6.4. Reusing the already verified session
avoids this search. There is no evidence here for automatically
starting one on every launch.

### CUDA gate D verdict

**Gate D remains open.** Seven of ten physical cases met every
criterion. All ten met the correctness, reduction, ranking, promotion
and regret requirements. Three exceeded the absolute forecast error
bounds. Keep heterogeneous placement an offline report in the
integration project. The original gate C result remains scoped to
its measured configurations.

Two preliminary CUDA passes encountered other jobs. Exclude them
from the timing verdict. For the final run the
[single-GPU monitor](examples/integrations/multirate/placement/idle_cuda.jl)
checked for other compute PIDs before, during and after each case.
No competitor was observed in the final run. Polling once per second
cannot rule out shorter jobs or CPU contention. A separate monitor
test injected a competing PID, checked rejection and rerun, and
verified that the combined CSV included only accepted rows.

[The shortlist](benchmarks/results/platform/2026-12-26-cuda-placement/gate/shortlist) exercised 15 distinct full
placements versus 43 in the [oracle](benchmarks/results/platform/2026-12-26-cuda-placement/gate/coverage.csv), a 65.1%
reduction. With 40 repeats plus trial zero this meant 615 and 1,763
trajectories respectively. The combined clock-only check recorded zero
Julia heap bytes for each case. The actual GPU applications allocate.
The largest recorded device pool peak was 734.04 MiB and the largest
process RSS was 2,938,204,160 B. The measured limits do not bound
untracked native device allocations. Reader setup uses a host
reservation of 224 MiB per branch in addition to 4 GiB for the CUDA
process or 7.5 GiB on AMDGPU. These are fixture allowances under
the total 8 GiB limit. Check the process high-water mark separately.
No calibrated memory model for arbitrary applications is implied.

The [forecasts](benchmarks/results/platform/2026-12-26-cuda-placement/gate/forecasts.csv) precede both sets of combined
measurements. Errors and regret below are the worst percentages across
both budgets for each row of the [audit](benchmarks/results/platform/2026-12-26-cuda-placement/gate/checks.csv).
The control keeps all optical computations on CUDA. CPU cameras
share one complete pupil transfer and run sequentially.

| Topology | Grid | Tight choice | Exact-fit choice | Tested / eligible | Regret | Median error | p95 error | Pass |
| --- | ---: | --- | --- | ---: | ---: | ---: | ---: | --- |
| Native | 64² | Event | Event | 2 / 5 | 0.00 | 12.17 | 11.87 | No |
| Proper | 64² | Control | CPU science | 2 / 4 | 3.65 | 4.71 | 5.05 | Yes |
| Native | 96² | Event | Event | 2 / 5 | 0.00 | 28.11 | 30.35 | No |
| Proper | 96² | Control | Control | 1 / 4 | 2.59 | 28.80 | 25.10 | No |
| Native | 128² | Event | Event | 2 / 5 | 0.00 | 5.65 | 5.89 | Yes |
| Proper | 128² | Control | Control | 1 / 4 | 3.30 | 2.52 | 3.49 | Yes |
| Two extra cameras | 64² | Control | CPU cameras | 2 / 4 | 0.00 | 4.76 | 2.53 | Yes |
| Two extra cameras | 128² | Control | Control | 1 / 4 | 0.00 | 5.05 | 8.82 | Yes |
| Two extra WFSs | 64² | Control | Control | 1 / 4 | 0.00 | 4.54 | 9.66 | Yes |
| Two extra WFSs | 128² | Control | Control | 1 / 4 | 0.00 | 5.22 | 9.10 | Yes |

The strongest new placement case is the 64² camera pair. The
[exhaustive replay](benchmarks/results/platform/2026-12-26-cuda-placement/gate/readers.csv) took 13.709 / 13.835 ms
median / p95 on device and 11.821 / 11.936 ms with both readers
on the host. Each trajectory staged the same OPD 60 times, totalling
983,040 B. At 128², CPU cameras took 23.00 ms median compared with
14.86 ms for the control. Both sensor pairs favored the control.
The [reader checks](benchmarks/results/platform/2026-12-26-cuda-placement/gate/reader_events.csv) covered all six camera
or fifteen WFS closes per comparison. Maximum relative readout error
across the suite was below 3.66 × 10⁻⁷.

Trial reduction alone did not shorten this first pass. Summed
shortlist and oracle timings were 41.03 and 41.05 s, respectively,
excluding separate training and reader probes. The first two
shortlist cases spent 29.81 s, including first-use compilation.
Order was fixed so that the oracle could never inform the shortlist.
A warm repeated-process experiment is needed to quantify elapsed
savings from pruning.

The 96² event prediction was 6.48 ms versus 9.02 ms measured.
Even the 96² device control took 10.07 ms compared with 8.51 ms on
64² and 7.70 ms on 128². Area interpolation cannot reproduce that
ordering. The data do not identify which optical operator or library
caused the difference. For the next experiment measure a small set
of synchronized probes at the requested shape and cadence, including
a control trajectory, before predicting alternatives. Check whether
those probes reduce the absolute error on new shapes without spending
the saved qualification time. Keep a serial or explicit placement
fallback on unknown configurations.

### Cached restarts and warm reuse

Compare a disk hit with a fresh Julia process, using a fixed policy
for the default package cache, normal host image and host image with
`-O1`. All three use the same verified decision for each instrument.
The decision directory deliberately controls the comparison across
compiler settings. Do not infer that the optimal strategy is unchanged
by compilation flags. Use separate directories to retune after a
compiler change. Only the phase 6.5 applications use this image.

The [process record](benchmarks/results/platform/2026-12-26-cuda-placement/wall.csv) includes launch, duration and the
initial one-minute host load average. Sample other compute PIDs every
two seconds. Exclude any run with a competing PID, even if the
products match. Two initial sessions, one cached Copper retry and
one Copper image session were replaced. The retained Classic search
started with load average 9.04 compared with 7.12 for its control.
This is a shared host. Neither a quiet GPU sample nor these load
figures identify the cause of time variation. The Classic disk
record already selected whole capture before the clean search repeat,
which independently made the same choice.

Frame quantiles are the medians of six reset-run quantiles, each
from 200 frame intervals. Maximum is the largest individual frame
among the six runs. Reset total is the median of the sum of reset,
200-frame execution and verification. Lookup is the second, warm
profile lookup, excluding new preparation and replay.

| Instrument | Environment | First verified s | Whole process s | Lookup ms | Frame median / p95 / p99 ms | Max ms | Reset total ms |
| --- | --- | ---: | ---: | ---: | --- | ---: | ---: |
| Classic | 6.4 | 42.526 | 48.332 | 0.917 | 0.3922 / 0.4003 / 0.4379 | 0.6095 | 99.09 |
| Classic | 6.5 | 43.397 | 48.330 | 0.859 | 0.3866 / 0.4051 / 0.4714 | 0.6025 | 98.94 |
| Classic | 6.5 image | 26.284 | 32.236 | 0.838 | 0.3958 / 0.4046 / 0.4264 | 0.5718 | 100.50 |
| Classic | 6.5 image `-O1` | 21.030 | 24.161 | 0.847 | 0.3930 / 0.4042 / 0.4315 | 0.5704 | 99.79 |
| Copper | 6.4 | 41.187 | 50.334 | 0.815 | 3.6711 / 3.6806 / 3.7220 | 3.8940 | 772.09 |
| Copper | 6.5 | 43.134 | 52.354 | 0.800 | 3.6734 / 3.6977 / 3.8310 | 4.1857 | 772.29 |
| Copper | 6.5 image | 22.326 | 32.238 | 0.821 | 3.6779 / 3.6914 / 3.7331 | 4.3114 | 773.06 |
| Copper | 6.5 image `-O1` | 19.380 | 28.196 | 0.932 | 3.6909 / 3.7382 / 3.8332 | 4.2331 | 777.19 |

Neither ordinary cached launch improved on 6.4. Warm lookups met
the 1 ms target in these comparisons. A warm lookup plus preparing,
running and verifying another live owner in 6.5 cost 425.6 ms
Classic and 1,476.6 ms Copper. Repeating on the retained owner cost
98.9 and 772.3 ms, respectively. A single process with a verified
owner is still preferable for repeated simulations.

The image with lower optimization produced the shortest startup in
both cases and missed 15 s in both. The whole-process saving against
the ordinary 6.5 launch was about 24.16 s per invocation. Recovering
the extra 404.79 s of image build and first CUDA import would take
17 comparable invocations, excluding trace generation, tooling setup,
validation and distribution. This is an estimate for this machine and
these process lifetimes. Copper p95 increased 1.6% against 6.4 with
the lower optimization level. Classic p95 increased 1.0%. The data
cannot establish statistical equivalence. Keep the image and `-O1`
optional. No change to the package defaults follows from these runs.

### Review and verification

The reviewed application is `037f69b8`. The original placement
study is `553189a5` with CUDA case isolation in `de6ffd67`.
AMDGPU used the direct runner. The final CUDA gate used the same
case bodies with a separate compute process monitor. The review
identified the following boundaries.

- **MR-82 · Campaign evidence.** An independent source review
  confirmed the two full ordered pairs on the optimized path,
  independent selected owner and three resets before publication.
  Recomputed the prefix decisions, paired savings and qualification
  outcomes. The late-failure test exercises rejection on the second
  complete run. A unit test changes the horizon across break-even.
  The [one-loop Copper replay](benchmarks/results/platform/2026-12-26-cuda-placement/phase65/short-copper/sessions.csv)
  reused its paid choice. The
  [empty-cache Classic replay](benchmarks/results/platform/2026-12-26-cuda-placement/phase65/short-classic/sessions.csv)
  skipped search and wrote no decision. A changed-horizon promotion
  of a previously uneconomic GPU strategy was tested with synthetic
  costs only.
- **MR-83 · Reuse boundaries.** Keep warm profile lookup, fresh
  preparation and retained reset timing separate. The first control
  replay is included in elapsed startup even where it is outside the
  search timer. The application cache assumes a fixed toolchain,
  dependencies and compiler settings. The image and optimization
  settings are not part of the placement key. Use distinct cache
  directories for independent measurements. An explicit refresh
  changes search order but cannot skip either qualification pair.
- **MR-84 · Trial accounting, resolved.** The first draft counted
  forecast choices while running every placement in one series.
  The final driver measures the union of required choices before
  an independent exhaustive audit, checks the promotion margin in
  both passes and tests the reduction per physical case. It also
  measures warmed scheduler allocation independently of GPU work.
  Recomputed all 86 predictions per backend from frozen samples and
  isolated probes, all quantiles, 62 admissible comparisons, both
  budgets, ranks, regrets and verdicts per backend.
- **MR-85 · Storage, resolved for this experiment.** Replaced a
  cumulative setup allocation count in host admission with explicit
  fixture reservations and verified process and device peaks. The
  consumer graphs share only the read-only pupil. Monitor the pool
  through preparation, discard all interrupted measurements and keep
  the hard guards. A reservation sufficient for these fixtures cannot
  qualify another instrument.
- **MR-86 · Generalization, open.** The planner made useful choices
  and reduced full trials. Accuracy at the new resolution and on
  64² native optics failed. Require independent shape holdouts before
  allowing automatic selection or exposing a core placement API.

All 212 retained full-loop histories matched their pinned references,
with no retries. Checked 200 ordered frame intervals per run and
recomputed the median, nearest-rank p95, p99 and maximum from all
42,400 exposures. Every second lookup took less than 1 ms. Of 132
retained reset runs, 129 allocated 51,200 Julia heap bytes in
execution. Three Copper runs allocated 51,488 B each, one in 6.4 and
two in 6.5. The cause of the additional 288 B remains unresolved.
The largest reported device pool peak over the instrument series
was 4.55 GiB. No allocation-free claim applies to the application
or its GPU driver.

Focused validation on Julia 1.13.5 passed the following checks.

- The CPU multi-rate selector passed 903 checks. The placement unit
  tests passed 16, including worker, memory, cut, total transfer,
  single-writer, dependency, overflow and tail restrictions. The
  REVOLT reference-cache selector passed 122 including a changed
  final exposure, rejection and a fresh retry.
- Each accelerator passed 12,006 multi-rate checks and 1,818 failure
  and reset checks. The separate [CUDA modulation selector](benchmarks/results/platform/2026-12-26-cuda-placement/native_checks.csv)
  passed 75 checks covering whole, mask, intensity and endpoints.
  It poisoned continuous rates before recomputation and verified
  the complete Copper histories. These four profiled validation runs
  are separate from the 212 measured histories.
- The final archive contains the timing samples, verified digests,
  resource measurements and decisions. The Julia manifests, preferences,
  private histories, native image, CUDA traces and caches are
  disposable local artifacts. No complete package suite, distributed,
  transport, real-time scheduling or hardware-in-the-loop validation
  ran for this application-only change.

## Phase 6.6 Shape calibration and gate D review

### Experiment design

The 6.5 measurements showed that the 96² feedback loop could cost
more than either neighboring grid. The experiment tests whether a
synchronized control and paired optical prefixes at the requested
shape and cadence predict full-loop latency more accurately than
area interpolation. Keep the original gate D thresholds, physical
feedback semantics and 8 GiB process and device limits. Use the
original ten cases for regression and add native and Proper at 80²
and 112² with a 175,000 ns source period. Freeze the estimator and
each shortlist before the held-out runs. Keep assignment advisory.

Use disposable seed-17 owners and the real delayed command and
exposure schedule. Measure 20 complete 10 ms device controls and
nine paired prefixes per applicable alternative, reversing the order
each trial. Stop the prefixes before the 2 ms boundary. Check the
actual refresh count, command state and readout at the prefix end.
The held-out audit separately compares commands at each boundary.
Estimate the median from the control plus the median paired change
per refresh scaled by the full count. For the feedback alternatives
assume a common p95-to-median ratio from the complete control.
Only the full qualification runs establish the actual tails. Keep the
reader cost decomposition for additional camera and WFS branches.
Use the measured device control at the same shape and cadence.
Only seed 29 contributes to held-out timings.

For a control series C, nine matched prefix blocks B and a mode i
with n prefix refreshes and N complete refreshes, the estimator is

```text
Δᵢ = medianⱼ(Bᵢⱼ − Bcontrol,j) / n
Tᵢ = median(C) + N Δᵢ
Pᵢ = Tᵢ p95(C) / median(C)
```

Δᵢ is in ns per distinct pupil refresh. Tᵢ and Pᵢ are in ns per
trajectory. A command effective at a source refresh adds no extra
refresh. At 200,000 ns there are 12 prefix and 60 full refreshes.
At 175,000 ns there are 14 and 74. Each block shares one control
between all challengers. Order alternates across blocks. Any fixed
cost in the difference is also scaled, a potential bias when
prefixes and complete trajectories close different shutters.

Count the full placements and the time required to calibrate and
qualify them separately. Use 40 measured repetitions plus a warmup
per retained and exhaustive placement on CUDA. Repeat the matrix in
one process to separate first-use effects from warmed preparation.
Run 20 repetitions on AMDGPU for portability. Compare both full
REVOLT applications against 6.5 using fresh decisions, cached
restarts and verified resets. The application, optical operators and
execution policies are unchanged, so treat them as regression
controls. Avoid a claim of faster REVOLT execution from changing
the offline planner alone.

### Control timing experiment

Each initial CUDA pass met every criterion in 10 of 14 cases. At 96²
Proper the median for the first five controls was 13.37 ms, compared
with 12.08 ms for the last five. The second pass showed 13.44 and
11.98 ms. This shift is visible without looking at the held-out
outcomes. Its cause is unknown.

Test one change to the measurement protocol. Run the prefix blocks
before the complete controls in the same pool, without forcing
collection between them. Leave the reader protocol, model, sample
counts and gates unchanged. Recheck the original 14 cases and reserve
72² and 120², both paths at a 180,000 ns source period, for a new
test. These have 15 prefix and 73 full refreshes. Compare both the
control drift and forecast errors. Include every case in the
decision, even if the order change does not help.

### Reproduction and interpretation

Implementation `83778cc2` used `e82f510c` as the base on
`codex/phase-6.6` in
`~/workspaces/codex/AdaptiveOpticsSim.jl` after integrating
`origin/main` (`7825a431`, already current). Two unrelated untracked
platform directories for FFT pairs and propagation traffic were left
alone. Use the [placement driver](examples/integrations/multirate/README.md#placement-holdouts)
and [REVOLT instructions](examples/integrations/multirate/README.md#compare-against-phase-65).
Run from isolated copies of the same base with the candidate changes
under `examples/integrations/multirate/placement/`. The pilot used
the same refresh arithmetic with an optional horizon argument in
`placement_costs.jl`. The final code keeps the two-argument method
under `placement/` to avoid invalidating instrument caches.

- Julia 1.13.5 on Linux x86-64, four Julia threads, one GC thread,
  single-threaded FFTW, BLAS and OpenMP, scalar GPU indexing disabled.
  The project excludes Julia 1.10.14 LTS. Use AOS 0.6.1 from source,
  AOC 0.18.10, FilterGraphs 0.12.1, FilterGraphAlgorithms 0.14.1,
  Proper 0.4.11, FFTW 1.10.0 and PipeWireAORTC 0.10.3.
- CUDA.jl 6.6.0 on `rtc`, RTX 3080, driver 620.70.10, Ryzen 9
  9950X3D, CPUs 8,10,12,14 within the inherited affinity, Linux
  6.12.122. Check for competing CUDA processes every second in
  placement and every two seconds during REVOLT. Shorter jobs and
  CPU contention can escape detection.
- AMDGPU.jl 2.13.1, Radeon 680M, Ryzen 7 6800H, CPUs 2,4,6,8,
  Linux 6.12.117, Julia heap hint 1 GiB. The integrated device shares
  memory with the host. Retire discarded reader owners outside timing
  intervals every four batches.

The [comparison script](benchmarks/compare_shape_calibration.py)
reproduced all 86 archived 6.5 forecasts on each backend. Recompute
both models against each new exhaustive run. Extend the old formula
to new cadences using their actual activation counts. Give both models
the same reader and transfer probes. Count each distinct assignment
once in mean absolute percentage errors, regardless of how many
budgets admit it. Keep both budgets for decisions. Use nearest-rank
p95 throughout. Each pass gets fresh measurements.

[Initial CUDA](benchmarks/results/platform/2026-12-26-shape-calibration/pilot/cuda/comparison.csv) and
[repeat](benchmarks/results/platform/2026-12-26-shape-calibration/pilot/repeat/comparison.csv) errors averaged
10.99% and 10.48% for the area model's median forecast. Shape
calibration reduced these to 6.14% and 7.21%. One 80² Proper
overlap proposal failed both independent promotion tests. Retain the
[initial AMDGPU results](benchmarks/results/platform/2026-12-26-shape-calibration/pilot/amdgpu/coverage.csv) separately.
These 14-case pilots ran the complete controls first, then collected
garbage before the feedback prefixes. The reader cases always
measured the complete control before isolated probes.

### Full REVOLT regression on CUDA

Replay the complete Classic and Copper controllers from
`adaptive-optics-simulations` `c9add750` on `rtc`. Use the original
phase 6.2 digests over every detector frame, command, feedback
vector and pupil. Use package mode, default compiler settings,
a 192 MiB verifier limit and an expected campaign of 1,000 loops.
Prime each application before timing. Start with independent empty
decision directories. Measure [6.5](benchmarks/results/platform/2026-12-26-shape-calibration/phase65) first and reverse
instrument order for [6.6](benchmarks/results/platform/2026-12-26-shape-calibration/phase66). The offline experiment
does not participate in application selection.

Each condition used one process. Times below are seconds. The first
control includes setup, execution and verification. Search excludes
that control. Fresh and restart times run from script entry through
the first verified selection. A restart is a new Julia process with
a paid decision, installed packages and available file and driver
caches. The [process times](benchmarks/results/platform/2026-12-26-shape-calibration/wall.csv) also include the second
lookup, six resets, output and shutdown. The build and initial
CUDA import are separate from both scenarios.

| Instrument | Phase | First control | Search | Fresh | Restart | Process fresh / restart |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Classic | 6.5 | 34.106 | 2.815 | 46.413 | 43.039 | 50.321 / 48.315 |
| Classic | 6.6 | 32.710 | 2.785 | 44.798 | 41.704 | 48.304 / 46.287 |
| Copper | 6.5 | 31.988 | 7.412 | 50.070 | 40.747 | 58.385 / 50.339 |
| Copper | 6.6 | 31.206 | 7.346 | 48.745 | 39.708 | 56.370 / 48.306 |

Both versions retained whole capture for Classic after the 32-frame
screen and selected load/store endpoints for Copper. In the
[Copper qualification](benchmarks/results/platform/2026-12-26-shape-calibration/phase66/fresh-copper/profile.csv)
the two complete pairs saved 173.28 and 274.53 ms per verified
loop. Using the smaller saving gives 43 loops to repay this search,
compared with 45 on 6.5. This estimate depends on the measured
order, setup and campaign. The policy for starting a search is
unchanged.

The next table uses the cached restart. Frame columns are the
medians of six per-run quantiles and the largest observed interval
across those resets. A verified reset includes setup, all 200 frames
and verification. Lookup is the second lookup in the process. All
values are milliseconds.

| Instrument | Phase | Lookup | Median / p95 / p99 frame | Worst | Verified reset |
| --- | --- | ---: | ---: | ---: | ---: |
| Classic | 6.5 | 0.801 | 0.3820 / 0.3863 / 0.4017 | 0.5594 | 96.61 |
| Classic | 6.6 | 0.778 | 0.3806 / 0.3850 / 0.3945 | 0.5575 | 96.21 |
| Copper | 6.5 | 0.814 | 3.6722 / 3.7018 / 3.7675 | 3.8945 | 771.46 |
| Copper | 6.6 | 0.784 | 3.6675 / 3.6766 / 3.7069 | 3.8948 | 769.68 |

The warm second selection still built and verified a new owner.
It took 379 ms Classic and 1,444 ms Copper in 6.6. Median frame
changes on retained owners were below 0.4%, p95 changes below
0.7%. The host's one-minute load was lower for the candidate
launches. With one launch per condition and unchanged execution
code, these observations support regression testing only.

### Cache compatibility and review

- **MR-87 · Profile invalidation, resolved.** Both the application
  profile and optional image hash the top-level integration source
  files. The initial counter change would have invalidated paid
  profiles. Restore that file unchanged and keep the prefix counter
  local to the planner. Verified a [one-loop upgrade](benchmarks/results/platform/2026-12-26-shape-calibration/upgrade)
  for each instrument using the original 6.5 decision directory,
  unchanged compiler flags and a new 6.6 Julia process. Both hit
  with zero search time and no retries. The verified selection took
  41.701 s for Classic and 39.783 s for Copper. Separate host images
  were outside this test.
- **MR-88 · Timing scope.** Treat `saved_s` as the sequential
  difference between the exhaustive run and the sum of calibration
  and shortlisting. The exhaustive pass always follows the shortlist
  and can reuse compiled code. The calibration interval includes
  owner construction, resets, evidence checks, forecasts and output.
  Shared physical calibration, package loading, contention monitoring
  and the clock-only diagnostic are outside it. Both qualification
  intervals include setup, replay, verification and reporting.
- **MR-89 · Correctness and promotion.** Prefix comparisons cover
  terminal control state, readout and the current science rate.
  Independent trajectories check commands and readouts at event
  boundaries and every closed exposure. A forecast cannot authorize
  execution. Keep the two independent median and p95 promotion tests
  in force even when only one alternative is shortlisted.

Verified all 92 complete REVOLT histories including upgrade tests,
with all 18,400 frame intervals in order. Recomputed median, p95,
p99 and maximum, screening decisions, qualification pairs and
payback from the saved samples. No other CUDA process was detected
during these instrument runs. The highest reported device pool peak
was 2,376.11 MiB during fresh Copper. Retained references occupied
96,074,440 B for Classic and 186,424,040 B for Copper. During the
60 reset runs, 58 reported 51,200 B and two Copper runs reported
51,488 B in timed execution. The extra 288 B was also seen in
6.5 and remains unexplained. No reset reported GC time. These are
unpaced simulations without transport, deadline or hardware validation.

### AMDGPU portability

The [local matrix](benchmarks/results/platform/2026-12-26-shape-calibration/amdgpu/coverage.csv) completed all 18 cases.
The 32 shortlisted and 79 exhaustive placements ran 672 and 1,659
trajectories respectively, including trial zero. Peak process RSS
was 7,103,381,504 B. The highest reported pool use was 470.54 MiB.
All event and reset checks passed. The largest relative image error
was 1.47 × 10⁻⁷. Six cases met all the performance criteria.
At 112² native the tight-budget control was 25.01% slower than
the best eligible median. Five physical cases retained three of
five alternatives across the two budgets, missing the reduction
target. Keep AMDGPU for portability testing with its own local
measurements.

### Phase 6.6 CUDA gate D verdict

**Gate D remains open.** Keep placement advisory and preserve
explicit application choices. Use the [6.5 criteria](#65d-gate-d)
unchanged. The [first pass](benchmarks/results/platform/2026-12-26-shape-calibration/gate/coverage.csv) met all criteria
in 13 of 18 cases. Its [misses](benchmarks/results/platform/2026-12-26-shape-calibration/gate/checks.csv) were all median
forecast errors. The largest error per failing case was 10.33% at
64² Proper, 10.99% at 96² native, 10.03% at 80² native, 11.53%
at 112² native and 10.17% at 120² native. A pass requires every
admitted option to meet the limit, even if the fastest option was
identified correctly.

At 96² native the [event forecast](benchmarks/results/platform/2026-12-26-shape-calibration/gate/comparison.csv) moved
from 6.485 to 9.935 ms against 9.018 ms measured. The device
control alone took 9.920 ms against 11.010 ms forecast. At 96²
Proper the control forecast was 12.053 ms against 12.064 ms
measured. The non-monotonic cost in grid size is real for this
fixture. These timings do not identify a particular FFT or other
operator as the cause.

At 64² with the camera pair, the exact-fit budget admitted both
extra cameras on CPU with one shared copy per refresh. The
[exhaustive comparison](benchmarks/results/platform/2026-12-26-shape-calibration/gate/readers.csv) measured
11.653 / 11.715 ms median / p95 against 13.584 / 13.676 ms on
CUDA. The one-byte-short budget correctly excluded the host
choices. Both budgets used the device control for 128² cameras and
both sensor pairs.

The [same-process repeat](benchmarks/results/platform/2026-12-26-shape-calibration/repeat/coverage.csv) passed 18 of 18.
Its largest median error was 9.991% for 64² Proper with CPU science.
The two passes made the same selections for every budget. They had
no significant ranking inversions or unconfirmed promotions. Maximum
median regret was 3.23% and 3.34%, respectively. Both passes
confirmed the 5% median **and** p95 margin for every promotion.
One warm pass with this little margin cannot qualify a new process.

Mean absolute percentage errors below compare predictions for
the same [first](benchmarks/results/platform/2026-12-26-shape-calibration/gate/comparison.csv) and [warmed](benchmarks/results/platform/2026-12-26-shape-calibration/repeat/comparison.csv)
measurements. Each cell shows median / p95 errors. The 18 additional
assignments at 72² and 120² were new to the revised protocol.
The reader rows illustrate a limitation. The new controls increased
mean error slightly on those 16 assignments.

| Scope | Area first | Shape first | Area repeat | Shape repeat |
| --- | ---: | ---: | ---: | ---: |
| All 79 | 12.72 / 11.95 | 6.11 / 7.16 | 12.79 / 11.95 | 4.06 / 6.08 |
| Feedback, previous 45 | 13.53 / 12.23 | 6.96 / 8.05 | 13.59 / 12.22 | 4.84 / 6.94 |
| Feedback, additional 18 | 19.76 / 19.53 | 6.84 / 8.53 | 19.51 / 19.15 | 2.48 / 6.21 |
| Readers, 16 | 2.49 / 2.63 | 2.92 / 3.13 | 2.96 / 3.07 | 3.61 / 3.53 |

### Placement cost and limits

Each CUDA pass qualified 27 of 79 distinct full placements, a
65.8% reduction. Every case met the 50% target. Including trial
zero, this means 1,107 shortlisted trajectories against 3,239 in
the oracle. Separately charge 378 complete calibration trajectories,
630 short prefixes and 800 measured reader and transfer probes plus
probe warmups. Counting complete training trajectories raises the
total to 1,485, a 54.2% reduction overall. Only nine of the 18
cases would still halve their complete trajectory count under that
stricter accounting. Partial probes also cost time.

| CUDA pass | Calibration (s) | Shortlist (s) | Sum (s) | Exhaustive (s) | Cases with lower sum |
| --- | ---: | ---: | ---: | ---: | ---: |
| First | 49.612 | 22.159 | 71.772 | 64.261 | 14 / 18 |
| Repeat | 19.553 | 19.921 | 39.475 | 62.613 | 17 / 18 |

The first two feedback cases accounted for 24.60 s of excess time
before savings elsewhere. In the repeat, only the 64² cameras cost
more with calibration, by 0.198 s. A warmed long-lived worker is
the promising use case. The observed difference of 23.138 s in
the repeat does not isolate the effect of pruning from run order.

Both passes recorded zero warmed clock-only Julia heap bytes.
Device pool use peaked at 688.77 MiB and process RSS at
3,128,467,456 B. Pool counters exclude some native allocations.
The 8 GiB guards and reservations cover these fixtures only.
The worst relative image error was 3.55 × 10⁻⁷ against a limit
of 8 × 10⁻⁴. The monitor detected no competing CUDA processes in
either experiment.

### Review and next decision

- **MR-90 · Absolute calibration, open.** On the ten feedback cases
  common to both experiments, compare the first and last groups of
  five complete controls. The mean absolute change relative to the
  last group was 6.11% and 6.94% in the pilot, 4.33% and 6.95% with
  prefixes first. Reordering alone did not reliably stabilize the
  control. The experiments cannot distinguish device clocks, host
  scheduling, initialization or other causes.
- **MR-91 · Relative costs, diagnostic only.** For the 49 feedback
  challengers, subtract the control's signed median error in ns
  from each challenger's signed median error before dividing by its
  measured median. The mean absolute residual was 1.09% on first
  use and 0.81% on repeat, compared with unadjusted errors of 6.84%
  and 4.13%. This calculation uses the held-out control after the
  audit. It cannot be used to choose a placement. The seed-17
  control overpredicted 12 of 14 feedback medians on first use
  and all 14 on repeat.
- **MR-92 · Decision.** Keep gate C scoped to the explicit
  configurations already qualified. For gate D, next test bounded
  stabilization using only training controls. Measure wall time
  and clock behavior across independent fresh processes. Compare
  with a matched exhaustive run in a separate process. Preserve
  new shape and cadence holdouts, the fixed admission thresholds
  and explicit fallback. Do not enable automatic placement or
  expose the experimental planner as a core API.

### Focused validation

The CPU multi-rate selector passed 903 checks. The placement tests
passed 41 checks, also with bounds checks forced on. A separate
test compared the refresh counter with the union of source and
effective-command timestamps for 1,264 cadence and horizon pairs.
Each accelerator passed 12,006 multi-rate and 1,818 recovery
checks. The local and remote planner sources matched. The instrument
drivers, top-level cost file and corresponding dependency manifests
matched between the two CUDA trees.

Independently recomputed the forecasts, transfer counts, admission,
rankings, promotions, regrets and verdicts for both budgets. This
covered 90 eligible comparisons per pilot and 118 per expanded
pass. The comparison script rejected injected wrong seeds, trial
numbers, refresh counts and forecast p95 values. The archive contains
the measured CSVs and derived comparisons. No full package suite,
host image rebuild, distributed execution or hardware-in-the-loop
test ran for this integration-only change.

## Phase 6.7 Bounded control calibration and CUDA qualification

### Frozen qualification protocol

Test whether training-only stabilization and reuse of relative costs
reduce first-use error and elapsed time on the RTX 3080. Keep
phase 6.6's exposures, command visibility, resource bounds, admission
rules and [gate D limits](#65d-gate-d). Run the 18 existing cases and
reserve native and Proper on 88² and 104² grids at 160,000 ns for
qualification. Each case has two transfer budgets. Freeze the protocol
and code before qualifying. Keep all outcomes.

Use three independent fresh Julia processes and a warm repeat in
each. Start the first with an empty local profile directory, then
test paid restarts. Compare with separate exhaustive processes with
the same order, host configuration, seed-29 workloads and 40 measured
trajectories per placement plus trial zero. Compare elapsed case
work including setup, compilation, reset, validation and reporting.
Show startup separately. Count every training block and cache miss.
No exhaustive timings may influence selection or profile construction.
Preserve exact restart histories on both 200-exposure REVOLT loops.
Keep AMDGPU for portability.

### 6.7a Control stabilization

Each case uses a disposable seed-17 control. Run trial zero, then
collect consecutive blocks of five complete synchronized trajectories.
Stop after the first two adjacent block medians a and b satisfying
`abs(b - a) ≤ 0.02a`. Cap warmup at 30 trajectories. Keep a separate
20-trajectory series for the median and nearest-rank p95, even on
failure for diagnosis. An unstable control forces device-only
qualification, fails the case and cannot publish a profile. Compare
the snapshot after every reset and check the number of optical
refreshes and outstanding tickets. No times from seed 29 participate
in constructing the forecasts.

Check for an idle GPU and sample other compute contexts, GPU clock,
temperature and utilization, CPU 8 frequency and Julia main-thread
context switches approximately once per second. The CPU sample
covers only one of four allowed CPUs. The samples can identify
sustained interference but cannot isolate the cause of a single slow
trajectory. Keep device synchronization inside the trajectory timer
and reset outside. Charge both to matrix elapsed time.

### 6.7b Preparation

A separate `--trace-compile-timing` diagnostic on `388ed855` used
64² native and Proper twice each. The first physical CPU calibration
took 11.869 s, including 11.697 s reported as compilation. The native
placement measurement took 21.463 s including 19.530 s of compilation.
The first Proper measurement took 6.339 s including 5.514 s of
compilation. The trace included compilation of the prefix loop,
atmosphere, pyramid preparation and the calibration graph. Treat the
trace as a diagnostic outside the timing matrix.

The optional [PlacementWorkload](examples/integrations/multirate/placement/compiled/src/PlacementWorkload.jl)
uses PrecompileTools 1.4.0 to exercise a small deterministic host
calibration, native and Proper simulations and reset. Precompile the
CUDA host preparation signature without running GPU kernels at package
build time. There is no new core dependency. Once installed, loading
the application in a fresh process took 3.051 s. The initial load
including precompilation took 47.727 s. Count this cost separately
when deciding whether enough launches will reuse it.

A [paired preparation check](benchmarks/results/platform/2026-12-26-calibration-reuse/preparation.csv)
used one fresh 6.7 process per setting of `AOS_PLACEMENT_WORKLOAD`
(0 then 1) with the compiled project. Run native twice and then
Proper twice on 64² at 200 µs. Driver import took 3.831 and 3.629 s.
The first physical CPU calibration (`c.time`) fell from 11.143 to
0.207 s. The first optical calibration (`firstuse.time`) fell from
20.782 to 18.308 s for native and from 6.361 to 3.938 s for Proper.
Compilation still accounted for 16.331 and 3.117 s respectively.
Second optical measurements took 0.624–0.678 s. The forecast
(`fc.time`) is separate. These timings in seconds exclude the
one-time build and do not establish a speedup on every grid.

Reuse the prefix control owner through the ordinary physical reset,
and warm the actual prepared reader used for measurement. The reset
still rebuilds mutable plant state and graphs. No calibration owner
can publish scientific products or supply the held-out trajectory.

### 6.7c Reuse and failure behavior

Use a trusted, local, single-writer profile directory. Keep the
[bounded data records](examples/integrations/multirate/placement/profiles.jl)
under 4 KiB. Store signed paired changes per refresh for feedback
and total time per trajectory for reader and copy probes. Each
record includes median, p95, median absolute deviation and device
pool evidence. Feedback predictions still use the complete control's
relative tail. The dispersion and prefix tails are diagnostics.
The checksum detects accidental corruption. It does not authenticate
another writer.

The key includes source and project fingerprints, the active
manifest and local preferences, Julia image content and compiler
settings, device and library identity, affinity, thread counts,
optical path, grid, timing, reader topology, limits and trial count.
Changing a mutable dependency outside the hashed sources calls for
a new directory. Keep AMDGPU on the fresh-probe path.

Use a new complete control even on a hit. A miss also measures the
alternating prefix blocks or isolated reader and transfer probes.
Record costs and freeze the shortlist for both budgets. Check the
control and every retained challenger independently on seed 29.
Publish via a checked temporary file and rename only after successful
shortlist confirmation, allocation and reduction checks. Confirmation
applies to the shortlist. The exhaustive audit has no write access to
the cost profile. A hit cannot authorize execution.

- **MR-93 · Cache recovery.** A bounded, finite signed change could
  imply a negative latency against a different control. Reject that
  forecast, retain only the device choice, mark the case failed
  and retire the profile. Ignore nonregular destinations. A failed
  reset or scientific check invalidates the hit and propagates the
  error. Injected failures, corruption, reordered names, an invalid
  destination, impossible latency and the warmup cap are tested.
- **MR-94 · Upgrade boundary.** Selecting the precompiled module
  changes `placement.jl`, included in the conservative source key
  for REVOLT decisions and optional host images. This causes a
  one-time invalidation. Keep the full fingerprint and account for
  the cost of requalification. The application operators and policy
  thresholds are unchanged. In an [upgrade test](benchmarks/results/platform/2026-12-26-calibration-reuse/upgrade)
  using the 6.6 decision directory and a one-loop horizon, both
  instruments rejected the old decision and used whole capture.
  Neither ran a search. First verified selection took 41.749 s for
  Classic and 40.057 s for Copper. All 16 additional histories
  matched, bringing the total to 92 histories and 18,400 frames.
  This test used package mode. Host image invalidation follows
  from the source key and was not exercised.
- **MR-95 · Accounting.** Count the union of admitted modes under
  the two transfer budgets. Charge discovery, fingerprinting, physical
  calibration, compilation inside each matrix, all warmups, reporting,
  setup, reset, checks and profile publication. Per-case calibration
  time excludes physical CPU calibration and shared matrix setup.
  Keep package load, process launch, external monitoring and teardown
  separate. The [offline auditor](benchmarks/audit_placement.py)
  checks the two processes after completion. The planner cannot read
  the exhaustive observations during selection.

### Reproduction and scope

The implementation is `01afbcdc` on `codex/phase-6.7` in
`~/workspaces/codex/AdaptiveOpticsSim.jl`. The pull from `origin/main`
was already current at the start. The only pre-existing changes were
two untracked result directories for FFT pairs and propagation
traffic. Use isolated archives of `388ed855` and the candidate, with
the [same instrument inputs](examples/integrations/multirate/README.md#compare-against-phase-66)
and [matched matrix protocol](examples/integrations/multirate/README.md#matched-placement-processes).
The first independent exhaustive process began while tightening
cache failure handling in the planner. It ran the same exhaustive
code and inputs as the subsequent processes. It never used the cache.

- Julia 1.13.5 with `--startup-file=no --threads=4,0 --gcthreads=1`.
  Julia 1.10.14 LTS is outside the project's 1.13 bound. Use one
  FFTW, BLAS and OpenMP thread and disable scalar GPU indexing.
  AOS from source, AOC 0.18.10, FilterGraphs 0.12.1,
  FilterGraphAlgorithms 0.14.1, Proper 0.4.11, FFTW 1.10.0,
  PipeWireAORTC 0.10.3 and the instrument checkout
  `adaptive-optics-simulations` `c9add750`.
- On `rtc` use the Ryzen 9 9950X3D with CPUs 8,10,12,14, RTX 3080,
  driver 620.70.10 and CUDA.jl 6.6.0. The local portability run
  uses a Ryzen 7 6800H, CPUs 2,4,6,8, integrated Radeon 680M,
  AMDGPU.jl 2.13.1 and a 1 GiB Julia heap hint.
- A fresh process uses installed packages and normal file and driver
  caches. A warm repeat has new owners in the same process. Matrix
  pairs rotate the 22 cases by 0, 7 and 14 positions. Run the
  exhaustive process first in pairs one and three. Start the
  planner with an empty directory in pair one and reuse that
  directory across the other five passes. The initial 6.6
  calibration trace used separate disposable seed-17 owners.

### Full REVOLT regression on rtc

Compare [6.6](benchmarks/results/platform/2026-12-26-calibration-reuse/phase66) with [6.7](benchmarks/results/platform/2026-12-26-calibration-reuse/phase67) in package mode
with a 192 MiB verifier budget. Prime each application before its
measurements. Reverse instrument order between versions. Start each
revision with its own fresh directory and a horizon of 1,000 loops.
Search time excludes the independent control. Fresh and restart
time run from script entry through the first verified selection.
The [process measurements](benchmarks/results/platform/2026-12-26-calibration-reuse/wall.csv) include the second
lookup, all six verified resets, reporting and shutdown. Times in
this table are seconds.

| Instrument | Phase | First control | Search | Fresh | Restart | Process fresh / restart |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Classic | 6.6 | 34.128 | 2.927 | 46.584 | 43.719 | 50.323 / 48.312 |
| Classic | 6.7 | 33.076 | 2.770 | 45.491 | 41.802 | 50.318 / 46.288 |
| Copper | 6.6 | 31.831 | 7.422 | 50.041 | 40.689 | 58.391 / 50.327 |
| Copper | 6.7 | 32.435 | 7.313 | 50.443 | 39.837 | 58.390 / 48.302 |

Each revision chose whole capture for Classic and native load/store
endpoints for Copper. In the [6.7 Copper qualification](benchmarks/results/platform/2026-12-26-calibration-reuse/phase67/fresh-copper/profile.csv),
the full pairs saved 167.50 and 282.02 ms per 200-frame loop.
The smaller saving would repay this search in 44 loops. All
within-revision restart searches cost zero.

Frame columns below are medians of the six warmed per-run quantiles
from a cached restart. Worst is the largest single interval. The
reset column is the median of setup, execution and verification
summed per loop. Times are milliseconds.

| Instrument | Phase | Median / p95 / p99 frame | Worst | Verified reset |
| --- | --- | ---: | ---: | ---: |
| Classic | 6.6 | 0.3809 / 0.3845 / 0.4004 | 0.5634 | 96.13 |
| Classic | 6.7 | 0.3797 / 0.3835 / 0.3947 | 0.5549 | 95.89 |
| Copper | 6.6 | 3.6671 / 3.6932 / 3.7293 | 3.9185 | 770.24 |
| Copper | 6.7 | 3.6682 / 3.6746 / 3.6986 | 3.9065 | 769.87 |

All 76 histories matched the pinned phase 6.2 references. Recomputed
each quantile from the 15,200 ordered intervals and checked the
screening, paired savings and retention limits. The peak reported
device pool use was 2,085.58 MiB. All 24 Classic reset runs and 22
of 24 Copper reset runs allocated 51,200 Julia heap bytes during
execution. One Copper run per revision allocated 51,488 B. No reset
reported GC time. The two instruments meet the 5% median and p95
regression limits. The estimator is offline. With one process per
condition these small changes do not establish a speedup in the
unchanged application code.

### Portability and regression checks

All 22 [AMDGPU cases](benchmarks/results/platform/2026-12-26-calibration-reuse/amdgpu/coverage.csv) completed. The
shortlist retained 36 of 97 placements. Seven cases met all
performance criteria. Native feedback at 64² and 120² reached
the 30-trajectory cap without stabilizing. Both cases retained
only the control and failed qualification. The actual AMD
fallback was checked against the [warmup series](benchmarks/results/platform/2026-12-26-calibration-reuse/amdgpu/calibration.csv)
and shortlist records. Worst relative image error was 1.47 × 10⁻⁷,
peak pool use 513,689,052 B and peak process RSS 6,873,485,312 B.
The first local run preceded the cache review and passed six cases.
The archive retains the complete run after those changes. Use these
results only for portability.

The local CPU multi-rate selector passed 903 checks. The placement
selector passed 74 checks. CUDA and AMDGPU each passed 12,006
multi-rate and 1,818 recovery checks. A simulated competing CUDA
context verified that the monitor discards an interrupted attempt
and returns only the accepted receipt. These were focused software
tests. The full package suite and hardware in the loop were outside
this qualification. A separate audit of all 146 admissible
comparisons on AMDGPU matched the Julia recorded verdicts. The
independent auditor rejected ten injected inconsistencies covering
training seed, refresh and trial counts, dispersion, p95, selection,
stability, confirmation, missing trials and transfer bytes.

### 6.7d CUDA gate D decision

**Gate D remains open. Stop this series at advisory placement.**
Every matrix was faster than its matched exhaustive process.
The fresh starts passed 21, 20 and 16 of 22 cases. Only the first
warm repeat passed all 22. Five of six passes missed the absolute
median requirement. Two had p95 ranking inversions outside the
allowed margin. Keep explicit placements, including the gate C
configurations, and the untuned control available. Do not start
gate E or change package defaults.

The [six passes](benchmarks/results/platform/2026-12-26-calibration-reuse/matrix.csv) use 97 distinct placements and 146
admitted comparisons per pass. Errors and regret in the following
table are the worst percentages across both budgets. Each link
leads to the case-level evidence. All 24 evaluations of the newly
held-out 88² and 104² cases passed.

| Pair | Process | Cases | Median error | p95 error | Regret | Significant p95 inversions |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 1 | [Empty cache](benchmarks/results/platform/2026-12-26-calibration-reuse/audit1/coverage.csv) | 21/22 | 10.23 | 13.61 | 3.45 | 0 |
| 1 | [Warm](benchmarks/results/platform/2026-12-26-calibration-reuse/audit1-warm/coverage.csv) | 22/22 | 9.85 | 14.00 | 3.21 | 0 |
| 2 | [Disk hit](benchmarks/results/platform/2026-12-26-calibration-reuse/audit2/coverage.csv) | 20/22 | 10.43 | 12.20 | 3.19 | 1 |
| 2 | [Warm](benchmarks/results/platform/2026-12-26-calibration-reuse/audit2-warm/coverage.csv) | 20/22 | 10.11 | 14.02 | 3.30 | 0 |
| 3 | [Disk hit](benchmarks/results/platform/2026-12-26-calibration-reuse/audit3/coverage.csv) | 16/22 | 11.96 | 13.86 | 3.24 | 4 |
| 3 | [Warm](benchmarks/results/platform/2026-12-26-calibration-reuse/audit3-warm/coverage.csv) | 19/22 | 11.01 | 13.82 | 3.26 | 0 |

- **MR-96 · Control stability, qualified for this matrix.** All
  132 controls stabilized. Of those, 129 used ten warmups, two
  used fifteen and one used twenty. The first five and last five
  independent measurement medians differed by 0.38% to 1.00%
  on average across the 18 feedback cases per pass. Mean absolute
  error for the feedback control was 0.96%, 1.88% and 2.24% across
  fresh processes. Restricted to the original 14 feedback cases,
  these errors were 1.15%, 1.74% and 2.74% compared with 7.22%
  on first use in 6.6. Order and the measurement protocol changed.
  The measurements support this procedure on the tested host but
  do not isolate a clock or compilation effect.
- **MR-97 · Camera prediction, failed.** The 128² camera pair
  failed the 10% median limit in five passes. In the first
  [forecast](benchmarks/results/platform/2026-12-26-calibration-reuse/plan1/forecasts.csv), the device estimate was
  13.240 ms, made up of a 7.069 ms feedback control and 6.171 ms
  of isolated camera costs. The same placement measured 13.456 ms
  on the [shortlist](benchmarks/results/platform/2026-12-26-calibration-reuse/plan1/shortlist/readers.csv) and 14.748 ms
  in the [independent exhaustive process](benchmarks/results/platform/2026-12-26-calibration-reuse/oracle1/readers.csv).
  Across the six passes the shortlist measured 13.344–13.520 ms,
  the exhaustive process 14.633–14.755 ms. Different co-resident
  alternatives and different replay order are plausible contributors.
  This experiment cannot attribute the difference to either.
  Preserve the independent comparison and the failed verdicts.
- **MR-98 · Ordering, failed.** In [pair two](benchmarks/results/platform/2026-12-26-calibration-reuse/audit2/checks.csv)
  with the exact-fit cut at 64² native, host overlap was predicted
  to have lower p95 than host science alone, 7.704 versus 7.766 ms.
  The actual p95 values were 8.406 and 7.780 ms. The event path
  won and had zero median regret. In [pair three](benchmarks/results/platform/2026-12-26-calibration-reuse/audit3/checks.csv)
  there were three significant p95 inversions at 64² native and
  one at 64² with two additional sensors. No pass reversed a
  significant median pair. All 120 promoted budget choices met the
  5% median and p95 margins in both qualification and exhaustive
  runs. Neither low regret nor accurate individual p95 forecasts
  replaces the ranking check.

### Cost of the CUDA decision

All six passes retained 33 of 97 placements, a 66.0% reduction
with at least 50% fewer in every case. Each pass measured 1,353
shortlist trajectories versus 3,977 exhaustive, including trial
zero. Charge 682–692 additional complete training trajectories
per pass. The initial calibration also measured 810 optical
prefixes including warmups, and 800 reader and copy samples plus
their warmups. All 110 hits matched the persisted probe evidence.
They skipped both types of short probe, kept fresh controls and
verified the shortlist. No cached owner or control latency was used.

Times below are seconds. Calibration and shortlist are individual
components of total matrix time. The [process totals](benchmarks/results/platform/2026-12-26-calibration-reuse/processes.csv)
combine both passes with launch, imports and shutdown. Each
exhaustive process is separate from its matched planner process.

| Pair | Start | Calibration | Shortlist | Total matrix | Exhaustive | Saving |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 1 | Empty | 49.339 | 25.468 | 80.905 | 109.188 | 25.9% |
| 1 | Warm | 12.835 | 23.497 | 37.699 | 75.779 | 50.3% |
| 2 | Disk | 32.628 | 25.943 | 64.618 | 105.643 | 38.8% |
| 2 | Warm | 12.262 | 22.321 | 35.919 | 73.313 | 51.0% |
| 3 | Disk | 32.656 | 25.911 | 64.619 | 105.626 | 38.8% |
| 3 | Warm | 12.344 | 22.331 | 36.018 | 73.903 | 51.3% |

**MR-99 · Cost, partial.** The 25% warm saving target passed.
The target of less than 30 seconds for initial calibration did
not. On just the original 18 cases in pair one, calibration took
45.062 s on first use and 10.164 s on reuse, compared with
49.612 and 19.553 s in 6.6. The two fresh restarts still spent
about 19 s each in compilation within calibration. Compare the
expected total execution savings with the setup cost across the
intended campaign. Both matched processes used the optional workload.
The common one-time build is outside the savings calculation.

All six passes reported zero warmed clock-only heap bytes.
Maximum recorded device pool use was 667.94 MiB, process RSS
2,781,466,048 B and relative image error 3.55 × 10⁻⁷. The limits
remain 8 GiB each and 8 × 10⁻⁴. Pool counters exclude some native
allocations. The process monitor saw no competing CUDA PID. These
measurements concern unpaced, single-host software replay.

### AOS 0.7 preparation and REVOLT validation

The [0.7 migration](README.md#upgrading-to-07) changes construction of
optical plans and owners. The scheduler policy and numerical methods are
unchanged. This check covers software replay on the phase 6.7 hardware.
Gate D remains open.

Work started on `codex/phase-6.7` at `db0e1458` in
`~/workspaces/codex/AdaptiveOpticsSim.jl` after confirming that it
contained `origin/main` at `7825a431`. The untracked FFT and propagation
result directories were left alone. Tested AOS `e6a45f83` with local
PipeWireAORTC 0.10.4 (`ff0fae6d` based on `bdc26077`) and
AdaptiveOpticsSimPipeWireHIL 0.6.6 (`5a048b4` based on `42e1037`).
The companions used clean `codex/aos-07` worktrees under
`~/workspaces/codex/worktrees/`, leaving the original checkouts intact.
These are candidate versions. No registry update was needed for these
tests.

- **MR-100 · Construction.** Before the migration the five built-in
  sensor families admitted field-wise construction of their plans and
  live bindings. The Pyramid plan had already changed arity with the
  addition of the binning strategy. Use `prepare_wfs_optics` for these
  stages and their bundles. Inspect the retained plan through
  `WavefrontSensors.wfs_optics_plan`. Tests check ordinary and explicitly
  parametrized construction and preserve custom front-end dispatch.
- **MR-101 · Other confirmed bypasses.** A raw response plan admitted a
  transition with poles at 2 and the raw owner accepted aliased vectors.
  Direct LiFT adaptation accepted a bare plan without checking a prepared
  owner. A raw pupil plan propagated a negative field scale despite
  rejection during normal preparation. The original calls no longer
  dispatch. The supported physical constructors, model checks, alias
  rejection and numerical paths have dedicated tests. This review
  covered related preparation APIs. It did not classify every exported
  data constructor as an execution entry point.

The tests used Julia 1.13.5. The project's Julia 1.13 minimum excludes
LTS 1.10.14. Run the following CPU selectors with one thread for Julia
and each numerical library. The first group uses normal settings
and the second uses Julia compiler option `-g0` to reduce compiler debug
work. The earlier graph, core and WFS run used the default debug setting
and the existing local environment with AOC 0.18.9. Its stale manifest
warning prompted a fresh resolution with AOC 0.18.10 for the combined
checks. The two groups passed 1,801 and 6,459 checks respectively,
including Aqua. The updated README and API reference examples also ran
successfully.

```bash
julia --startup-file=no --project=. test/ci/run_selected_tests.jl \
    quality prepared-execution-interfaces prepared-optics-ownership \
    interface-conformance wfs-pyramid-bi-o-edge wfs-shack-hartmann wfs-zernike-curvature
julia --startup-file=no --project=. -e \
    'using Pkg; Pkg.test(; julia_args=["-g0"], test_args=ARGS)' \
    algorithm-graphs core-optics wfs-common second-order-response wfs-lift
```

In a fresh copy of the RTC science environment, develop all three
candidates together. In separate modules run the RTC `aos_graph_adapters`
and `external_optical_preparation` tests and HIL
`simulation_optical_preparation` and `row_blocks` tests. All 139
assertions passed and both packages loaded their mutual extensions.
The local AMDGPU multi-rate selector passed all 12,006 checks with
scalar indexing disabled. HIL took part in the CPU compatibility
checks only.

On `rtc`, develop the local RTC candidate in the disposable
`instruments` project before setting the device workload preference.
Use the [package-mode procedure](examples/integrations/multirate/README.md#compare-against-phase-63)
with the same four CPUs (8, 10, 12 and 14), CUDA.jl 6.6.0,
`adaptive-optics-simulations` at `c9add750` and phase 6.2 references.
Verify both candidate source trees against the measured copies. Use
separate fresh and restarted Julia processes for each instrument with
a shared decision directory, a 1,000-loop horizon and 192 MiB of
verification storage per process.

The [candidate](benchmarks/results/platform/2026-12-26-aos-07-revolt/candidate)
retained the same strategies as the
[WFS-only run](benchmarks/results/platform/2026-12-26-aos-07-revolt/wfs)
at `0b9fa291`. Each revision matched the pinned raw pixels, commands,
feedback and pupil OPD over 17 Classic and 21 Copper histories, 7,600
frame intervals per revision. The first history in each process used
SHA-256. Subsequent histories matched the retained bytes. No retry or
repeat search on restart was required. Each recorded quantile matched
the value recomputed from the 200 frame intervals in its history.
For each metric the table gives the median over six warm resets after
a process restart. Search excludes the first control.

| Source | Loop | Strategy | Initial search (s) | Restart search (s) | Frame median / p95 (ms) |
| --- | --- | --- | ---: | ---: | ---: |
| WFS only | Classic | Whole | 2.767 | 0 | 0.3801 / 0.3845 |
| WFS only | Copper | Endpoints | 7.941 | 0 | 3.6703 / 3.6797 |
| Combined | Classic | Whole | 2.778 | 0 | 0.4209 / 0.4280 |
| Combined | Copper | Endpoints | 7.346 | 0 | 3.6865 / 3.7127 |

On the RTX 3080 with scalar indexing disabled, the CUDA Pyramid binning
test passed 19 checks. `test/cuda_second_order_response.jl` passed
822 capture, stream, reset and CPU comparison checks. Running
`MatrixFreeLiFTTests.exercise` with `CuArray` and `CUDABackend()` passed
120 checks across Float32 and Float64 with both padding factors.

**MR-102 · Initial Classic latency finding.** After restart, the combined
candidate exceeded the WFS-only median by 10.7% and p95 by 11.3%. Copper
was within 1% on both measures. To isolate execution from strategy
selection, the [Classic controls](benchmarks/results/platform/2026-12-26-aos-07-revolt/classic)
used separate processes with `cuda_reuse.jl` in `control` mode. Each process
prepared two owners for whole-graph capture with three warm resets each.
There was no search. All 48 additional histories (9,600 frame intervals)
matched the same reference. The table reports the median of the six reset
quantiles per process in execution order.

A used the WFS changes alone. B and C used `e6a45f83` in separate directories.
For C, copy B to a new directory before starting Julia. Both copies had
identical package source, extensions, projects, preferences and device
and instrument manifests with relative AOS paths.

| Process | Installation | Median (ms) | p95 (ms) | p99 (ms) |
| ---: | --- | ---: | ---: | ---: |
| 1 | A | 0.3832 | 0.3879 | 0.4012 |
| 2 | B | 0.4200 | 0.4315 | 0.4573 |
| 3 | B | 0.4174 | 0.4241 | 0.4404 |
| 4 | A | 0.3824 | 0.3893 | 0.4126 |
| 5 | C | 0.3829 | 0.3918 | 0.4169 |
| 6 | C | 0.3826 | 0.3883 | 0.4054 |

Compared in order with the two A runs, B exceeded the 5% margin on
both median (+9.6%, +9.2%) and p95 (+11.2%, +8.9%). C was within 1%
on both measures. The monitor saw no competing CUDA process during
these runs. The [clock samples](benchmarks/results/platform/2026-12-26-aos-07-revolt/classic-telemetry.csv)
cover CPU 8, GPU clocks, utilization and temperature at roughly one-second
intervals. They cannot resolve individual frames. The second installation
ran last, so the experiment leaves installation and time effects
confounded. It does not establish a source-level cause.

This first check left Classic latency open. The [release validation](#aos-07-release-validation)
below repeats the comparison with alternating installations and separates
the CPU controller, graph and transfer costs.

### AOS 0.7 release validation

The pull on `codex/phase-6.7` in `~/workspaces/codex/AdaptiveOpticsSim.jl`
confirmed that `6c526118` included `origin/main` at `7825a431`. The two
pre-existing untracked benchmark directories stayed outside the clean
exports used for testing. PipeWireAORTC 0.10.4 (`ff0fae6d`) and
AdaptiveOpticsSimPipeWireHIL 0.6.6 (`5a048b4`) still include their
respective upstream heads. Only the RTC package participates in these
replays. The [companion checks](#aos-07-preparation-and-revolt-validation)
above apply to the same core and extension sources.

**MR-102 · Classic latency, closed.** The difference followed the installation
on repeated starts of the same source. It was concentrated in the CPU
conversion of the detector image for the controller. The effect was
visible with the CUDA plant removed. The experiment did not establish
which compiler or code placement decision produced the two timings.

- On `rtc`, use two directories A (`aos`) and B (`copy`) with matching
  source, projects and manifests. Use the [package-mode procedure](examples/integrations/multirate/README.md#compare-against-phase-63)
  and the same CPU affinity, horizon, verification budget, instrument
  checkout and references as above. Julia 1.13.5 used four threads, one
  GC thread and single-thread FFTW and BLAS. The Ryzen 9 9950X3D host ran
  Linux 6.12.122. The RTX 3080 used driver 620.70.10, CUDA.jl 6.6.0,
  CUDA 13.5 and cuFFT 12.5.0. The instrument project resolved AOC 0.18.10,
  FilterGraphs 0.12.1 and FilterGraphAlgorithms 0.14.1.
- Run fresh Classic A then B, restart B then A. Run fresh and restarted
  Copper on A. Use a separate decision directory per installation. Repeat
  after changing the conversion with fresh caches and reverse the Classic
  order to BAAB. Every process starts with an idle GPU. Keep the
  [stage diagnostic](examples/integrations/multirate/cuda/classic_latency.jl)
  in separate processes. The [monitor](benchmarks/results/platform/2026-12-26-aos-07-release/monitor.csv)
  sampled CPU, clocks, power and temperature about once per second.
  No competing CUDA PID was observed. These are unpaced closed-loop
  measurements with one frame in flight.

The [before](benchmarks/results/platform/2026-12-26-aos-07-release/before)
and [after](benchmarks/results/platform/2026-12-26-aos-07-release/after)
runs used `6c526118` and the conversion in `c3ba2e3a`. The package
source and extensions were identical. Classic selected whole capture
and Copper selected fused endpoints throughout. All 110 histories
(22,000 frame intervals) matched the phase 6.2 raw pixels, commands,
feedback and pupil OPD. Each process verified the first history by
SHA-256 and the remainder byte for byte. Neither revision retried
or searched after restart. The final 36 warm resets each allocated
51,200 Julia heap bytes per 200 frames with no recorded GC. Peak reported
device pool usage was 2,085.58 MiB before and 1,554.03 MiB after.
Native allocations outside the pool are excluded.

Recompute the median and nearest-rank p95 for each set of 200 consecutive
intervals. Each table cell gives the median of six warm reset measurements
in one process. Fresh means a process with an empty decision cache.
Restart means a new process reading its own installation's saved decision.
Times are milliseconds per frame.

| Loop | Process | Previous median / p95 | Revised median / p95 | Median change | p95 change |
| --- | --- | ---: | ---: | ---: | ---: |
| Classic A | Fresh | 0.3818 / 0.3892 | 0.3401 / 0.3447 | −10.91% | −11.43% |
| Classic A | Restart | 0.3838 / 0.4003 | 0.3390 / 0.3431 | −11.66% | −14.28% |
| Classic B | Fresh | 0.4176 / 0.4210 | 0.3387 / 0.3426 | −18.89% | −18.62% |
| Classic B | Restart | 0.4161 / 0.4212 | 0.3406 / 0.3468 | −18.15% | −17.66% |
| Copper A | Fresh | 3.6750 / 3.6861 | 3.6761 / 3.6870 | +0.03% | +0.03% |
| Copper A | Restart | 3.6680 / 3.6866 | 3.6757 / 3.6840 | +0.21% | −0.07% |

Initial search excluding the first control cost 2.86 and 2.77 s for
Classic A and B before, 2.87 and 3.01 s after. Copper cost 7.19 and
7.04 s. The revised restarts took 42.24, 44.43 and 39.89 s respectively
from script entry through the first selected history. Fresh processes
had different package compilation histories. These tests establish no
startup improvement.

#### Separating the plant and the CPU controller

The [diagnostic](benchmarks/results/platform/2026-12-26-aos-07-release/diagnostics)
in `752233f1` alternates complete ordinary and instrumented histories on the
same resettable plant, excluding trial zero. The stage timers changed
the median by at most 0.9 µs across the four comparisons. For each
stage below, pool the 800 timed frames per process. Values are host
elapsed medians in µs. The graph wait includes device completion.
Individual medians need not sum to the frame median.

| Stage | Previous A | Previous B | Revised A | Revised B |
| --- | ---: | ---: | ---: | ---: |
| Command upload | 2.06 | 2.17 | 2.13 | 2.04 |
| Graph submission | 3.23 | 3.22 | 3.20 | 3.25 |
| Graph wait | 150.66 | 150.58 | 145.02 | 140.07 |
| Detector download | 43.05 | 43.28 | 42.88 | 43.05 |
| CPU conversion and control | 154.72 | 189.85 | 113.18 | 112.98 |
| Host history copies | 3.90 | 4.51 | 3.83 | 3.87 |
| Pupil download | 22.37 | 22.80 | 22.36 | 22.27 |

The 35.13 µs CPU difference accounts for most of the original 36.82 µs
ordinary frame difference. A separate [CUPTI pass](benchmarks/results/platform/2026-12-26-aos-07-release/activity)
over frames 9–20 recorded 288 kernels on one stream in every process.
Original device busy time was 1.818 and 1.813 ms over the 12 frames.
The later traces measured 1.664 and 1.650 ms with higher sampled GPU
clocks during the diagnostic. Keep these profiles separate from the
unprofiled release comparison. They do not establish a GPU speedup.

For the [CPU isolation test](benchmarks/results/platform/2026-12-26-aos-07-release/controller),
save each Float32 detector image from a complete digest-verified Classic
replay. Reset the controller and feedback for each pass. Feed all 200
images in order and compare every raw image, command and feedback with
the original. In six alternating passes per variant after warmup, the
unmodified controller call took 154.15 and 188.73 µs at the median.
Julia CPU sampling attributed 572 and 947 samples to the conversion
broadcast, versus 1,059 and 1,058 in scheduled processing. Splitting
the call to insert timers changed the slow path itself. Those timings
alone cannot explain the gap. Replacing the broadcast with an ordinary
checked scalar loop gave 165.49 and 165.30 µs. Checking the range first
then converting gave 110.52 and 110.25 µs. Every variant produced the
same outputs.

**Disposition.** The [REVOLT example](examples/integrations/multirate/instruments/src/loop.jl)
rounds private Float32 detector samples to nearest with ties to even
and checks the rounded range before storing UInt16 pixels. Only the
owning task can change these buffers. An invalid sample or other array
type takes the original checked conversion. No device kernel, control
law, scheduler or package API changed. The revised Classic fresh and
restart medians agree across installations within 0.5% and the p95s
within 1.1%. All six comparisons passed the 5% regression limits.
Close MR-102 for these fixtures and this host. Gate D remains open for
automatic heterogeneous placement.

#### Release checks

The [release runbook](docs/release-validation-runbook.md) used clean
exports on `rtc-devel` and `rtc`. The tested core and extensions match
`f48049db` byte for byte. The full package run included the new kernel
test in `df2b3f26`. The example and diagnostic have separate entry
points. The updated example was exercised on both hosts.

- **MR-103 · Kernel coverage, closed.** The original `Pkg.test()` stopped
  after 1,405 passes and one failure in the KernelAbstractions CPU
  inventory. The 64×64 Pyramid kernel lacked a classification. The new
  CPU test executes it on a rectangular grid of six tiles. It checks
  the exact fold order against a scalar reference, demonstrates that
  reversing the order changes the result and poisons every output.
  All 1,408 checks in that group passed on the rerun.
- **CPU.** With Julia 1.13.5 and one thread for Julia and each numerical
  library, `julia --project=. --startup-file=no -e 'using Pkg; Pkg.test()'`
  completed all 57 selectors in 21 min 46 s. It reported 19,016 passes
  and two expected skips for the optional GPU packages outside the CPU
  environment. All 12 tutorials in `scripts/run_core_examples.sh` passed.
  With `JULIA_NUM_THREADS=4`, the `algorithm-graphs` selector passed
  4,503 checks, including the 15 threaded tiled Pyramid checks.
- **REVOLT.** From the `instruments` project, use four Julia threads
  with `runtests.jl` and `test_reference_cache.jl`, passing the pinned
  checkout root to each. All 147 checks passed, including both CPU
  loops, fresh and rejected references, and the detector conversion.
  The latter covers every UInt16 code, half ties, invalid samples,
  nonfinite values, distinct shapes, the generic path and zero warmed
  allocation. A separate `--check-bounds=yes` run passed 33 differential
  checks against Julia's checked rounding. These covered the half ties
  from −0.5 through 65,534.5, adjacent in-range Float32 samples and
  rejection of invalid values at multiple frame positions.
- **AMDGPU.** `test/runtests_amdgpu.jl` passed 4,048 checks on the Radeon
  680M (gfx1030) with AMDGPU 2.13.1 and artifact HIP 7.17.26434.
- **MR-104 · CUDA test dependency, closed.** After restoring the tracked
  GPU builder helper omitted from the first temporary export, the clean
  test project failed at `test/cuda/graph_fft.jl:4`. Four CUDA FFT tests
  import FFTW for CPU references. Declaring it directly in
  `test/cuda/Project.toml` (`f48049db`) allowed the existing FFTW 1.10.0
  to load without changing the resolved versions. The final run on
  `rtc` used CUDA.jl 6.6.0 with scalar indexing disabled. In separate
  Julia processes, `test/runtests_cuda.jl` passed 6,442 checks,
  `test/cuda_prepared_multiplication_capture.jl` passed 272 and
  `test/cuda_ingaas_graph_capture.jl` passed 77. Use the full checkout
  for this gate, including `scripts/gpu_builder_contract.jl` and the
  benchmark support files and fixtures.

#### Release decision

The local checks support merging and releasing AOS 0.7.0 with the two
companion updates. The conversion change is confined to the REVOLT
application. Existing applications must still follow the
[0.7 API migration](README.md#upgrading-to-07). Keep placement advisory.
The three proposed release tags were unused at review time. Coordinate
registration of PipeWireAORTC 0.10.4 and AdaptiveOpticsSimPipeWireHIL
0.6.6 with AOS, then verify the combined install from the registry.
The tests used local candidates. No hosted CI or live PipeWire session
was run. The HIL software checks do not qualify physical hardware or
fixed-rate real-time performance.
