# Multi-rate simulation with prepared AOS graphs

**Design, CPU integration and AMDGPU validation · 2026-12-24 · AdaptiveOpticsSim.jl**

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
adds opt-in ordering by measured remaining work. CUDA qualification
remains open until rtc is available.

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

### Optional scaling

The CPU reference needs no new core dependency. Use the optional
[Proper factory](src/algorithm_graphs/nodes/proper_node.jl) for prescriptions
requiring it. The RTC fixture can call FilterGraphs directly. Loading the
existing AOS FilterGraphs extension additionally requires FGA and Proper.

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

The [device selector and benchmark](examples/integrations/multirate/README.md#synchronous-amdgpu-plant)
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
| [Dagger.jl](https://juliaparallel.org/Dagger.jl/stable/scheduler-internals/) | Its dynamic scheduler considers eligible processors, estimated data movement and wait costs. Compatible workers can steal queued tasks. This is relevant to variable-duration or distributed workloads. |
| [PipeWire](https://docs.pipewire.org/page_scheduling.html) | A driver initiates the cycle. Nodes signal their targets as they finish. A target becomes runnable when its own pending dependencies reach zero. A separate unrelated branch need not delay it. |

These are design comparisons. No cross-runtime timing comparison was made.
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
Phase 5.3 uses no measured costs. Placement across devices, distributed
execution and hybrid numerical teams remain later experiments.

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
