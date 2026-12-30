# Runtime Dataflow Guide

Status: active

## Purpose

This guide describes the maintained execution and ownership model.
`AdaptiveOpticsSim.AlgorithmGraphs` is the complete-frame composition boundary.
It schedules AOS-native graph-node adapters while direct Julia code remains the
unrestricted scripting interface.

For package structure, see
[`maintainer-architecture.md`](maintainer-architecture.md).

## Ownership Layers

The runtime distinguishes six roles:

1. Cold definitions describe stable identities, optical topology, acquisition
   topology, command schemas, timing policies, and model choices.
2. Run-immutable plans describe validated numerical or physical execution,
   including mappings, coefficients, compatibility, and backend requirements.
3. Persistent mutable state has a single writer and affects later scientific
   results. It includes atmosphere evolution, detector persistence, graph
   delays, and explicit RNG state. RTC controller state belongs to its RTC
   owner.
4. Replaceable workspaces own scratch and execution resources. Recreating one
   cannot change the deterministic physical trajectory.
5. Products are explicit caller-visible values such as a `PupilFunction`,
   `IntensityMap`, `WFSObservation`, `WFSMeasurement`, or
   detector frames, or graph outputs; they are not scratch.
6. A prepared execution owner validates and binds the exact concrete plan,
   state, workspace, products, and backend/device/context for one writer.

Preparation may construct all six run-owned roles, but construction time does
not make every result a plan. Likewise, mutability alone does not distinguish
state from workspace: discarding state can change the next result, while a
workspace is replaceable without changing the trajectory. Prepared owners enforce final capacity
and armed-state non-growth over FixedSizeArrays.jl fixed-size arrays with
concrete element types, tuples, purpose-built owners, or backend arrays. A
resizable vector is limited to cold construction before sealing. Preparation
does not return a field or collection with stored type `Any`; external input is
normalized into concrete family ownership before execution.

The telescope owns revisioned aperture geometry, intensity reflectivity,
diameter, and spatial sampling. It owns neither a path's mutable OPD or electric
field nor detector cadence, exposure, FFT scratch, or atmosphere model time.

## Complete-Frame Algorithm Graphs

An algorithm graph has a cold definition and one exact prepared owner. Graph
preparation proceeds in three stages:

1. Call `graph_node_ports(Node, config)` for each node and admit its fixed port
   type, shape, scientific schema, role, and layout.
2. Admit the complete topology and startup sparse parameters, derive a fixed
   topological order from direct links, retain graph inputs, and allocate node
   outputs and delayed-link storage.
3. Call `prepare_graph_node` so each adapter constructs one exact execution
   owner from its config, initial props, admitted inputs, outputs, parameters,
   and compute target.

The final stage is necessary for AOS operations whose prepared execution owner
must bind exact plan, state, workspace, product, backend, device, and execution-
context identities. Domain algorithms keep their canonical APIs, such as
`Calibration.combine_basis!`; only the small graph-node adapter knows about
graph ports. RTC algorithms are owned by FilterGraphAlgorithms and FilterGraphs
and are composed in the maintained
[`filter_graph_algorithms` fixture](../examples/integrations/filter_graph_algorithms/).
No binding or allocation occurs in `step_graph!`.

One graph step invokes every node once in the prepared topological order.
Preparation repeatedly selects the earliest declared node whose direct-link
predecessors have been ordered. Disconnected and simultaneously ready nodes
therefore retain declaration order. Direct cycles, including self-links, are
rejected; delayed links do not constrain same-frame order. Node names and exact
port bindings retain their identities when preparation changes execution order.
A direct link exposes its producer's ordered output to its consumer in the same
step. The default uses one retained accelerator stream,
so that dependency is device execution order and requires no host barrier. The
explicit grouped-stream policy may overlap independent nodes, but it admits
only groups whose flattened names equal declaration order and requires every
direct link to cross from an earlier group to a later group. Preparation
validates explicit groups against the original declaration and does not reorder
or repartition them. A delayed link exposes only the value
committed after the preceding successful step. Delayed-link state and the graph
sequence publish only when the current frame's completion is observed. A node
or device failure makes the run fail-stop until an explicit reset; the graph
does not claim graph-wide rollback of outputs already written by earlier nodes.

This executor has one writer and no task, queue, wall-clock pacing, transport,
or dynamic placement policy. `prepare_algorithm_graph` accepts one exact compute
target, defaults to the host, allocates packed column-major node outputs and
delayed storage there, and rejects graph inputs or sparse parameters that are
not native packed storage on that same target. The default and captured
policies retain one device execution context. Grouped execution retains a fixed
number equal to its widest group. `step_graph_async!` submits one frame and
returns a single-use `GraphStepTicket`; `wait_graph_step!` completes the joined
execution, publishes the sequence, and releases all mutable graph storage. The queue
capacity is exactly one because the next frame would otherwise reuse node
state, workspaces, outputs, delayed-link storage, and RNG state that may still
be in flight. Before consuming the ticket, the caller must not read graph
outputs, mutate graph inputs, reset the graph, or submit another frame. The
last three operations are rejected where the graph API can enforce them.

`step_graph!` is the synchronous compatibility surface and is equivalent to an
immediate submission followed by its completion wait. Some admitted nodes have
a necessary host or backend completion boundary and may block during
submission; the asynchronous API removes the graph-boundary barrier but does
not falsely classify every node as nonblocking. Multiple outstanding frames
would require separately owned bounded slots and explicit publication, not an
unbounded task or command queue.

Preparation defaults to `StreamGraphExecution()`. A wide MCAO or MOAO graph may
instead select an explicit bounded schedule:

```julia
execution = GroupedStreamGraphExecution(
    (:guide_star_1, :guide_star_2),
    (:wfs_1, :wfs_2),
    (:tomography,),
)
graph = prepare_algorithm_graph(definition; target, execution)
```

Each argument is one nonempty group. On an accelerator, the widest group
determines how many streams and events preparation retains. Each group waits
for the preceding group to finish. A lane relies on stream ordering for its
own work and waits on events from the other preceding lanes. The primary stream
joins the other final lanes before committing delayed links, so ticket completion
on that stream observes every lane. A failed partial submission drains
all lanes before storage can be reset. The host executes the same grouping
serially and creates no Julia worker tasks.

For a fixed CPU worker count, give the graph a worker budget at preparation.
Set both libraries to one thread **before** constructing optical plans.

```julia
using AdaptiveOpticsSim.AlgorithmGraphs
using FFTW, LinearAlgebra
FFTW.set_num_threads(1)
BLAS.set_num_threads(1)
graph = prepare_algorithm_graph(definition; execution=ThreadedGraphExecution(2))
step_graph!(graph)
```

The caller and persistent helpers share the worker budget. Select scheduling
when preparing the graph.

- The default `scheduling=:levels` groups nodes by dependency depth.
  Preparation splits wide levels in stable topological order. The caller
  runs the first node in each batch. Every batch joins before the next starts.
- Use `ThreadedGraphExecution(2; scheduling=:ready)` for uneven paths.
  Each node runs once. Completing its last direct input puts it on a
  bounded FIFO queue. For example, with A → C and independent B, C can
  run while B is still active. A consumer of both B and C waits for both.
  Concurrent completions can change the order of independent jobs.
- Use `scheduling=:ranked` when more nodes are ready than workers and
  starting the longer path late can hold up the frame. The scheduler
  prioritizes the largest sum of measured node costs along a remaining
  direct path. Ties use prepared order. Running nodes finish uninterrupted.

Only `:ranked` requires profiling. In this example `make_definition()`
builds a fresh equivalent graph with independent owners on every call.

```julia
definition = make_definition()
profile = AlgorithmGraphs.profile_graph_costs(make_definition, definition; workers=2)
execution = ThreadedGraphExecution(2; scheduling=:ranked, profile)
graph = prepare_algorithm_graph(definition; execution)
step_graph!(graph)
```

Inspect `profile.node_ns` for the warmed medians in nanoseconds. Pass
`cached=profile` to `profile_graph_costs` on the next preparation to reuse
matching costs or profile again on a miss. A stale profile passed directly
to graph preparation is rejected. Discard profiles when representative
data, hidden strategies or library settings change. An adapter whose
configuration contains mutable state must implement
`AlgorithmGraphs.graph_node_cost_key(Node, config)` with an immutable
description of the scientific configuration and strategy.

A delayed input reads the prior frame
and adds no same-frame dependency. All workers join during submission,
including for `step_graph_async!`, before delayed writes are committed.

Choose this policy only for synchronous nodes with all dependencies declared.
Share read-only parameters and inputs. Give each node private outputs, scratch,
mutable state and RNG. Avoid nested parallel operators, externally threaded
plans and concurrent calls on the same graph. The policy checks current FFTW
and BLAS settings but cannot inspect prebuilt plans or hidden aliases.
It checks the default Julia pool and, where Linux exposes CPU topology, the
preparing thread's affinity. Reserve physical cores for the run yourself.

On node failure, all claimed jobs finish. The ready queue stops issuing work
when it records a failure. The earliest failed node in prepared order among
the jobs that ran is reported as `AlgorithmGraphs.ThreadedNodeError` with
its name and captured cause. Earlier mutations can survive. Reset the failed
graph before reuse.

### Measuring a CPU budget

For a long run whose best worker count is unknown, measure complete
steps in an exclusive process. Start with one FFTW and one BLAS thread
and supply a factory with independent mutable state. In this
example the inputs are constant, the graph is stateless and each output
is an array. For a stateful graph, compare against the reference for
the corresponding frame, including the warmup frames.

```julia
using AdaptiveOpticsSim.AlgorithmGraphs: GraphCPUBudget, tune_graph_cpu, with_graph_budget

reference = prepare_algorithm_graph(make_definition())
step_graph!(reference)
expected = map(copy, reference.outputs)
check(graph, budget) = all(map(isapprox, graph.outputs, expected))
candidates = (GraphCPUBudget(), GraphCPUBudget(workers=2),
    GraphCPUBudget(fftw_threads=2), GraphCPUBudget(blas_threads=2))
choice = tune_graph_cpu(make_definition, make_definition(), candidates;
    verify=check, max_cores=2, max_graph_bytes=128 * 1024^2)
with_graph_budget(choice) do
    graph = prepare_algorithm_graph(make_definition(); execution=choice)
    for _ in 1:1000
        step_graph!(graph)
    end
end
```

To tune just the numerical libraries, omit the `candidates` argument
from `tune_graph_cpu` or `replay_graph_cpu!`. A single graph worker
tries all pairs of FFTW and BLAS thread counts drawn from powers of two
and the core limit. For example, `max_cores=6` gives 16 pairs from
`(1, 2, 4, 6)`, including the serial baseline. The libraries must run
in sequence, so each pair reserves the larger of the two counts.
See the [compiled optics example](proper-integration-guide.md#tuning-cpu-propagation).
Pass an explicit tuple for a smaller search or to include graph workers.

Inspect `choice.budget` and `choice.measurements`. Selection uses the
median synchronous step time, with fewer reserved cores and then lower
p95 breaking ties. A combined branch and library team needs both matching
single-layer controls. It must improve the best single-layer median by at
least 5% without increasing p95. A 2 × 2 trial needs four available cores
and four default Julia threads. Combining graph workers with FFTs also
requires `Backends.configure_fftw_threading!(:native)` at process startup.
Use only synchronous nodes that run at most one numerical team at a time.

Each scope temporarily sets global counts and restores both on exit.
Exclude other FFTW and BLAS users, including concurrent simulations.
Prepare fresh FFT plans in the scope and finish every submitted frame
before returning. A changed count on submission stops the graph. Restore
the settings and reset before reuse. The byte cap checks Julia storage
reachable from each prepared graph before stepping and again after
measurement. Budget transient construction, stacks, native plans and
library buffers separately. Validate the chosen policy over an independent
replay before using it for a latency-sensitive workload.

For an opt-in staged search, pass `expected_frames` to `tune_graph_cpu` or
`replay_graph_cpu!`. Count all the frames you expect to run with that choice.
For example, ten identical 200-frame runs justify `expected_frames=2000`.
Omit it to test every candidate. A short single run may cost less with
an existing profile or a fixed policy.

Staging measures serial execution first, then tries wider numerical teams
before graph teams. It uses the measured critical path for graph workers
and the median of the last three warmups for a pilot. A challenger needs
enough projected savings over the horizon to cover the remaining trial
steps. This estimate excludes future setup cost and can miss a faster
team. A combined team also needs both separate controls to have completed
confirmation. Only confirmed candidates enter the usual median and p95
comparison. Use at least three warmups and keep the verifier valid for
every frame, including pilots that stop early.

### Reusing a validated CPU decision

Use `AlgorithmGraphs.replay_graph_cpu!` when a repeatable private trajectory
and a full serial reference are available. It can reuse a successful budget
and ranked costs across Julia processes. The graph, controller and random
state start fresh on every attempt. For the stateless example above,
`check` can also check every frame of the run.

```julia
using AdaptiveOpticsSim.AlgorithmGraphs: replay_graph_cpu!

result = replay_graph_cpu!(make_definition, make_definition(), candidates;
        prepare_verify=() -> check, frames=1000, workload_key="constant-input-v1",
        cache_dir=cache_directory, max_cores=2, max_graph_bytes=128 * 1024^2) do graph, budget
    valid = true
    for _ in 1:1000
        step_graph!(graph)
        valid &= check(graph, budget)
    end
    return valid
end
```

Supply a trusted local `cache_directory` with one writer. The nonempty
`workload_key` must identify data, calibration, implementation revisions,
seeds, planning settings and reference policy beyond the adapter cost
keys. Change it when these change. The cache also matches the graph,
machine, Julia and library environment, affinity, ordered candidates,
search settings, resource limits and frame count. It stores a candidate
index and integer node times. Removing a record forces a search.
For staged replay the expected total must cover at least this trajectory.
A different `expected_frames` value starts a separate decision record.

On a miss, `prepare_verify()` builds the short search verifier. On every
attempt, the callback must execute all requested steps, check the
corresponding serial history and return a Boolean. A numerical rejection
of a nonserial team retries once with a fresh serial graph. Treat output
as private until successful return. Construct a new controller in the
callback and overwrite all results on retry. Exceptions, incomplete
trajectories and a failed serial check abort the operation. Inspect
`result.cache_hit`, `result.rejected` and the final `result.budget`.

FFTW wisdom is separate process-wide state. Import the trusted planning
data before preparing the reference, check its products and keep the
worker policy and numerical libraries exclusive throughout. The
[REVOLT example](../examples/integrations/multirate/instruments/replay.jl)
compares the entire seeded feedback history, including scheduled
detector inputs and constraint returns.

For identical seeded inputs, the [restart example](../examples/integrations/multirate/instruments/restart.jl)
can replace the in-memory serial history with per-exposure fingerprints.
It restores serial and optimized planning data separately. The application
owns the reference key and checks every scheduled output even when both
caches match. Keep a direct serial generator for new inputs and diagnosis.
Use an exclusive process because the example clears global FFTW wisdom.

For multiple runs in that process, the [REVOLT application](../examples/integrations/multirate/README.md#reusing-a-verified-revolt-history)
can retain one private history within a byte limit. A fresh reader first
checks all fingerprints. Later runs compare the same four products byte
for byte on every exposure. Each run rebuilds the plant and controller.
The application also offers an opt-in precompile workload. Neither facility
changes graph scheduling, thread admission or the validation contract.

### Graph diagnostics

The qualified `AlgorithmGraphs` API can inspect an idle graph. All collection
and output below the loop are cold operations. Use the same single writer
that submits and retires frames.

```julia
import AdaptiveOpticsSim.AlgorithmGraphs as AG

graph = AG.prepare_algorithm_graph(definition; trace_frames=2)
report = AG.graph_execution_report(graph)
AG.step_graph!(graph)
AG.step_graph!(graph)
trace = AG.graph_trace(graph; model_ns=(2_000_000, 4_000_000))
events = AG.graph_timeline(trace)
open("graph.dot", "w") do io
    AG.write_graph_dot(io, report)
end
AG.reset_graph_trace!(graph)
```

A report works with tracing disabled. It lists direct and one-frame delayed
edges, their logical sizes, execution order, lane count, capture capability
per owner, selected policy and any bound CPU budget. Node depth starts at
one. Only direct dependencies constrain the same-frame critical path.
A frozen profile supplies median costs in nanoseconds. Otherwise ranks
count nodes. The parallelism bound is an upper bound from the longest chain.
A capture-safe owner still needs a supported target and compatible peers.
Julia-reachable storage excludes native plans and device pools.

Pass a caller-owned `AG.GraphCPUDiagnostics()` as `diagnostics` to
`AG.tune_graph_cpu` or `AG.replay_graph_cpu!`. Inspect `decisions` for
each budget's screening reason, incumbent, estimate, pilot and confirmed
measurement where available. The lookup distinguishes a hit, a missing
key and an invalid record. It cannot infer which part of a missing
identity changed. Check `rejected` and `selected` after replay. Supply
`trace_frames` to trace only the replay, then snapshot inside the callback.

A positive capacity reserves a fixed prefix of submissions, including
failures. Excess submissions increment `dropped`. Trace reset preserves
scientific state. Graph reset preserves trace history. CPU stream and
threaded slots contain monotonic host nanoseconds. Ready means admission
by the chosen policy, including batch barriers. Lane numbers identify
logical workers. A zero timestamp marks an unreached stage. Grouped and
device paths expose frame boundaries. `device_ns` is available for timed
HIP and CUDA stream events after the normal wait. It has no host timestamp origin.
The optional model timestamps come from the caller, one per retained frame.
Serialize `events` with a JSON writer for Perfetto outside the loop.
Graphviz draws delayed links dashed.

Edge totals count logical payloads of successfully published retained
frames. Direct edges share or defer products. Delayed links copy into
prior-state storage. Explicit `copyto_graph_input!` submissions count over
the whole trace lifetime. None of these counters measures physical bus
traffic or internal copies within an adapter.

### Accelerator capture

An accelerator application may separately select `CapturedGraphExecution()`.
That policy records each complete graph step as one native CUDA Graph or HIP
Graph executable. Every node owner must qualify, and the recorded operation
contains the ordered node sequence followed by delayed-link commits. There is
no direct-stream fallback inside a captured graph, and captured and grouped
execution are distinct policies. Dynamic values remain in fixed device
buffers, while evolving state needed during replay must also remain
device-resident.

`graph_node_capture_capability` defaults to unsupported. An adapter may return
`GraphNodeCaptureSafe()` only when its enqueue path has fixed array identities,
keeps all evolving replay state on the device, does not mutate scientific host
state, and records no dynamic execution-storage allocation, synchronization,
device-result query, or GPU host callback. Julia compilation, backend
recording, and native graph instantiation are cold preparation work; replay
launches the retained native executable. AMDGPU therefore uses its blocking,
allocation-light completion wait only for captured execution; ordinary stream
execution retains HostCall-compatible synchronization. The maintained built-in
qualification covers finite multilayer atmosphere evolution, coordinate and
regular-grid Gaussian DM evaluation, pupil-OPD composition, diffractive
Shack-Hartmann rate formation, both maintained Pyramid modulation strategies,
and qualified complete-frame CCD, CMOS, and EMCCD acquisition.
Coordinate-Gaussian capture currently requires the built-in linear-static
actuator response. Captured atmosphere motion and random draws advance
device-resident state during replay and publish matching host state only after
successful completion. `captured_graph_node_count` reports the number of nodes
in the captured step; requesting capture when any node is unsupported fails
during preparation rather than silently changing policy. Downstream instrument
packages qualify their complete graphs independently from these node-family
claims.

Dense and measured influence-matrix DM nodes also qualify for capture with the
built-in linear-static, clipping, and actuator-health stages or their static
compositions. Preparation retains the multiplication coefficients for replay.
Stateful or custom actuator stages need separate qualification. Complete
instrument capture still requires a downstream whole-graph check.

One graph may still connect port formats with different element types where a
node explicitly declares that conversion. Exact target ownership does not
impose one graph-wide numeric type. Host/device movement remains an explicit
application or prepared-handoff operation; the graph never inserts a fallback
or transfer. Runtime scalar-prop transactions and live sparse-parameter
replacement likewise remain open graph-host work rather than implied
capabilities.

Optional companion packages may bind a specialized prepared owner after graph
storage admission. The `AdaptiveOpticsProperHIL.jl` companion uses that seam to
bind one complete-frame Proper prescription directly to the admitted pupil-OPD,
pupil-amplitude, and output arrays while retaining adapter random state and
prescription scratch separately. Its focused CPU, AMDGPU, and CUDA tests
qualify that narrow exact-target execution path. They do not add an acquisition
clock, asynchronous WFS/science concurrency, or a PipeWire Julia host to this
executor.

### External-RTC Lockstep Boundary

`prepare_graph_hil_boundary` wraps one unstepped prepared graph without
changing its topology or scientific owners. It snapshots the initial graph
commands for reset and binds distinct host `Array` exchange buffers: a
caller-readable completed frame and caller-writable command responses. For an
accelerator graph, these buffers are the explicit GPU-to-CPU and CPU-to-GPU
boundary; each copy completes in the graph's retained device context before
the operation returns.

Once bound, the lockstep boundary is the graph's execution owner. Application
code must not call `step_graph!` on that graph or mutate the original exact
command-input array. Transport code writes only `hil_command_buffer`; the
boundary validates and adopts it at the serialized frame boundary.

The serialized application loop is:

```julia
boundary = prepare_graph_hil_boundary(
    graph;
    command_input=:dm_command,
    frame_output=:wfs_frame,
)

sequence = step_hil_frame!(boundary)
publish_frame!(transport, sequence, hil_frame_buffer(boundary))
receive_command!(
    transport,
    sequence,
    hil_command_buffer(boundary),
)
adopt_hil_command!(boundary, sequence)
```

For a graph with several command inputs, pass a tuple of 1 to 16 unique port
names, such as `command_input=(:dm_command, :tiptilt_command, :offload_command)`.
`hil_command_buffer(boundary)` then returns a `NamedTuple` with these names and
one host `Array` per input. Commands can have different shapes and floating-point
types. To supply the arrays, pass `command_buffer=(dm_command=dm_buffer,
tiptilt_command=tiptilt_buffer, offload_command=offload_buffer)` with the same
names and order. The single-`Symbol` form continues to return one `Array`.
All graph command inputs, the graph frame, and the exchange arrays must have
distinct storage. Every command is checked for finite values before any graph
input changes; one `adopt_hil_command!` call adopts the complete response under
the outstanding frame sequence. The next frame waits for adoption or an explicit
`discard_hil_command!` for that sequence. Discard keeps the active command and
leaves the host exchange buffers untouched.

The sequence-zero command already present in the graph produces frame one.
Command `n` is a response to frame `n` and becomes active only for frame
`n + 1`. The boundary rejects missing, stale, skipped, non-`UInt64`, and
nonfinite command responses before mutating the graph command. It stops after
an execution or target-copy failure because either graph products or the
active command may then be partial. `reset_hil_boundary!` restores the
snapshotted initial command and graph sequence. When a model-time driver is
used through `step_hil_frame_at!`, reset both owners with
`reset_hil_boundary!(boundary, driver)`.

### Exposures under a held calibration probe

Use `PreparedGraphCalibrationBoundary` when several complete exposures must use
one adopted command:

```julia
boundary = prepare_graph_calibration_boundary(
    graph;
    command_input=:dm_command,
    frame_output=:wfs_frame,
)
receive_probe!(transport, hil_command_buffer(boundary))
adopt_hil_probe!(boundary, UInt64(7))

first = step_hil_exposure_at!(boundary, driver)
publish_exposure!(transport, first, hil_frame_buffer(boundary))
# Finish consuming the first frame before requesting another exposure.
second = step_hil_exposure_at!(boundary, driver)
publish_exposure!(transport, second, hil_frame_buffer(boundary))
```

Probe identifiers are positive, strictly advancing `UInt64` values independent
of graph exposure sequences. Adoption validates the complete command and
finishes its host-to-target copy before returning. Each exposure advances the
graph and optional model-time driver exactly once. Writing the host command
buffer alone does not change the held probe; transport completion, settling,
exposure duration, and response aggregation belong to the caller. Reset restores
the initial command and both sequences, and requires another explicit probe
adoption. Execution or copy failure stops the boundary until reset.

The complete-frame InGaAs graph node consumes a cell-integrated photon-rate
frame on an explicit metric pixel grid and declares an integrated spectral
channel. Its acquisition model is separate from the optional upstream pixel-MTF
node. A calibrated frequency response must use the same pixel-coordinate
convention as the image sampling. Non-null persistence or nonlinearity remains
on stream execution; InGaAs capture is limited to its admitted full-frame
null-model path. Neither node supplies camera calibration.

### Fully declared HIL reference systems

The maintained SHWFS and Pyramid HIL reference systems validate external-RTC
integration without depending on unmeasured instrument calibration. They share
one explicit 25-command analytic Gaussian deformable mirror, accept a complete
caller-owned uncompensated pupil OPD in metres, and publish a complete detector
frame through `PreparedGraphHILBoundary`. Their parameters are AOS validation
choices; neither system is an instrument profile.

[`shack_hartmann_hil_reference.yaml`](../examples/graphs/shack_hartmann_hil_reference.yaml)
publishes a noiseless 64-by-64 CCD frame. [`pyramid_hil_reference.yaml`](../examples/graphs/pyramid_hil_reference.yaml)
publishes a noiseless 36-by-36 four-pupil EMCCD frame. AOS built-in graph
execution stops at these detector frames; use the maintained
[`filter_graph_algorithms` fixture](../examples/integrations/filter_graph_algorithms/)
for the Shack–Hartmann and Pyramid FGA estimator and RTC compositions. The helper in
[`hil_reference_systems.jl`](../examples/support/hil_reference_systems.jl)
owns the exact analytic actuator coordinates, SHWFS valid-lenslet rule, graph
selection, and preparation recipe.

The current integration matrix is deliberately small:

| WFS | Detector response | Controller boundary | Evidence | Status |
|---|---|---|---|---|
| Shack–Hartmann | Deterministic, noiseless CCD | FGA lockstep reference controller | [`filter_graph_algorithms`](../examples/integrations/filter_graph_algorithms/) interaction-matrix and convergence tests | covered |
| Pyramid | Deterministic, noiseless EMCCD | FGA complete-frame S4 plant-to-command path | `algorithm-graphs` complete-frame tests plus the [`filter_graph_algorithms`](../examples/integrations/filter_graph_algorithms/) S4 boundary tests | covered |
| Shack–Hartmann | Deterministic, noiseless CCD | In-process pyRTC oracle | Measured interaction and closed-loop convergence | covered |
| Pyramid | Deterministic, noiseless EMCCD | In-process pyRTC oracle | Measured interaction and closed-loop convergence | covered |
| Shack–Hartmann | Deterministic, noiseless CCD | Native Julia SHM to a pyRTC process | Bidirectional protocol checks, measured interaction, static convergence, evolving-atmosphere PSFs, and on-axis Strehl improvement | covered in lockstep |
| Pyramid | Deterministic, noiseless EMCCD | Native Julia SHM to a pyRTC process | Bidirectional protocol checks, measured interaction, static convergence, evolving-atmosphere PSFs, and on-axis Strehl improvement | covered in lockstep |
| Either | Stochastic detector response | Any external RTC | Statistical closed-loop qualification | gap |

Calibrate an external RTC by applying complete positive and negative commands
through the reference boundary. This measures the interaction matrix in the
same command units and WFS-signal order used by that RTC. Do not substitute an
identity matrix or infer a command scale from an instrument name.

The initial pyRTC integration runs from Julia through PythonCall.jl because AOS
owns graph stepping, frame sequence, and model time. PyJulia/JuliaCall would put
Python in charge of that lifecycle and is not the initial integration
direction. The maintained SHWFS and Pyramid runners share
[`pyrtc_reference_hil.jl`](../examples/integrations/pyrtc/pyrtc_reference_hil.jl),
which uses pyRTC's real `ImageSHM`, `SlopesProcess`, `WavefrontCorrector`, and
`Loop` implementations synchronously. The SHWFS permutation publishes 104
signals from its 64-by-64 lenslet mosaic. The Pyramid permutation publishes 344
signals from four 16-pixel pupils in its 36-by-36 frame. Each permutation
measures its own interaction matrix by push-pull commands, installs it in
pyRTC, injects a disturbance that lies in the declared deformable-mirror span,
and requires the pyRTC command to close the AOS optical loop.

The scientist-facing installation, validation, and execution workflow is in
[`user-guide.md`](user-guide.md#use-aos-with-pyrtc). The in-process oracle uses
the GitHub-installed pyRTC package from the Python interpreter selected by
`JULIA_PYTHONCALL_EXE`.

The live demonstration also publishes `wfc2D`, `aosUncompensatedOpd`,
`aosDmSurfaceOpd`, `aosResidualOpd`, `aosOpenLoopPsf`, and
`aosClosedLoopPsf` as diagnostic-only streams for the official `pyrtc-view`
application. The PSFs are normalized by the exact diffraction-limited peak of
the maintained 750 nm reference science path. They are observations of the
lockstep exchange; they do not participate in graph scheduling or command
adoption.

This is a deterministic integration test, not a real-time transport or latency
claim. The current path copies each AOS frame to a C-contiguous NumPy array and
uses pyRTC's fixed Linux shared-memory stream names. It refuses to start if any
of those names already exist, so stop a live pyRTC system before running it.
External transport, GPU-to-CPU transfer policy, asynchronous pacing, dropped
frames, and deadline behavior remain separate work.

For process separation without embedding Python in Julia,
[`pyrtc_shared_memory.jl`](../examples/integrations/pyrtc/pyrtc_shared_memory.jl)
implements the numeric part of the current Linux pyRTC `ImageSHM` layout with
POSIX shared memory and fixed-shape, non-owning `UnsafeArrays.jl` views. AOS
calls this compatibility contract “v1”; pyRTC does not publish it as a
separately versioned protocol. A stream has a payload segment named `<name>` and
a ten-`Float64` segment named `<name>_meta`. The metadata
records the write count, publication time, byte count, NumPy dtype code, and up
to six dimension slots. The current Julia adapter admits numeric vectors and
matrices, validates that the remaining slots are zero, checks exact segment
sizes and type metadata, and converts matrices explicitly between Julia and
NumPy C order. The creator alone unlinks a stream; every participant closes
its own mappings.

The upstream layout has one overwriteable payload slot and no in-progress
publication marker. The maintained adapter therefore requires one producer and
one outstanding frame in application-level lockstep. The producer writes the
payload before the count and timestamp; the consumer copies into its own
preallocated array and rechecks the metadata. This detects a publication that
changes during a copy, but it cannot make a free-running overwrite race safe.
An asynchronous deployment needs a new versioned protocol with slot ownership
or double buffering. Warmed vector and matrix publication and immediate reads
perform zero Julia heap allocations; this is not a hard-real-time or syscall
claim.

[`pyrtc_process_hil.jl`](../examples/integrations/pyrtc/pyrtc_process_hil.jl)
uses that adapter to create `wfs`, `signal`, `signal2D`, and `wfc` in Julia. A
separate Python worker attaches pyRTC's real `SlopesProcess` and `Loop`, while
Julia retains graph stepping, calibration, atmosphere evolution, science-image
formation, and stream lifetime ownership. The short optional process test first
closes a known static disturbance and then requires both reference sensor paths
to improve the mean on-axis Strehl ratio of an evolving atmosphere. The control
pipe intentionally advances one operation at a time, so this validates process
and data-boundary correctness rather than free-running RTC timing. Instrument
packages reuse this transport contract and own their larger calibration and
acceptance tests.

The user guide also gives the commands for the bidirectional protocol matrix,
the opt-in separate-process test matrices, and the live demonstrations.

The example transport functions above are application placeholders, not AOS
APIs. The boundary deliberately defines no socket, PipeWire buffer, wall-clock
deadline, timeout, last-command hold, queue, or concurrent callback. A direct
Julia script can perform the loop synchronously; an external adapter can map the
same buffers and sequences to its transport lifecycle.

## YAML Algorithm Graph Format

YAML is the maintained human-authored format because it supports comments and
keeps sequences of node and link mappings readable. File loading is provided
by the optional YAML.jl extension, activated with `using YAML`.
`load_algorithm_graph(root::AbstractDict; ...)` also accepts
an already-decoded dictionary, so an application may use its own interchange
decoder and pass the resulting graph through the same schema validation and
node factories. This entry point does not define or maintain another serialized
format. Direct Julia construction remains the unrestricted API for generated
topology, conditional composition, multi-rate orchestration, and other
arrangements that do not fit the static file subset.

The key words **MUST**, **MUST NOT**, **REQUIRED**, **SHOULD**, **SHOULD NOT**,
and **MAY** in the following requirements are to be interpreted as described by
[BCP 14](https://www.rfc-editor.org/info/bcp14) when, and only when, they appear
in all capitals.

- **AOS-GRAPH-FILE-001:** A maintained graph file MUST set
  `schema_version: 1`, MUST have a stable identifier-valued `name`, and MUST
  contain a `nodes` sequence with at least one mapping. A loader MUST reject
  unknown schema versions and unknown fields. A YAML file MUST contain exactly
  one document, with unique keys in each mapping.
- **AOS-GRAPH-FILE-002:** The `nodes` sequence MUST define declaration order.
  Preparation MUST derive a fixed execution order from direct links, selecting
  the earliest declared ready node at each step, and MUST reject direct cycles.
  Delayed links MUST NOT constrain same-step execution order. Each node MUST
  identify an explicitly supplied `type`; the loader MUST NOT evaluate Julia
  source, resolve arbitrary module paths, or mutate a global type registry.
- **AOS-GRAPH-FILE-003:** Each node's `config` mapping MUST contain construction
  and graph-rebuild values. Each node's `props` mapping MAY contain scalar initial
  props but MUST NOT change a node's admitted ports. Version 1 does not define
  live prop transactions.
- **AOS-GRAPH-FILE-004:** Frame inputs, delayed-link initial arrays, sparse
  parameter arrays, and cold node calibration arrays MUST be referenced by
  external binding name. The core
  loader MUST NOT infer FITS or another calibration file format and MUST NOT
  insert an implicit host/device transfer into graph connectivity. Frame inputs,
  links, and sparse parameters MUST retain the native exact-device admission
  checks. Explicit native calibration snapshots and per-device calibration
  preparation MAY perform the transfers declared by their native constructors.
- **AOS-GRAPH-FILE-005:** Endpoints MUST use `node.port` syntax. Direct links,
  delayed links, boundary inputs and outputs, and sparse parameters MUST pass
  the same type, shape, schema, layout, ownership, and connectivity admission
  checks as direct Julia construction.
- **AOS-GRAPH-FILE-006:** `load_algorithm_graph` MUST compile a valid YAML file
  or validated parsed root dictionary into the same concrete
  `AlgorithmGraphDefinition` used by `algorithm_graph`. Parsed dictionaries
  and cold builder vectors MUST NOT survive into the definition or prepared
  execution owner.
- **AOS-GRAPH-FILE-007:** Version 1 is a static, single-rate, complete-frame
  subset. Multi-rate scheduling, conditional topology, generated nodes, and
  physical sub-frame event semantics SHOULD use direct Julia composition
  rather than acquire implicit file semantics.

The version 1 mappings and sequences are:

| Mapping or sequence | Required fields | Meaning |
|---|---|---|
| root | `schema_version`, `name`, `nodes` | Schema and graph identity |
| `nodes` | `name`, `type`, `config` | One node in declaration order; preparation derives execution order; `props` is optional; `type: detector` also requires a `detector` selector; optional `bindings` maps construction roles to external array names |
| `inputs` | `name`, `destination`, `binding` | Caller-owned frame input |
| `outputs` | `name`, `source` | Caller-visible allocated graph output |
| `links` | `source`, `destination` | Same-step direct link |
| `delayed_links` | `source`, `destination`, `initial` | One-successful-step delayed link; `initial` is a binding name |
| `parameters` | `destination`, `binding` | Required startup ndarray sparse parameter |

For example, an AOS YAML graph may describe the optical plant and detector
sequence. Reconstruction, controller recurrence, and VDM/PDM RTC routing are
maintained by
FilterGraphAlgorithms and FilterGraphs. Use the
[`filter_graph_algorithms` fixture](../examples/integrations/filter_graph_algorithms/)
for the complete AOS-plant/FGA-RTC composition.

Use the maintained plant graph files under `examples/graphs/` for AOS-native
optical and detector composition. The application supplies graph bindings and
prepares that plant graph with `load_algorithm_graph`; the RTC graph and its
calibration products are prepared by FGA and FilterGraphs in the maintained
[`filter_graph_algorithms` fixture](../examples/integrations/filter_graph_algorithms/).

The built-in type map currently contains `detector`, `pixel_mtf`,
`deformable_mirror_surface_f32`,
`gaussian_deformable_mirror_surface_f32`,
`grid_gaussian_deformable_mirror_surface_f32`,
`modal_opd_expansion_f32`,
`second_order_response_f32`,
`multilayer_atmosphere_opd_f32`,
`spatial_ao_residual_f32`,
`pupil_opd_composition_f32`,
`pyramid_rate_f32`,
and `shack_hartmann_rate_f32`.
All three mirror types support [temporal response on CPU](api-reference.md#temporal-mirror-graph-configuration).
`merge(builtin_graph_node_types(), companion_types)` creates an explicit larger
map for optional packages such as the Proper companion. Cold factories accept
`(name, config, props)`. Factories that need external calibration arrays may
accept `(name, config, props, bindings)` instead; the loader selects that
signature when applicable. They resolve explicit binding names from the same
caller-supplied named tuple used by inputs and sparse parameters. Cold factories
must convert these bindings into the native node's configuration ownership;
the binding tuple does not become execution state. Detector factories use
`(name, config, props; detector)` with the scientific selector as a keyword.

The `shack_hartmann_rate_f32` node accepts
`detector_sampling: fourier` on CPU, CUDA and AMDGPU. This integrates a
band-limited focal intensity over each detector pixel at the existing
FFT resolution. The native FFT must resolve the full lenslet pupil
autocorrelation, and the requested detector window must fit within one
FFT period. GPU execution uploads the integration weights once and uses
the native intensity stack for the first axis. The second axis writes the
spot cube and detector mosaic together. Streamed and captured execution
use the same kernels. Omit the option to use the default `cell_overlap` method.

For finite frozen-flow layers, `multilayer_atmosphere_opd_f32` accepts
`low_frequency_completion: true`. The native screen spans three pupil
diameters. The optional screen spans 27 native periods. It replaces up to 13 × 13
central native Fourier cells with samples at 27 times finer frequency spacing.
The native screen retains the frequencies outside this band.
Both screens exclude piston and move at the layer's physical wind velocity.
This adds long-wavelength tilt power when the outer scale exceeds the native
screen width. The combined field is still periodic. The default is `false`.

### Layered Fresnel propagation

The default `propagation: geometric` sums layer OPDs in metres. To model
scintillation, set the following fields on `multilayer_atmosphere_opd_f32`
alongside the existing atmosphere, source direction and OPD schema.

```yaml
propagation: fresnel
source_wavelength_m: 8.0e-7
amplitude_schema: pupil-amplitude-f32/1
padding: 2
```

Give the Shack–Hartmann or pyramid rate node the same `amplitude_schema`,
wavelength and physical aperture. Connect `atmosphere.atmosphere_amplitude`
directly to the sensor's `amplitude` input. Keep the usual
`atmosphere_opd` path through the mirror sum to the sensor's `opd` input.
The amplitude already includes the aperture and square root of reflectivity.
The pyramid's complex-field input already carries amplitude and cannot accept
a second amplitude input.

For each direction, a plane wave encounters the highest screen first.
Each layer multiplies the field by exp(i 2π OPD / λ). Each nonzero descent
Δz applies the Fourier transfer exp(−i π λ Δz (fₓ² + fᵧ²)) with spatial
frequencies in cycles per metre. Telescope transmission and any local pupil
phase enter only at reception. A ground-only atmosphere uses the geometric
OPD and static aperture exactly. On the GPU, one kernel per layer interpolates
the native screen and any low-frequency companion, sums their OPDs and
multiplies the field by the resulting phasor. Only the pupil crop needs the
geometric OPD sum for phase recovery. Captured graphs keep the screens,
transfer functions, FFT workspace and pupil products on the selected GPU.

During preparation, AMDGPU checks the scratch sizes reported by rocFFT.
When each native 2-D plan needs a full plane and the one-axis plans need
no scratch, Fresnel and the pyramid sensor use the same tiled transpose.
For each Fresnel drift, the forward FFT leaves the spectrum in (fᵧ, fₓ)
order. The drift multiplies by the transfer function in that order, then
the inverse FFT restores (x, y) and applies the usual 1/(nₓnᵧ) scale once.
Other plan shapes keep the native 2-D transform.

The received phase determines OPD modulo λ. The graph chooses the branch
nearest the geometric OPD sum at each sample. This preserves phase at the
declared wavelength. It cannot recover a unique unwrapped wavefront at
intensity nulls. For another wavelength, propagate the same screens at that
wavelength before applying the mirror OPD. Nonzero Fresnel drifts require
an infinite source. Finite-height propagation needs different sampling.

Graph `padding` is a positive integer width in pupil diameters
(default 2 for Fresnel). It extends the sampled atmosphere at fixed pitch.
Beyond the three-diameter native screen, the same frozen-flow pattern
repeats. Each low-frequency companion repeats at its own physical period.
Increasing the width adds guard samples without adding independent turbulence.
The graph publishes only the central pupil. The standalone
`AtmosphericFieldPropagation` uses its explicit `zero_padding` for both
propagation and output size. Validate the pitch and compare grid widths
for the layer distances and wavelength of interest. Periodic wraparound
can change the received field even when the full grid conserves power.

Fresnel preparation warns for each drift with |Δz| > N Δx² / λ, where N is
the padded width in samples and Δx is the pitch in metres. At this limit
the transfer phase slope at Nyquist spans π radians per frequency bin.
For a layered passband limited to a fraction β of Nyquist, the limit
increases by 1/β. A grid retaining only the DC bin needs no warning.
The check leaves the grid and propagation method unchanged. A smooth beam
can occupy much less than the full band, so compare the complex field on
successively wider grids at fixed pitch to assess convergence.

For example, at 800 nm, 12 km and a 1.22 m pupil sampled at 480 points,
the per-axis displacement λz/(2Δx) at Nyquist is about 1.89 m. A width
of 5 gives 2.44 m of guard on each side. This scale helps choose trial
widths. It does not bound the field error.

The standalone infinite-screen model limits the grid to the current
buffer. Its sampler still wraps a shifted footprint across buffer edges.
Allow margin for direction and wind when selecting the grid.

### Idealized spatial AO residual

`spatial_ao_residual_node` declares an independent simplified facility-AO
residual. It accepts the finite multilayer-atmosphere keywords plus an explicit
`Atmospheres.SpatialAORejection` and `residual_opd_schema` instead of
`atmosphere_opd_schema`. The sole output is `residual_opd` in metres on native
`[x,y]` axes. A downstream physical DM remains a separate node and command path.

The YAML type `spatial_ao_residual_f32` accepts the raw finite-atmosphere fields,
replaces `atmosphere_opd_schema` with `residual_opd_schema`, and additionally
requires `control_cutoff_cycles_per_m` and `residual_amplitude`. No rejection
strength or facility calibration is inferred. Each full 3N×3N periodic layer
screen is filtered before pupil extraction:

```text
φ_res = Re IFFT(H FFT(φ))
H(0) = 0; H(f) = a for 0 < ‖f‖ ≤ f_c; H(f) = 1 above f_c.
```

The dimensionless amplitude fraction `a` lies in [0,1]; its PSD fraction is a².
Physical frequencies use the full screen sampling Δ = telescope_diameter_m/N,
not cycles per array element or per detector pixel. The cutoff must be positive
and no greater than 1/(2Δ). This real-even filter is applied once during
preparation and after each reset, using retained backend FFT workspace. It
adds no per-step FFT or RNG consumption.

This is an instantaneous noiseless spatial model, not a facility fit or temporal
closed loop. Hard-cutoff ringing, finite periodic-screen recurrence and existing
bilinear interpolation remain explicit limitations. Full-screen piston removal
does not remove the mean of each pupil crop. No per-frame RMS normalization is
applied. Ordinary and captured execution require backend parity tests; seeded
random realizations are reproducible on a backend, not promised bit-identical
across backends. A sampled residual does not qualify an instrument's sensor
observability, calibrated operating range, noisy-loop science or deadlines.

**Exposure sampling with moving screens**

The finite multilayer and spatial AO residual nodes accept `sample_at`.
The default `endpoint` renders the end of each source interval. With
`midpoint`, a step over [t, t + Δt) renders the atmosphere at t + Δt/2.
The graph still advances by Δt. For frozen flow the layer displacement is
linear in time. The prepared footprint includes half the wind displacement
to evaluate the midpoint in both ordinary and captured execution.

For five samples in a 10 ms exposure, configure the atmosphere node with
the following fields and set the source period to 2 ms (500 samples/s).

```yaml
atmosphere_step: 0.002
sample_at: midpoint
```

In Julia use `sample_at=:midpoint`. In general, use Δt = exposure duration
divided by the sample count. Choose an exact number of model nanoseconds
per interval. The five states at 1, 3, 5, 7 and 9 ms each contribute
2 ms of **intensity** to the same detector exposure. Submit each interval
at its start, using the command adopted at that boundary. A command adopted
at 10 ms first affects the next exposure. A command arriving between source
ticks waits for the next adoption boundary. Sampling the atmosphere at the
midpoint does not increase the command update rate or change chopping.

Changing an instrument's source period requires checking its motion model,
command schedule and calibration together.

Detector nodes use a short scientific selector rather than a Julia implementation
name:

```yaml
- name: camera
  type: detector
  detector: emccd
  config:
    shutter: global
    # Exposure, sensor response, noise, schemas and RNG settings follow here.
```

The supported selectors are `ccd`, `cmos`, `emccd`, `ingaas` and
`hgcdte_linear_avalanche_array`. They select Float32 complete-frame
acquisitions. `shutter` defaults to `global`. Other shutter modes and
unsupported detector names are rejected. Rolling exposure and frame-transfer
timing require explicit acquisition composition.

For CMOS, EMCCD, InGaAs and HgCdTe avalanche nodes, setting `bits` and
`full_well_e` digitizes the detector readout before publication. The
scientific `frame` port keeps its floating element type and carries the
integer codes exactly. Preparation rejects widths above 24 bits for
Float32 or 53 bits for Float64.

For a raw 14-bit camera stream, connect `frame` to the `detector_frame`
input of `detector_frame_layout_f32`. Use equal input and output sizes,
`origin: [0, 0]`, `scale: 1`, `bias: 0`, `range: [0, 16383]`,
`rounding: nearest_even` and `output_element_type: uint16`. Give the
output its own UInt16 schema. This preserves the codes and pixel order.

The declarative subset does not expose every native Julia graph feature:

- The atmosphere factory renders one infinite-distance source. Its
  `source_separation_arcsec` and `source_position_angle_deg` must describe the
  same source as the WFS consuming that atmospheric OPD. They default to on axis.
  Multiple directions sharing one evolving atmosphere and finite-height sources
  still require explicit Julia composition.

`detector: ingaas` uses the existing complete-frame InGaAs acquisition with
metric `pixel_sampling_m: [row_pitch_m, column_pitch_m]` and an explicit
integrated `spectral_channel` identifier. Required fields are `rows`, `columns`,
`pixel_sampling_m`, `spectral_channel`, `exposure_duration_s`,
`quantum_efficiency`, `rng_seed`, `photon_rate_schema`, and `frame_schema`.
Optional scalar fields are `gain` (default 1), `dark_current_e_per_pixel_s` and
`glow_e_per_pixel_s` (default 0), `photon_noise` (default true), `readout_noise`
(default false), and `readout_noise_e` (default 0). Optional `bits` requires
`full_well_e`; omitting both leaves saturation and ADC quantization disabled.
Glow is charge per integration time, rather than read-cadence glow. Scalar QE
is effective across the declared channel; no wavelength-dependent response,
pixel blur, camera profile, or axis conversion is inferred.

`detector: hgcdte_linear_avalanche_array` uses the same required metric-grid
fields and optional scalar fields as `ingaas`, with the existing HgCdTe
linear-avalanche numerical sensor and single-read sampling. Additional optional
fields are `avalanche_gain` (default 1, finite and at least 1),
`excess_noise_factor` (default 1, finite and at least 1), and
`multiplication_model`: `conditional_gamma` for the CPU reference or
`clipped_gaussian_approximation` (default) for the numerical sensor's portable
approximation. The latter is qualified for q/(F−1) ≥ 25; F = 1 is deterministic.
`readout_noise_e` applies after avalanche multiplication, before `gain`.
`full_well_e` bounds multiplied charge. SAPHIRA settings remain explicit
instrument data. This adapter does not infer detector calibration or read
cadence; `read_duration_s` and nondestructive sampling settings are rejected.
The [synthetic HgCdTe fixture](../test/graph_files/hgcdte_avalanche.yaml) shows
the complete YAML contract with explicit test coefficients.

Optional persistence and nonlinearity use the native model names and explicit
modes:

```yaml
persistence_model:
  mode: exponential
  coupling: 0.25
  decay: 0.5
nonlinearity_model:
  mode: saturating
  coefficient: 0.01
```

Both models default to `mode: none`. The `none` mode accepts no coefficients;
`exponential` requires `coupling` and `decay` in [0, 1], and `saturating`
requires a finite nonnegative `coefficient`. Saturating nonlinearity applies
q → q / (1 + c q) to charge q in electrons, with `coefficient` c in electron⁻¹,
before full-well clipping.

Persistence `coupling` and `decay` are dimensionless per completed frame:
lₖ₊₁ = decay × lₖ + coupling × qₖ. For this
sensor, qₖ is the post-nonlinearity, post-saturation, post-charge-coupling frame
before read noise, gain, correction, quantization, and background subtraction.
The coefficients specify no elapsed-time constant or calibrated trap model.
These non-null models use ordinary stream execution under the existing native
admission rules.

`type: pixel_mtf` declares the separate deterministic spatial response:

```yaml
- name: response
  type: pixel_mtf
  config:
    input_shape: [3, 5]
    padding: 2
    input_schema: instrument.photon-rate/1
    output_schema: instrument.photon-rate/1
  bindings:
    transfer: calibrated_transfer
```

The node's `bindings` mapping declares calibration dependencies independently
of scientific-package loading, so application exporters can include them in
artifact identity and deployment seals. Binding roles must not also occur in
`config`. `AlgorithmGraphs.graph_node_configuration(factory, config, binding_names)`
validates and merges those roles for factory construction. It rejects omitted
or extra dependencies against the requirements declared by
`AlgorithmGraphs.graph_node_bindings(factory, config)`. That interface returns
a tuple of binding-name symbols and defaults to `()` for factories requiring no
such arrays. A calibration-bearing factory specializes that method; the pixel
MTF factory requires the external name mapped to `bindings.transfer` (the
merged factory configuration contains that name as `config.transfer`).
Discovery does no I/O and is independent of graph execution. Deployers can load just those named
arrays through their existing artifact interface, and pass them to the cold
factory without loading unused profile calibrations. Native construction remains
authoritative for element type, shape and scientific calibration constraints.

The application supplies `bindings=(; calibrated_transfer, ...)`, where the
real finite matrix has shape `(rows + 2padding, columns + 2padding)`, unit DC at
`[1, 1]`, and zero-frequency origin at that first element. The Float32 native
node snapshots this calibration during loading, then prepares it for the graph's
compute device. YAML embeds no transfer matrix or calibration filename. The
`input` and `output` ports preserve the declared rectangular shape; the filter
zero-pads, applies the transfer, crops, and does not clamp. Link its `output`
to the detector's `photon_rate` input with matching schemas. See the executable
[InGaAs and pixel MTF fixture](../test/graph_files/ingaas_pixel_mtf.yaml).

`second_order_response_f32` declares same-schema vector ports `input` and
`output`. Its required config fields are `natural_frequency_hz`, `damping_ratio`,
`sample_period_s`, `count`, and `schema`; it has no runtime properties or sparse
parameters. It advances a physical response once per graph step and produces the
position after that held-input interval. Place it upstream of modal expansion
when those modal coordinates have the declared response, and match its sample
period to the application's cadence.

### Downstream instrument packages

AOS owns the reusable plant graph nodes, static YAML schema, lockstep HIL
boundary, and pyRTC-compatible shared-memory adapter. Instrument command geometry,
detector settings, calibration policy, complete graph files, and scientific
acceptance tests belong to the instrument owner. The
`adaptive-optics-simulations`
repository supplies the Classic Shack–Hartmann, Copper pyramid, and SPIDERS
optical declarations to the shared AOS compiler. Their influence functions,
registration assumptions, and calibration artifacts are documented and tested
with the instrument definitions that own them.

## Direct Julia Composition

A graph file is intentionally not the only composition surface. Direct Julia
code should be used when topology is generated, rates differ, execution is
conditional, or a model needs sub-frame sampling. The application owns that
schedule explicitly and calls the same prepared scientific operations used by
graph nodes.

For [rolling-shutter image formation](user-guide.md#rolling-shutters-and-sub-frame-optics),
`prepare_rolling_exposure` schedules optical callbacks in increasing model
time within a CPU frame. The application owns the evolution of the optical
field. The detector integrates each sample over all exposed rows, retains
its own RNG and publishes only the complete frame.

## Serial multi-rate simulations

Use `AdaptiveOpticsSim.Simulations` to schedule whole synchronous Julia
operations on one trajectory. A single caller owns the prepared run. The
application binds the optical products, validates units and storage, and
implements the physical actions. Each graph still advances on its own local
sequence. Keep shutter identities and delayed commands in the owner.

~~~julia
using AdaptiveOpticsSim.AlgorithmGraphs
using AdaptiveOpticsSim.Simulations

mutable struct CameraCounts
    fast::Int
    slow::Int
end

function Simulations.execute_event!(counts::CameraCounts, event)
    if event.operation === :fast
        counts.fast += 1
    else
        counts.slow += 1
    end
    return nothing
end

function Simulations.reset_simulation_state!(counts::CameraCounts)
    counts.fast = counts.slow = 0
    return nothing
end

fast = PeriodicSchedule(period_ns=500_000, phase_ns=500_000)
slow = [CapturedModelTimestamp(ModelTimestamp(t), ModelDuration(20), i)
    for (i, t) in enumerate((1_000_000, 1_999_900))]
ops = (SimulationOperation(:fast, :finish, fast),
    SimulationOperation(:slow, :finish, slow; after=(:fast,)))
sim = prepare_simulation(CameraCounts(0, 0), ops; horizon=ModelTimestamp(2_000_000))
run_until!(sim, ModelTimestamp(1_000_000))
@assert (sim.owner.fast, sim.owner.slow) == (2, 1)
@assert next_event_time(sim) == ModelTimestamp(1_500_000)
reset_simulation!(sim)
~~~

Each `SimulationEvent` supplies `timestamp`, `phase`, `operation`, declaration
`index`, one-based `occurrence` and `capture`. Periodic events have
`capture === nothing`. Each recorded source gets a private
`PreparedCapturedModelTimeDriver`. Read its original provenance and optional
uncertainty through `model_time_provenance(event.capture)` and
`model_time_uncertainty(event.capture)`. Align clocks before preparation.

Preparation validates all declared dependencies. At each timestamp, run the
earliest declared eligible operation in each phase. Only predecessors due
at that timestamp can block it. If A, B, C are declared in that order and
A follows C, a tie between A and B alone runs A then B. When all three
coincide the order is B, C, A. Use `after` to name predecessors and `writes` to declare
exclusive resources. Unknown predecessors, backward dependencies, cycles and
multiple declared writers are rejected. The application must check aliasing,
shutter overlap and capacity for delayed products. The coordinator cannot
infer these from callbacks.

| Phase | Typical owner action |
| --- | --- |
| `:finish` | Close shutters using the preceding interval. |
| `:deliver` | Stage frames ready for the controller. |
| `:decide` | Retire due acquisitions or expire missing inputs. |
| `:apply` | Release and adopt effective commands. |
| `:start` | Open new shutters and advance due source samples. |

The optional `Simulations.finish_boundary!(owner, timestamp, final)` hook
runs once after all actions, including at the origin and horizon. Use it to
flush held rates before recomputing optical products. At the horizon `final`
is true and `:start` is skipped. `step_event!` publishes one complete
timestamp. `run_until!` includes its stop and leaves the next event pending.
`simulation_time` starts at `nothing` and `next_event_time` returns `nothing`
at exhaustion.

Use `ScheduleLimits(entries=..., bytes=...)` to bound the retained schedule.
`schedule_summary(sim)` reports entry count, cycle length in nanoseconds
(zero for finite expansion), horizon, operation count and payload bytes.
Payload includes operation records, occurrence counters, entries, captures,
dependency pairs, due flags and finite boundary timestamps. Budget application
products, temporary builders, object headers and private numerical storage separately. A cycle
that overflows or exceeds capacity falls back to finite expansion. An
oversized finite schedule fails preparation.

On error, `SimulationError` carries the original `cause` and a `failure` record.
Inspect `simulation_failure(sim)` for the timestamp, phase, operation, index
and occurrence. A boundary hook can throw a `SimulationError` carrying
the current timestamp, phase `:boundary`, index zero, and its own scientific
operation and exposure or graph ordinal. Generic hook failures use occurrence
zero. The last completed time remains valid. Owner state may be
partially mutated. Discard borrowed products and call `reset_simulation!`
before reuse. A failed reset keeps the run stopped.

Use `Simulations.simulation_profile(sim)` for successful occurrence counts
since reset. Rates divide these counts by elapsed model seconds, including
any origin actions. Failed or zero-duration runs have no rate. Supply
`trace_events` at preparation to retain a bounded prefix of actions and
boundary hooks with host timestamps, model locations and failure flags.
Overflow increments `dropped` while the occurrence counters continue.
A successful simulation reset clears both. Inspect only between steps.

### Independent CPU trajectories

For a parameter sweep, prepare a vector of runs with the same owner type.
Call `run_until!(runs, stop; workers=2)` with at least two Julia threads
in the default pool. One task handles each lane of the batch. The returned
timestamps follow input order. All workers join before a failure is reported.
Check individual failures and completed times before resuming a partial batch.

Give each case its own scientific state, buffers and FFT workspaces. Seed by
case identity. The scheduler checks owner identity and stop ranges up front.
It cannot detect shared buffers inside different owners. Preparation and
batch dispatch can allocate. Each trajectory retains its serial hot path.

Use one level of parallelism at a time. Choose independent cases, concurrent
graph branches within a case, or threaded numerical libraries. Owners using
branch teams must implement `Simulations.simulation_workers(owner)` to report
their worker count including the caller. The default is one. A parallel
batch rejects nested teams and multithreaded FFTW or BLAS before dispatch.
Set FFTW threads before preparation. Scheduling never changes library counts.

See the [closed loop and two-camera examples](../examples/integrations/multirate/)
for physical shutter integration and replay. The [accelerator example](../examples/integrations/multirate/README.md#explicit-accelerator-placement)
keeps scheduling and feedback on the host. Its two rate graphs can borrow
the same completed pupil until both readers retire. The owner waits for
each producer and any external writes before publishing its product.

## Backend And Parallel Execution

A prepared graph has one exact compute target. Core does not insert transfers or
fall back to the CPU. CUDA and AMDGPU arrays are supported by graph nodes whose
underlying algorithms support those backends. Host/device exchange belongs at
an explicit boundary such as `PreparedGraphHILBoundary`.

Each prepared graph has one submitting caller. The default host path is
serial. Use coarse independent branches or separate trajectories to share
CPU work. Keep all thread counts at one for strict deterministic replay.

## Validation And Performance Evidence

Use the smallest registered test selector that covers a change:

~~~bash
julia --project=. test/ci/run_selected_tests.jl algorithm-graphs
julia --project=. test/ci/run_selected_tests.jl core
~~~

Run the complete local suite for cross-cutting changes or a release gate. GPU
validation uses the dedicated AMDGPU host and the local CUDA host described in
[`backend-validation-guide.md`](backend-validation-guide.md).

The graph contract is bounded and allocation-free after preparation for the
covered native nodes. That is a per-node and per-backend claim, not a blanket
promise for arbitrary Julia callbacks.
