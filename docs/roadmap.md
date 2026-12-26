# Roadmap

Status: active

## Current Direction

AdaptiveOpticsSim.jl owns adaptive-optics physics and simulation algorithms.
It has two composition surfaces:

- direct Julia for generated topology, multiple rates, conditional execution,
  sub-frame sampling, and research workflows
- `AdaptiveOpticsSim.AlgorithmGraphs` for static, single-rate, complete-frame
  graphs with prepared storage and deterministic execution

`AlgorithmGraphs` is deliberately a small scheduler. It does not own wall-clock
pacing, transport, PipeWire integration, or a general event calendar. The
transport-neutral `PreparedGraphHILBoundary` exchanges one complete detector
frame for one complete external-RTC command in lockstep.

The [CPU coordinator](runtime-dataflow.md#serial-multi-rate-simulations)
supports bounded periodic and captured timelines in direct Julia. It can
run independent CPU trajectories on multiple threads. Within one trajectory,
`ThreadedGraphExecution` can overlap independent optical branches using
fixed batches, FIFO readiness or measured remaining-path priority.
[Phases 5.5–5.7](../MULTIRATE_SIMULATION_DESIGN.md#phase-57-staged-search-and-reference-reuse)
add explicit graph, FFTW and BLAS budget trials, validated decision
reuse and optional staged search. The REVOLT example also caches
scientific reference fingerprints across processes. [Phase 5.8](../MULTIRATE_SIMULATION_DESIGN.md#phase-58-revolt-reuse)
adds bounded in-process verification and an optional Julia application
build for repeated restarts. The
[multi-rate example](../examples/integrations/multirate/) combines independent
detector and source clocks with a scheduled RTC. Dynamic insertion, accelerator
overlap and transport remain outside this interface.

## Implemented Foundations

- Explicit params, run-immutable plans, persistent state, replaceable
  workspaces, caller-visible products, and prepared execution owners.
- CPU algorithms plus optional CUDA and AMDGPU execution for covered kernels.
- Static graph definitions in Julia or YAML, direct and one-frame delayed links,
  model-time drivers, preparation-time validation, and reset.
- Native graph nodes for atmosphere OPD, deformable-mirror surfaces, pupil OPD
  composition, Shack–Hartmann and Pyramid optical rates, detector acquisition,
  ending at complete detector frames. RTC estimation, reconstruction,
  controller operations, frame delay, and VDM/PDM routing are owned by
  FilterGraphAlgorithms and FilterGraphs.
- Lockstep host command/frame exchange for external RTC integration.
- A downstream-package seam for instrument-owned graph files, geometry,
  calibration policy, pyRTC tests, and model-validity claims.
- Optional Proper.jl integration at an explicit application or graph-node
  boundary.

## Near-Term Priorities

1. Validate the reduced scheduler and graph-file contract as the stable
   complete-frame orchestration surface.
2. Keep the generic graph, HIL, and pyRTC contracts stable for the separately
   maintained REVOLT Classic and Copper packages; instrument calibration and
   performance evidence remain with those packages.
3. Maintain the Curvature and Zernike estimator boundaries through registered
   FilterGraphAlgorithms and the AOS plant/RTC integration fixtures. LiFT
   inverse ownership is in registered AdaptiveOpticsCalibration;
   AOS retains physical forward prediction and the analytic Jacobian callback.
   Weighted-centroid estimation is not an AOS target.
4. Maintain reusable external-pupil and detector nodes for SPIDERS in
   `adaptive-optics-simulations/spiders`. Keep optical qualification and
   instrument-specific assumptions with that simulation.
5. Keep transport in AdaptiveOpticsSimPipeWireHIL. A GPU simulation may copy
   a completed frame to a CPU RTC through an explicit transfer boundary.
6. Extend graph-node coverage only when an actual architecture needs it. Keep
   large calibration arrays as prepared parameters, not scalar properties.
7. Maintain deterministic explicit RNG ownership and compare scientific changes
   with cited external reference inputs, including OOPAO or instrument
   references when they provide the relevant validation provenance.
8. Validate [CPU rolling-shutter integration](user-guide.md#rolling-shutters-and-sub-frame-optics)
   against instrument-specific row timing and measured motion when available.
9. Close remaining production-surface gaps with local CPU, AMDGPU, CUDA, and
   aarch64 evidence as applicable.

## Graph execution and FilterGraphs interoperability

The GPI2 simulator in `adaptive-optics-simulations/gpi2` selects the
`production` graph by default. It runs the analytic Pyramid, noisy UInt16
camera and CAL2 pupil output. The separate optical-validation configuration
adds the Proper science relay. Prepare a graph with `prepare_algorithm_graph`
and bind its command and camera ports with `prepare_graph_hil_boundary`.

AOS runs the optical graph and controls the model clock. The
[RTC integration](../examples/integrations/filter_graph_algorithms/README.md)
uses FilterGraphs to run the controller. Check that each completed frame
retains its sequence and timestamp through command publication. For
[multiple cameras](../examples/integrations/multirate/README.md), verify
each exposure against the shared mirror and atmosphere at its sampling times.

### Graph processing priorities

The [comparison with native PipeWire and SPECULA/ITERAS](../MULTIRATE_SIMULATION_DESIGN.md#graph-processing-review)
separates three decisions. A simulation clock determines when work is due.
The graph executor determines which ready node runs next. Placement
determines where each computation and its data live. AOS can make the
first two decisions from explicit contracts. Users still supply device
boundaries and transfers. Use PipeWire's activation timing to guide
diagnostics and the ITERAS cost model to guide placement experiments.

1. **Qualify reuse for each workload.** Follow the
   [phase 5.8 review](../MULTIRATE_SIMULATION_DESIGN.md#phase-58-review)
   when choosing a reference budget and deciding whether enough launches
   will amortize an application build. Keep instrument policy downstream.
2. **Inspect real executions.** Use the [graph diagnostics](runtime-dataflow.md#graph-diagnostics)
   to explain order, delays, ranks, resource limits and CPU decisions.
   Pair bounded timing with actual multi-rate activation counts. Track
   [CPU and device acceptance separately](../MULTIRATE_SIMULATION_DESIGN.md#definition-of-done).
   Keep the local synchronous AMDGPU evidence separate from CUDA on rtc.
3. **Evaluate placement before automating it.** Gate C qualified
   explicit placements on one two-rate CUDA fixture. The [phase 6.7
   planner](../examples/integrations/multirate/README.md#placement-holdouts)
   uses short optical probes and complete controls on the requested
   grid. It reports whole-region choices for the feedback loop, camera
   branches and shared-pupil wavefront sensors. Require held-out prediction,
   memory, order, state, latency and trial-count targets together
   before automating any choice. [Gate D remains open](../MULTIRATE_SIMULATION_DESIGN.md#67d-cuda-gate-d-decision).
   All six CUDA passes beat matched exhaustive search and confirmed
   all promotions. Initial calibration still exceeded 30 seconds.
   Median errors and p95 ranking reversals prevent automatic placement.
   End this series with explicit placement and the advisory planner.
   A separate proposal is required before starting gate E.
   Keep changes to the version 1 file format a separate decision.

**Scheduler completion boundary.** MPI, GPU-direct transport,
multi-GPU scheduling, distributed execution, dynamic graph migration
and hard real-time guarantees each need a separate project with its
own requirements. None is required to complete the scheduler. See
the [definition of done](../MULTIRATE_SIMULATION_DESIGN.md#definition-of-done).

If an instrument needs replay starting partway through a trajectory,
first specify which recorded inputs, delayed values and scientific state
reproduce the starting boundary. Output fingerprints alone cannot do this.

## Graph Scope

YAML is the user-facing format for static graphs because it is readable,
reviewable, and supports comments. Its optional YAML.jl parser runs only during
cold preparation. Julia
remains the authority for compositions that cannot be expressed cleanly in the
versioned file schema.

A graph node must have one writer for its persistent state and outputs. This
means exactly one prepared execution owner mutates those values. It does not
prevent MCAO, MOAO, multiple guide stars, multiple DMs, branching optical
paths, or coarse parallel execution across independent prepared owners.

The version 1 graph-file contract remains intentionally limited to static,
single-rate, complete-frame execution. Multi-rate and mid-frame device changes
use explicit Julia composition, including `Simulations` for fixed schedules.

## Deferred Work

- Direct loading of Julia algorithms inside a PipeWire process. Current planning
  keeps Julia embedding in a separate `module-julia`-style boundary.
- PipeWire GPU-buffer execution.
- Whole-step CUDA Graph or HIP Graph qualification for complete downstream
  instrument graphs. AOS qualifies reusable node families; each instrument
  package owns its composition-level evidence.
- A general multi-rate event runtime.
- Automatic graph partitioning, implicit host/device transfer, and dynamic
  topology mutation.
- Camera or instrument parameters that have not been confirmed by their
  scientific or optical owners.
