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

The removed `AdaptiveOpticsSim.Plant` event runtime is preserved on
`archive/plant-runtime-2026-08-30`. Its unfinished concrete RNG-owner work is
preserved on `archive/plant-pe06b2-wip-2026-08-30`. Neither branch is part of
the maintained package.

The [CPU coordinator](runtime-dataflow.md#serial-multi-rate-simulations)
supports bounded periodic and captured timelines in direct Julia. It can
run independent CPU trajectories on multiple threads. Within one trajectory,
`ThreadedGraphExecution` can overlap independent optical branches using
fixed batches or direct-input readiness. The
[design](../MULTIRATE_SIMULATION_DESIGN.md#phase-53-dependency-driven-cpu-execution)
separates cost-based ordering, CPU budget selection and heterogeneous
placement into later experiments. The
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
4. Build a separate SPIDERS instrument package from the retired Subaru/AO188
   and AO3k composition, SpiderMan, service, and optical-engineering inputs.
   Mark estimated chopper, stage, filter-wheel, and prescription values as
   provisional.
5. Add an external transport adapter after the simulated detector boundary. GPU
   simulations may copy a completed frame to the CPU RTC boundary explicitly;
   hidden mixed-device execution is out of scope.
6. Extend graph-node coverage only when an actual architecture needs it. Keep
   large calibration arrays as prepared parameters, not scalar properties.
7. Maintain deterministic explicit RNG ownership and compare scientific changes
   with cited external reference inputs, including OOPAO or instrument
   references when they provide the relevant validation provenance.
8. Improve rolling-shutter models by evaluating the optical path at row or
   row-group times while publishing one atomic completed frame.
9. Close remaining production-surface gaps with local CPU, AMDGPU, CUDA, and
   aarch64 evidence as applicable.

## Graph execution and FilterGraphs interoperability

The fitted GPI2 plant runs on AOS `AlgorithmGraphs`. Prepare the authored
definition with `prepare_algorithm_graph` and bind its command and camera
frame ports with `prepare_graph_hil_boundary`. The same graph owns the
science relay, atmosphere, mirror commands and detector state across steps.

The optional FilterGraphs extension supports the Shack–Hartmann/CMOS camera
and the fitted SCC and LLOWFS optical paths. For the camera, qualify seeded
replay, exposure metadata, rotating CPU loans and native accelerator capture.
For SCC and LLOWFS, compare each optical output at its own completed
exposure while AOS controls the shared DM command and model clock.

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

## Documentation Rule

Keep maintained documents concise and current. Use issues and pull requests for
temporary plans and audits, and Git history or the named archive branches for
the retired Plant implementation.
