# Release Validation Runbook

Status: active

## Purpose

Use this runbook for a release candidate or another cross-cutting gate. During
ordinary development, run the smallest registered selectors that cover the
change.

## Before Validation

1. Start from the exact candidate commit with a clean worktree.
2. Record `git rev-parse HEAD`, `git status --short`, Julia version, platform,
   thread settings, and package environment.
3. Inspect the diff for unintended manifest, artifact, or generated-file
   changes.
4. Set deterministic CPU thread counts to one unless the test explicitly studies
   parallelism.
5. Confirm that optional hardware is healthy before starting a billed or remote
   run.

Use Julia 1.13 or newer. Bootstrap General and the project registry before
resolving any candidate environment. The project registry supplies
AdaptiveOpticsCalibration. AOS 0.4.25 requires AOC 0.18.9 or a later 0.18.x release.

~~~bash
julia --startup-file=no -e 'using Pkg; Pkg.Registry.add("General"); Pkg.Registry.add(Pkg.RegistrySpec(url="https://github.com/DarrylGamroth/PackageRegistry.git"))'
~~~

Run this once per Julia depot, including a fresh CI or remote depot. The unified
release script and manual validation workflows perform this bootstrap before
package resolution.

## CPU Gate

~~~bash
JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 julia --project=. --startup-file=no -e 'using Pkg; Pkg.test()'
~~~

Then run the core examples when their surface changed:

~~~bash
./scripts/run_core_examples.sh
~~~

The full suite covers the registered composition in `test/test_selection.jl`.
Passing it does not qualify an accelerator that was skipped.

## AMDGPU Gate

Run on the local ROCm host when accelerator-relevant source, graph nodes,
detectors, WFS paths, or backend infrastructure changed:

~~~bash
julia --project=test/amdgpu --startup-file=no   -e 'using Pkg; Pkg.instantiate()'
julia --project=test/amdgpu --startup-file=no test/runtests_amdgpu.jl
~~~

Record AMDGPU/ROCm/driver/device versions and confirm scalar indexing is
disabled.

## CUDA Gate

Run on the local CUDA host for the same accelerator-relevant scope:

~~~bash
julia --project=test/cuda --startup-file=no -e 'using Pkg; Pkg.instantiate()'
julia --project=test/cuda --startup-file=no test/runtests_cuda.jl
julia --project=test/cuda --startup-file=no test/cuda_prepared_multiplication_capture.jl
julia --project=test/cuda --startup-file=no test/cuda_ingaas_graph_capture.jl
~~~

Run the standalone capture checks in separate Julia processes; their top-level
namespaces are independent.

Record CUDA.jl, toolkit, driver, and device versions. CUDA remains a manual
validation target rather than a continuously available release gate.

## AArch64 Gate

Use the Raspberry Pi only for generic CPU, packaging, or architecture-sensitive
changes. Record the exact remote revision and environment. Do not substitute a
different commit or dirty tree for the candidate.

## Algorithm Graph And HIL Checks

For graph-runtime changes, retain focused evidence in addition to the full CPU
suite:

~~~bash
julia --project=. test/ci/run_selected_tests.jl algorithm-graphs
julia --project=benchmarks --startup-file=no -e 'using Pkg; Pkg.instantiate()'
julia --project=benchmarks --startup-file=no benchmarks/benchmark_pre_hil_backend_latency.jl cpu local_cpu
~~~

Record warmed service-time distributions and graph configuration. The result
is a self-paced service-cost measurement, not fixed-arrival PipeWire/RTC
latency. Run instrument-specific graph and pyRTC gates from each downstream
instrument package when that package is part of the release candidate.

The lockstep HIL tests must cover complete-frame publication, same-sequence
command adoption, nonfinite-command rejection, failure stop, reset, exact
host/device copies, and warmed allocation for the claimed path.

## Optional Proper.jl Check

When Proper integration changes, use the explicit environment containing
Proper.jl:

~~~bash
julia --project=test/proper --startup-file=no -e 'using Pkg; Pkg.instantiate()'
julia --project=test/proper --startup-file=no test/proper/runtests.jl
~~~

This target tests the optional native YAML optical train and external-pupil
exposures with registered Proper.jl. The full CPU suite also runs the `zemax`
selector for sequential model inspection and paraxial conversion. These checks
do not qualify instrument optical fidelity, detector response, or GPU execution.

For the prescription integration, use the same initialized Proper environment.

~~~bash
julia --project=test/proper examples/integrations/proper_hil_coronagraph.jl cpu 5
julia --project=test/proper scripts/profile_proper_hil_coronagraph.jl cpu 3 10
~~~

Record the Proper revision and prescription inputs. Passing integration tests
does not qualify SPIDERS optical fidelity.

## External Reference Checks

For the optional CPU optics comparison, supply both pinned source locations
as described in the [Proper guide](proper-integration-guide.md#optional-comparison-with-a-fitted-camera).
Run the following additional checks only with their associated repositories and datasets present.

~~~bash
ADAPTIVEOPTICS_VALIDATE_TRUTH=1 ./scripts/run_release_validation.sh
ADAPTIVEOPTICS_VALIDATE_COMPARISONS=1 ./scripts/run_release_validation.sh
~~~

Reference regeneration is not a routine release step. Review provenance and
scientific tolerances before replacing a frozen artifact.

## Unified Entry Point

~~~bash
./scripts/run_release_validation.sh
~~~

Optional flags:

- `ADAPTIVEOPTICS_SKIP_CPU_FULL_TESTS=1`
- `ADAPTIVEOPTICS_VALIDATE_EXAMPLES=1`
- `ADAPTIVEOPTICS_VALIDATE_AMDGPU=1`
- `ADAPTIVEOPTICS_VALIDATE_CUDA=1`
- `ADAPTIVEOPTICS_VALIDATE_TRUTH=1`
- `ADAPTIVEOPTICS_VALIDATE_COMPARISONS=1`

Do not skip the CPU gate for a release candidate unless an equivalent exact-head
result is already recorded and no CPU-relevant content changed.

## PR Evidence

Record:

- exact commit
- local/remote host identity and platform
- Julia and backend versions
- commands and selectors
- pass/fail/skip counts
- benchmark configuration and summary when applicable
- known untested surfaces
- whether GitHub Actions was intentionally not run

Use at most one justified exact-head GitHub validation run after local review.
Do not rerun an unchanged failure as a debugging method.

## Acceptance

A release candidate is acceptable only when required local gates pass, skips are
consistent with the documented support boundary, no stale current claims point
to removed implementation, and the candidate is the exact revision described by
the evidence.
