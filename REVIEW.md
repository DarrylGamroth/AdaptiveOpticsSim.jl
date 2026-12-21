# Public AOS review after WP31

Reviewed 2026-12-21 UTC on AdaptiveOpticsSim.jl v0.4.12,
64c4a5155f513a5f79fc0ec54e1918531b4463ea with public AOC 6bdb5cc.
The wp-calibration/AdaptiveOpticsSim.jl checkout on codex/wp19-24
was clean before WP31. The benchmark and documentation changes are
separate from the released algorithms. The earlier optics review follows
this section. These findings describe the original CPU reproductions
unless otherwise indicated. See the [follow-up](#follow-up-to-27e9b1f1)
for their disposition.

## High priority

### AOS-31-01 — Zernike IDs can select the wrong aberration

High confidence in the convention mismatch. The [architecture](docs/maintainer-architecture.md#wp1924-physical-operator-integration)
says Noll. The [index routine](src/optics/zernike.jl#L12) enumerates
m = −n, −n+2, …, n. The existing test in test/testsets/core_optics.jl:1399
locks 4 to (2, −2). [Noll table 2](https://iopscience.iop.org/article/10.1088/2040-8986/ac9e08/pdf#page=10)
assigns defocus (2, 0) to 4. This affects sampled and analytic modes
because they share the same conversion. The existing SPECULA comparison
in AOC MIGRATION.md checks radial polynomials by (n, |m|) and acknowledges
different indexing.

On a 32-square, 8 m pupil with normalization off, ID 4 matched 2xy
within 2.6 × 10⁻¹⁵ in absolute vector norm. Its relative error against
masked 2(x²+y²) − 1 was 1.22446 on CPU and RTX 3080. ID 5 matched
defocus within 2 × 10⁻¹⁵ relative. Coordinates are cell centers
xᵢ = (2i−33)/32. Preserve existing coefficient order for stored products.
Document the historical convention, add explicit Noll conversion at
import or construction and test known polynomial columns independently,
including piston, tilts, focus and both astigmatisms. Changing existing
IDs silently would change calibrations.

### AOS-31-02 — Overlap can corrupt interaction matrices and mirror data

High confidence. [Validation](src/calibration/interaction_matrix.jl#L104)
checks command storage against requested coefficients but misses updated
OPD and realized actuator buffers. It also misses writable aliases of
prepared influences. Later columns can read an earlier mirror response.
The finally block restores OPD and hides the cause.

```julia
import AdaptiveOpticsSim as S
using LinearAlgebra
O, W, K = S.Optics, S.WavefrontSensors, S.Calibration
tel = O.Telescope(resolution=8, diameter=8.)
dm = O.DeformableMirror(tel, n_act=2, influence_width=0.3)
pupil = O.PupilFunction(tel)
m = W.WFSMeasurement(zeros(64), units=:metre, kind=:phase)
measure!(dst, p) = copyto!(W.measurement_storage(dst), vec(p.opd))
X = reshape(dm.state.opd, 4, 16)
X .= repeat(Matrix{Float64}(I, 4, 4), 1, 4)
acquire(a) = K.interaction_matrix(measure!, dm, m, pupil, a).matrix
ref = acquire(copy(X))
@show norm(acquire(X) - ref) / norm(ref)
```

Relative error was 0.96824. In a second case a dense mirror's own
state.modes was accepted as interaction_matrix! output. Amplitude 0.5
halved the retained matrix. Reject aliases with all written arrays,
influence coefficients and operator scratch before staging. Test views,
reshapes, failed acquisition and a subsequent valid cycle on CPU and CUDA.
This tightens the existing documented disjoint-storage requirement.

### AOS-31-03 — Global reset undercounts later rows' generated charge

High confidence for the temporal-frame overload. [Rolling capture](src/detectors/frame_capture.jl#L515)
uses each group's duration for incident flux, then uses one nominal
duration for the whole background and [dark charge](src/detectors/pipeline.jl#L123).
The [timing contract](docs/glossary.md) opens bands together and closes
later rows later. In test/testsets/detector_cmos.jl:157 only illumination
is exercised for the constant-source case.

Use CMOSSensor with RollingShutter(0.25, exposure_mode=GlobalResetExposure()),
one row per group, NullFrameResponse, NoiseNone, 1 s exposure, QE 1,
runtime_rng(31), and a 4 × 1024 constant FunctionFrameSource.
At 10,000 per second the incident-only row means were 10,000,
12,500, 15,000 and 17,500. With zero illumination and either scalar
background flux or dark current at that rate, row means were 10,002,
10,003, 9,997 and 10,002 rounded. The last deficit greatly exceeds
the roughly four-electron standard error of a row mean.

Apply each band's actual duration to rate-dependent contributions.
Check background maps, dark defects and ordinary equal-duration rolling
exposures. Preserve the number and order of draws where possible and
record any change to seeded replay. Keep the event-driven lifecycle
separate when validating this repair.

## Other confirmed defects

### AOS-31-04 — Long Float32 exposures can finish early

Medium priority, high confidence. The [incremental tolerance](src/detectors/frame_capture.jl#L690)
multiplies eps(duration), which already scales with duration, by duration
again above one second. At 3600 s this permits about 7.03 s. Calling
capture! on a 2 × 2 unit-rate matrix with integration_duration=3595,
NoiseNone and Float32 returned readout_ready=true, 3595 counts and a
reset clock. Float64 correctly left the exposure pending. Use a tolerance
in seconds proportional to a small number of ulps, accounting explicitly
for accumulation error. Exercise early completion and overruns at short
and long durations and across repeated increments.

### AOS-31-05 — Full-scale integer capture can throw

Medium priority, high confidence. [Quantization](src/detectors/frame_capture.jl#L220)
computes 2ᵇ−1 in frame precision. At 32 bits on Float32 and 64 bits
on Float64 it rounds to 2ᵇ. [Integer publication](src/backends/arrays.jl#L873)
then throws InexactError. Reproduce with Detector(T=Float32, bits=32,
full_well=100, noise=NoiseNone()) and capture!(det, fill(100f0, 2, 2)).
The 16-bit control returned 65535. Explicit output_type=nothing also
auto-selects UInt8/16/32/64 at those widths in
[src/detectors/generic.jl](src/detectors/generic.jl#L748), contrary to
the unqualified floating-readout advice in README.md.

Define precision and saturation at admission. Handle the exact integer
maximum before conversion or reject unsupported combinations with a
clear diagnostic. Test one code below, at and above the rail, including
typed and floating publication. The enqueued path already has a separate
precision guard. Do not assume it has the ordinary CPU failure.

### AOS-31-06 — Invalid Gaussian parameters reach surface updates

Medium priority, high confidence. [Mirror construction](src/optics/deformable_mirror.jl#L559)
accepts nonpositive or nonfinite widths and endpoint coupling values
despite the pitch conversion constraints at lines 395–404. On the
8-square two-by-two mirror above, setting every command to one with
influence_width=NaN produced nonfinite OPD. Couplings zero and one
produced respectively a zero surface and an on-pupil value of four.
Validate finite positive width, representable squared width and open
coupling range after conversion to the prepared type. Test direct keywords
and model objects, including parameters rounded to endpoints in Float32.
This can reject inputs that previously happened to construct.

### AOS-31-07 — Sampled and analytic basis admission differs

Medium priority, high confidence. [Sampled construction](src/optics/controllable_optics.jl#L187)
accepts AbstractVector of integers, then calls an Int-only method with
the original ID. Int32[4] failed with MethodError. ID 232 failed in
[src/optics/zernike.jl](src/optics/zernike.jl#L29) at factorial(21)
on this 64-bit host. The analytic implementation accepted both.
Use a checked native index and a stable high-order recurrence, or state
and enforce the supported range. Verify finite results and independent
low-order identities around the transition. An accepted analytic ID alone
does not establish accuracy.

## Review coverage and disposition

The inventory covered 191 source files, 44 extension files and 211 Julia
test files. This was a package-wide review with targeted source tracing
and executable counterexamples, not a line-by-line proof.

- Checked architecture and interfaces across optics, atmosphere, WFS,
  detector acquisition, calibration and tomography. Physical acquisition
  stays in AOS. The paired AOC review covers weighted fits, LiFT and
  probe arithmetic used across that boundary.
- Traced model-time commit after successful execution, pending tickets,
  failed submission and reset, and reviewed RNG ownership, backend
  placement, compact screen construction and command ordering. The
  aggregate suite supplies broader regression evidence than the probes.
- Reviewed dependency declarations, optional extensions, manual Actions
  gates, README workflows and supported API tests. In the paired Julia
  1.13.5 environment, reflection found 823 public bindings across 11
  modules, no unbound arguments or internal method ambiguities.
  Base.Docs.hasdoc returned false for 275 bindings, including module
  names. This is a documentation triage count, not 275 missing APIs.
  Prioritize units, mode indexing and detector output semantics.
- The full local CPU suite passed with Julia 1.13.5 and both public
  packages in one environment via `Pkg.test("AdaptiveOpticsSim")`.
  This included 15 OOPAO and 11 SPECULA reference checks and 48 tutorial
  checks. The suite skipped both optional GPU smoke tests because the
  local test environment lacked CUDA.jl and AMDGPU.jl.
- WP31 measured two REVOLT-like sampling configurations on rtc CPU and
  RTX 3080. See the [validation guide](docs/backend-validation-guide.md#wp31-representation-assessment)
  for environment, sample spread and limitations. The focused CUDA
  review also exercised the Zernike mapping. No full accelerator suite,
  AMDGPU, external instrument, transport, hardware or new CI qualification
  is claimed. The project excludes Julia versions before 1.13.

The original recommendation prioritized scientific and storage fixes. Retain the working regular-grid factored mirror path. Profile
the complete frame with the intended device wait policy before considering
a production scheduling change.

## Follow-up to 27e9b1f1

The public checkout on codex/wp19-24 was clean after committing WP31.
The implementation and regressions below are separate from those results.

| Finding | Disposition | Regression |
|---|---|---|
| AOS-31-01 | Preserve sequential IDs and accept explicit Noll order | Six masked polynomials, canonical IDs, cached and sampled modes |
| AOS-31-02 | Reject overlap before acquisition | Commands in OPD or factors, output or measurement in modes, disjoint reuse |
| AOS-31-03 | Apply the actual group duration to generated charge | Global reset and rolling controls, scalar and mapped background, dark current and defects |
| AOS-31-04 | Apply the floating-point spacing once | Reject a one-second overrun after 3595 s, finish with the remaining 5 s |
| AOS-31-05 | Saturate before integer conversion and preserve the full-well endpoint | Float and integer destinations, adjacent representable values, frames and batches |
| AOS-31-06 | Check coupling and variance after conversion | Supplied models, scalar keywords and Float32 endpoints |
| AOS-31-07 | Use checked indices and Jacobi evaluation | Int32 inputs, sequential ID 232 and degree 21 radial values |

The [focused CPU tests](test/review_regressions.jl) exposed 36 failures
and two errors before remediation, including use of the new indexing
keyword. Four additional failures with full wells of 41 and 49 electrons
showed that the rounded conversion gain could also miss the top code.
All 109 focused checks passed on Julia 1.13.5 after both corrections.
The first aggregate run had loaded the earlier quantizer and reproduced
the rail failures in single and batched frames. A fresh paired environment
using both updated public packages passed `Pkg.test("AdaptiveOpticsSim")`,
including the 109 checks, 15 OOPAO and 11 SPECULA reference tests and
48 tutorial checks. The local suite skipped its optional AMDGPU and CUDA
smoke tests because those packages were absent from the CPU environment.

The CPU comparison used SPECULA
`d36e8d20eb541b5d32341baba696fb295116b399`, `specula.init(-1, 0)`
and NumPy 2.4.4 Float64. Map `ZernikeGenerator.degree` to (n, |m|)
for IDs 1–10, applying the sine or cosine convention separately.
At radii (0, ¼, ½, ¾, 1), `_rnm_jacobi(21, 1, ...)` gave
(0, −0.344951039, −0.252099991, −0.197393930, 1). The test retains
full precision. The |m| = 21 polynomial also agrees with r²¹.
Storage and detector boundary tests use direct invariants.

The paired review run on rtc used Julia 1.13.5, CUDA.jl 6.6.0,
KernelAbstractions 0.10.9 and the RTX 3080 with scalar indexing disabled.
The 85 simulator checks in `SimulatorReviewTests.exercise` and
`SimulatorReviewTests.temporal_capture` passed alongside 42 calibration
checks. This covers the sampled and analytic maps, acquisition overlap,
single and batched ADC limits, temporal CMOS charge and incremental
capture. Mirror parameter admission was exercised on CPU. No full AOS
accelerator suite, AMDGPU or CI run was performed.

# AOS 0.3.20 accumulated optics review

Review candidate: `codex/prepared-proper-paths`, implementation `6c4f0912`.
Release base: `v0.3.19` (`cbfc4956`). Cleanup `e0c5ff9d` was fast-forwarded
onto the performance branch; merge `5a9c16b2` retains the already released
optional model-time uncertainty fix. No history was rewritten.

## Scope and preserved contract

- Shared compiled optical paths: batched FFT/GEMM execution, fused mappings,
  shared-prefix/checkpoint scheduling and portable fallbacks.
- Prepared scalar/runtime-OPD trains and calibrated spectral synthesis.
- Captured exposure helpers retain Float64 exposure accumulation, live input
  bindings, stream ordering and callback partial-commit semantics.
- Cleanup separates representation, field primitives and preparation from the
  compiled executor; it changes no parsed optical expressions or operand order.

Preserve fitted prescriptions, spectra, detector geometry/response, coordinates,
normalization, calibration and scientific asset bytes. The ordinary numerical
executors remain independent oracles. FP32 field precision is retained; bounded
prepared phase arithmetic keeps its original Float64 fallback. Ordinary and
optimized executors are compared with the existing tolerances, not a claim of
universal bitwise equality. YAML still supplies the optical prescription and
calibration; hardware policies select implementations during preparation.

CPU/CUDA/AMDGPU paths remain available. Device, shape, precision and math-policy
qualification are separate; RTX 3080 measurements do not qualify other GPUs.
Private PROPER train/batch/cancellation lowerings require coordinated ownership;
new prescriptions should start with its public prepared field API.

## Independent review and dispositions

Separate read-only Sol reviews assessed the full accumulated AOS and PROPER
release diffs, including numerical equations, ownership, exposure concurrency,
backend fallback and package compatibility.

| ID | Severity | Evidence and disposition |
| --- | --- | --- |
| AOS-R01 | Low | Extension guide confused public separate-scratch and private in-place contracts. Corrected and independently checked against train/batch/cancellation call sites. |
| AOS-R02 | Test gate | Bare CPU suite exposed seven unclassified accelerator kernels. Added explicit deferred inventory entries, with real optional selectors; production dispatch and retained parity assertions independently checked. No inventory assertion was removed. |
| PRP-OUT-01 | Medium, companion | PROPER admitted structurally mutable and repeated-index outputs to parallel writes. Companion fix rejects these before enqueueing; poisoned-scratch, positive/negative strided-view and capture checks cover the boundary. |

No remaining source-review blocker. Execution gates below determine validation;
source review alone does not establish numerical or timing qualification.

## Prepared scheduling continuation — 2026-11-04

Implementation `6c4f0912`, developed from `dfa46ac6` on isolated branch
`codex/prepared-path-schedules`, moves longest-group matching, initial cached
multiplier consumption and transform/PTP/resample cancellation into preparation.
A separate `PathExecutionPlan` owns concrete fixed-size instruction/range storage;
its 32-byte instruction records contain decisions and indices, not array/FFT/live
input bindings. Shared and unshared schedules preserve distinct cache behavior.
The paired executor receives precomputed transform/mask positions and a bounded
union of two terminal-transform types. The independent ordinary traversal does
not consume these schedules. No PROPER or RTC source changes are required.

Group arities specialize through literal `Val(2/4/6/8/10)` calls. Geometry values,
coefficients, complete path length and spectral count remain data. Tests confirm
that different grid sizes and program lengths retain the same schedule storage
type; there is no whole-YAML tuple type or custom generated executor. A finite
opcode selection remains when enqueueing; captured replay launches the existing
GPU graph and does not interpret the schedule.

A separate Sol reviewer checked group priority/consumed indices, checkpoint
boundaries, cached inputs, ordinary traversal, paired terminal steps and forced
backend schedule rebuilds. No blocking finding remains. Final local checks:

| Gate | Result |
| --- | --- |
| CPU compiled-path selector, Julia 1.12.7 / 1.13.3 | Passed; 4,450 testset assertions each, including 19 new scheduling checks. |
| CUDA / AMD compiled-path selectors | Passed; 6,659 / 6,546 testset assertions plus standalone checks; captured execution and AMD CUDA-not-loaded check. |
| Quality selector, Julia 1.13.3 | Passed, including Aqua and implementation storage policy. |
| Concrete CPU schedule inference | Return `Nothing`; JET 0.13.1 `@report_opt target_modules=(CP,)` reports no errors on Julia 1.12.7. Julia 1.13.3 optimized LLVM has no generic Julia dispatch call for this signature. |
| Warmed representative CPU frame | Zero allocated bytes on Julia 1.12.7 and 1.13.3. |
| Frozen before/after captured snapshots | All 600 product/source/checkpoint component arrays bitwise equal across three changing states plus first-state reset/replay, for SCC and SCC-unfringed. |
| Fresh frozen original-executor gates | Passed; SCC 54 / LLOWFS 27 assertions, unchanged original-executor error bounds and reset/replay gates. |

The frozen snapshots retain **2,027 physical graph nodes** in both versions.
One unprofiled 32-sample replay block per version measured SCC medians
**17.692838 / 17.704292 ms** and SCC-unfringed **17.729497 / 17.981707 ms**.
One cold preparation per process measured **58.240 / 64.305 s**, including
**44.822 / 50.666 s** compilation. These small, non-isolated measurements establish
no throughput or startup improvement. Preparation/JIT is separate from replay;
no new full-source, deadline or causal-latency claim is made. Existing source
throughput evidence below remains historical. No GPU buffers are added; new
execution metadata is host-side (576 bytes for the representative grouped fixture).

Focused reproduction uses the temporary-source environment described below:
`test/proper/compiled_paths.jl` on Julia 1.12/1.13,
`test/cuda_compiled_paths.jl`, `test/amdgpu_compiled_paths.jl`, and the two fitted
selectors with `APP`. AMD uses its existing device-1/gfx1030 setup. GPU jobs are
serialized. Source worktrees remain; temporary environments, snapshots, compiler
dumps and logs are removed after retaining these concise results.

## Prior accumulated verification

Fresh local gates on implementation `e931beb6` with PROPER `1d4d16e`:

| Gate | Result |
| --- | --- |
| Bare AOS `Pkg.test`, Julia 1.13.3, one thread | Passed, including Aqua and complete kernel inventory. |
| Julia 1.12.7 quality, algorithm-graphs, prepared-execution-interfaces, execution-strategies, spectral-synthesis | Passed; 1,799 testset assertions plus standalone checks. |
| Julia 1.12.7 compiled paths / prepared trains | Passed; 4,431 / 92 testset assertions. |
| Captured CUDA compiled paths | Passed; 6,659 testset assertions. |
| Captured CUDA exposure helpers / external-pupil integration / spectral synthesis | Passed; 76 / 63 / 1,222 testset assertions. |
| Frozen fitted SCC / LLOWFS captured replay | Passed; 54 / 27 assertions; three changing states and reset/replay. |
| Companion PROPER full CPU, Julia 1.10.12 and 1.13.3, two threads | Passed, including Aqua. |
| Companion captured CUDA propagation / phase | Passed; 1,582 / 705 testset assertions. |
| Companion final AMD propagation / phase | Passed; 1,587 / 705 testset assertions; CUDA remained unloaded. |

Frozen SCC maximum relative L2 / normalized peak errors were
**1.0957712 × 10⁻⁶ / 3.822023 × 10⁻⁶**. LLOWFS intensity errors were
**1.6359095 × 10⁻⁷ / 4.4253753 × 10⁻⁷**; field relative L2 was
**5.1883023 × 10⁻⁷**. The acceptance limits remain **10⁻⁵**. Reset replay
reproduced the first changed-input products exactly. These are comparisons to
the retained original executors, not external physical bench validation.

CPU environments resolved KA 0.10.4 / AK 0.5.11 / AOC 0.17.3. CUDA used RTX
3080, CUDA 6.4.2 / KA 0.9.45 / AK 0.5.11; GPU jobs ran serially with one
Julia/BLAS thread. Validation used temporary source environments, leaving frozen
application manifests untouched. One initial bare CPU run failed the inventory;
the classified-kernel fix passed the same complete suite. Julia 1.12 setup emitted
a `GPUCompiler.compile_hook` deprecation warning; no such use exists in AOS or
PROPER source, and the runtime checks passed.

Reproduce with a temporary `ENV` that develops both implementation commits;
add Test/Aqua/YAML and the selector's direct dependencies there. For fitted
CUDA gates, copy the frozen SPIDERS environment, change only the temporary AOS /
PROPER version constraints, and develop AOS/PROPER/RTC task sources. Retain its
other application pins. With `APP` pointing to that frozen application:

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
julia --startup-file=no --project=ENV -e 'using Pkg; Pkg.test("AdaptiveOpticsSim")'
julia +1.12 --startup-file=no --project=ENV -e 'using Pkg; Pkg.test("AdaptiveOpticsSim"; test_args=["quality", "algorithm-graphs", "prepared-execution-interfaces", "execution-strategies", "spectral-synthesis"])'
julia +1.12 --startup-file=no --project=ENV -e 'include("test/proper/compiled_paths.jl"); include("test/proper/prepared_train.jl"); check_prepared_train(Array,AdaptiveOpticsSim.Backends.HostComputeDevice())'
julia --startup-file=no -O2 --project=ENV test/cuda_compiled_paths.jl
julia --startup-file=no -O2 --project=ENV test/cuda_external_exposure.jl
julia --startup-file=no -O2 --project=ENV test/cuda_external_pupil_execution.jl
julia --startup-file=no -O2 --project=ENV test/cuda_spectral_synthesis.jl
julia --startup-file=no -O2 --project=ENV test/cuda_compiled_paths_fitted.jl APP
julia --startup-file=no -O2 --project=ENV test/cuda_proper_train_fitted.jl APP
```

Set Julia/BLAS threads to one for all focused commands. Fitted checks ran
without benchmark/profile flags; compilation and preparation timing was not
used as steady-state performance evidence. Temporary environments and logs are
removed after recording the results. Source worktrees remain for review.

Previous cleanup verification on the exact merged optical expressions includes
CPU, CUDA and AMD prepared propagation/trains/compiled paths, changing inputs,
reset/replay and frozen SCC/LLOWFS checks. The frozen model SHA-256 remains
`18a3e6c2c658bb23e5f83434c816c8f06784e7c1c83fa318998559760f88b969`;
calibration identity remains
`c2c627318e70ac6ffd06d8579554ae148f5a388f17c49dd7f53dc76e269a42eb`.
Full evidence and application provenance remain in the instrument branch's
`spiders/ANALYSIS_PLAN.md` and `spiders/performance/terminal-transfer.json`.

## Performance evidence and release order

The last matched bounded source pair, before expression-preserving cleanup,
measured **42.806332 → 43.532471 completed updates/s per camera**, with median
**22.642687 → 22.298623 ms**. Zero camera losses/rejections; one latest-command
gap in each run. All 32 measured updates exceeded the 20 ms scheduled budget.
This is neither 50 Hz qualification nor causal camera-to-DM/tail-latency evidence.
No new timing claim is made for release preparation. Remaining measured SCC cost
includes 774 512² FFT leaves (~4.690 ms summed GPU time) and mapping/memory passes.

Release PROPER **0.4.2 first**, then AOS **0.3.20** with its existing
`Proper = "0.4.2"` compatibility bound. Review the accumulated diff with
`git diff v0.3.19..codex/prepared-proper-paths` and the companion PROPER diff
from `v0.4.1`. Optional extension tests must accompany future changes to private
PROPER lowerings. No release tag, publication, registry update, application pin
change, deployed simulator or GUI action is part of this preparation. Human
release approval remains pending; other device cohorts and exhaustive external
reference matrices are not newly qualified by these checks.
