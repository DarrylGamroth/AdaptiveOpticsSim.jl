# CAL2 joint fit with nuisance modes

Start at AdaptiveOpticsSim.jl main 1244dd55 in
~/workspaces/codex/AdaptiveOpticsSim.jl, simulations main e73962a.
REVIEW.md and the fft-pairs and propagation-traffic directories are
pre-existing. The simulations tree contains unrelated local edits.
Of the 44 earlier input hashes, only the calibration YAML changed, adding
the differential calibration selector. Use the preceding direct camera
graphs and physical mirror basis for a controlled comparison.
Do not replace a deployed calibration.

## Question and design

Does fitting additional mirror directions reduce the spurious response
without losing injected signals or amplifying detector noise? Use registered
Julia 1.13.5 projects from the atmospheric floor study.

* Screen the 1,407 other unit-RMS directions from the modal bundle using
  only the flat calibration. For each branch rank by the magnitude of
  leakage into its two owned coefficients and separately by normalized
  overlap with the whitened four-column span. Retain the original four
  columns. Remeasure shortlisted columns at ±0.5 nm. Compare the baseline
  with joint fits adding 1, 4, 8, 16, 32 or 64 nuisance terms and a
  fixed-order 16-column control. Do not select on atmospheric performance.
* Use Float64 weighted QR. Check rank, condition, cross-talk, target
  noise gain and linear recovery. Discard nuisance outputs only after
  the joint fit. Include a separate flat injection and a nonlinear
  nuisance challenge. Test correlated and singular synthetic fixtures.
* Generate four independent corrected GPI2 tracks using new atmospheric
  seeds 93–96 and detector seeds 1093–1096. Keep 128 settling steps and
  two consecutive 160 ms windows. Use 16 matched samples per window,
  no chop delay or active probes. Evaluate zero injection, static
  +0.10 and −0.10 nm in modes 1 and 29 and 5 Hz drift in modes 2 and 30.
  Report absolute and paired recovery separately. Propagate the assumed
  shot, dark and read variances through the estimator. Separate spatial
  estimation error from noise and avoid hardware claims.
* Use CUDA for the full camera replay, CPU and AMDGPU for native optical
  comparisons on all skies. Project every common image on all three.
  Require both GPUs to capture their optical graphs. Preserve signed
  results and per-sky diagnostics, remove transient frames and projects.
  This is an offline comparison on simulated data.

Before inspecting any scores, extend the ±0.5 nm remeasurement to all
1,411 directions. The modal study reported more than 25% change with
probe amplitude in some high-order SCC columns. Use the new derivatives
for ranking and fitting and compare the archived ±2.5 nm rankings as
a sensitivity check. The existing calibration bundle remains unchanged.

## Change of device availability before scoring

The user reserved CUDA during acquisition. Stop that process, exclude
its partial data and use AMDGPU for all optical samples. Compare with
CPU optics at one preselected time per sky and both projections on
every image. Return to the original shortlist design for the slower
device. Screen all 1,407 candidates per branch with the archived ±2.5 nm
response and freeze those rankings. Remeasure every selected column
(including all four targets) at ±0.5 nm on the Radeon. Compare the
two responses within the shortlist. This cannot detect missed candidates
outside the shortlist. No atmospheric estimates informed this change.
