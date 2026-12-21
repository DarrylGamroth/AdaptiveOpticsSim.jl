# CAL2 nuisance modes with an upstream prior

**The penalty reduced detector noise amplification but did not recover
the injected signals reliably.** Neither the joint nor the diagonal
penalty made the estimator useful for these 0.10 nm signals. Even with
CAL2 detector noise switched off, every absolute estimate had higher
RMS error than returning zero, on every tested sky. Keep the experiment
offline. No controller, deployed calibration or production code changed.

[Methods and reproduction](METHODS.md) · [Instrument comparisons](REFERENCE_LEVELS.md) · [Analysis plan](ANALYSIS_PLAN.md)

## What the penalty changed

Fit four target coefficients freely. Use eight independent GPI2 sequences
to estimate how large the remaining mirror coefficients are and how
they vary together. Penalize unlikely combinations in the CAL2 fit.
Use window statistics for static signals and sample statistics for drift.
The diagonal version uses each nuisance mode's typical amplitude alone.

The table shows RMS in nm of estimated OPD over four **new** skies.
Clean error includes the changing atmosphere. Detector RMS is propagated
from the assumed camera model. Expected error combines both in quadrature.
The leakage and overlap sets each add eight modes, using the
[previous rankings](../2026-12-18-nuisance-fit/ranking.csv).

| Signal | Nuisance fit | Clean error | Detector RMS | Expected error |
| --- | --- | ---: | ---: | ---: |
| LLOWFS static | None | 388.58 | 1.18 | 388.58 |
| | Overlap, free | 317.39 | 1.92 | 317.40 |
| | Overlap, joint prior | 348.30 | 1.32 | 348.30 |
| LLOWFS drift | None | 317.16 | 4.76 | 317.20 |
| | Overlap, free | 343.17 | 7.69 | 343.25 |
| | Overlap, joint prior | 315.14 | 4.81 | 315.17 |
| SCC static | None | 0.569 | 4.756 | 4.790 |
| | Overlap, free | 0.511 | 4.849 | 4.876 |
| | Overlap, joint prior | 0.570 | 4.756 | 4.790 |
| SCC drift | None | 3.824 | 5.401 | 6.617 |
| | Leakage, free | 2.122 | 21.091 | 21.197 |
| | Leakage, diagonal prior | 3.779 | 5.410 | 6.599 |
| | Leakage, joint prior | 3.768 | 5.416 | 6.598 |

* **Noise.** Across 48 matched comparisons (three sets, four outputs,
  four skies), each penalty reduced detector RMS relative to the
  corresponding free nuisance fit in all 48. Each improved clean error
  in 24 and expected error in 36. These comparisons share four skies.
  They are not 48 independent observations.
* **SCC.** For drift with the leakage set the flat noise gain fell from
  3.97× to 1.003× with the joint prior. The cost was giving back most
  of the clean rejection. Expected RMS improved by only 0.3% relative
  to the original four modes and increased on sky 108. Neither penalty
  showed a material advantage for static recovery.
* **LLOWFS.** The large numbers are false signals. With zero static
  injection the baseline returned 388.62 nm RMS. The upstream mean
  residual was 50.9–62.4 nm RMS across skies. The largest contamination
  occurred on sky 107, where more mirror commands reached their limits.
  The overlap prior reduced static error on all four skies relative to
  baseline, but removing the penalty reduced it further.

[All ten fits](recovery.csv) · [Per-sky comparisons](skies.csv) · [Signed samples](trace.csv) · [Window scores](windows.csv)

## Why the training prediction is optimistic

The [training budget](budget.csv) measures leakage only from the selected
nuisance coordinates through the linear response around the flat. For
LLOWFS static, the joint overlap fit predicts 1.43 nm RMS from that
leakage plus detector noise. Its full test result is 348.30 nm. The
upstream wavefront also contains target components, omitted spatial
structure and a nonlinear camera response. The selected nuisance modes
leave much of the atmospheric false signal unexplained. The data do not
establish the fraction attributable to each effect.

For the same SCC drift leakage fit, subtracting the matching zero
injection before scoring gives 0.00330 nm RMS versus 3.768 nm absolute
error. That subtraction requires a second copy of the same atmosphere.
An apparent picometer result on paired data is not an on-sky precision
claim.

## What counts as an improvement?

The earlier 5 pm comparison is 5% of the test amplitude. The
[available design and measurement evidence](REFERENCE_LEVELS.md)
supports using approximately 1 nm per mode as a comparison for future
tests, without adopting it as a CAL2 requirement. For the present
experiment, a zero estimate incurs 0.10 nm static RMS, 0.0690 nm
LLOWFS drift RMS and 0.0724 nm SCC drift RMS. Even the smallest
single-sky clean error was 2.94 times its corresponding zero-estimate
error or more.

The current comparison uses 16 simultaneous sampled states per 160 ms
window, ideal flat subtraction and a modeled 1,000 electrons at the
2 ms LLOWFS flat peak. The actual photon rate and conversion gain
remain unverified. The next discriminating check is a science-plane
contrast and linearity sweep over known disturbances, with no correction
as the control. That can establish useful amplitude ranges before
adjusting more estimator penalties.

## Verification

All 171 regression checks passed, including a separate generalized
least-squares calculation, a singular covariance fixture and 50,000
synthetic noise realizations. The physical projection used [eight training
skies](moments.csv) and [four distinct test skies](distinctness.csv).
An independent calculation checked the 5,120 signed samples, 320 window
scores and 160 per-sky scores against all 40 summary rows.

* The Radeon captured all GPI2 and camera graph nodes. On the 1,152
  shared test images, CPU and AMDGPU [projections](parity.csv) agreed
  within 2.73 × 10⁻¹¹ nm. Maximum relative variance disagreement was
  2.82 × 10⁻¹⁴.
* Separate [native optical checks](native.csv) covered one corrected
  pupil per sky and the flat controls on both devices. The largest
  relative differences in image norm and flux were below 2.60 × 10⁻⁶.
  Absolute estimate differences stayed below 0.00190 nm and paired
  differences below 0.00105 nm. All [known flat injections](flat.csv)
  had the correct sign and errors below 0.00067 nm.

CUDA was not used. The sample comparisons do not bound optical error
at every state or demonstrate hardware performance.
