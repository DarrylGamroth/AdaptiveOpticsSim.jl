# CAL2 recovery with a changing atmospheric response

**Sensitivity changes fast enough to matter.** In the clean paired
simulation, knowledge of the current corrected pupil recovered all eight
injected signals within 0.54% error. A 2 ms lag passed once. Detector
noise prevented 5% recovery in every tested case. Keep these estimates
offline. No controller or instrument settings changed.

See [methods and reproduction](METHODS.md) and the [analysis plan](ANALYSIS_PLAN.md).
This test gives the estimator the drift frequency, an identical comparison
atmosphere and, in the current-response case, the exact unperturbed pupil
at every step. Treat that case as a diagnostic for optical identifiability.
It would require additional information in operation.

## How fast does sensitivity change?

Across two new GPI2 seeds the [corrected pupil RMS](pupils.csv) was
52.20 and 51.05 nm. The pupil changed by 30.30 and 30.23 nm RMS over
2 ms. Despite similar RMS, the two atmospheres differed by 72.07 nm.
Using the 2 ms old pupil changed the [integrated response matrix](sensitivity.csv)
by 41.0–42.8% for LLOWFS and 29.4–34.3% for SCC in relative Frobenius
norm. A scalar RMS measurement alone does not describe this change.

Each cell gives clean coefficient-vector error for seeds 73 / 74 as a
percentage of the injected 0.10 nm peak. Both static and 5 Hz signals
are present together. Spurious DC, sine and cosine components count as
error. Values use [CPU reconstruction](recovery-cpu.csv).

| Response used | LLOWFS static | LLOWFS drift | SCC static | SCC drift | Passes at 5% |
| --- | ---: | ---: | ---: | ---: | ---: |
| Current pupil | 0.18 / 0.27 | 0.30 / 0.32 | 0.14 / 0.39 | 0.53 / 0.22 | 8/8 |
| 2 ms earlier | 9.26 / 8.80 | 10.32 / 11.99 | 11.30 / 20.99 | 4.14 / 8.56 | 1/8 |
| Other atmosphere | 65.85 / 37.75 | 122.34 / 90.38 | 98.84 / 82.52 | 148.37 / 118.63 | 0/8 |
| Flat pupil | 12.68 / 21.50 | 21.08 / 16.16 | 72.05 / 48.32 | 52.46 / 60.98 | 0/8 |

## What does 1,000 e⁻ imply?

The assumption specifies the peak pixel of a 2 ms nominal LLOWFS flat.
It gives [3.826 million e⁻ across the image](radiometry.csv). At an
assumed 80% QE this requires 2.391 × 10⁹ photons/s at the detector over
the ROI. The sibling satellite simulation's illustrative magnitude-one
reference gives 3.981 × 10⁷ photons/s, or a 16.65 e⁻ peak on the same
flat. The 1,000 e⁻ scenario is about 60 times brighter.

**The absolute rate remains unmeasured.** The simulator labels its source
flux as assumed. The GPI CAL2 alignment plan also identifies the alignment
source's near-IR flux as needed. A measured flat and matching dark with
known exposure, conversion gain, bandpass and camera settings would set
the electron scale. Converting that to photons requires the effective QE.
The scenario comparison does not establish an on-sky magnitude.

The [uniform detector simulation](detector.csv) agreed with the expected
variance to 0.81% across the three levels. At the nominal setting the
[dynamic SCC peak](charges.csv) reached 4,091 e⁻. At ten times that
brightness the same sequence reached 40,914 expected e⁻ and clipped
2,680 pixel reads across the seed 73 SCC trials. There was no clipping
in the other conditions.

## Can higher counts solve it?

RMS errors of the current-response fit across eight noise realizations
are in nm, with ranges across the two modes and two seeds. The target
is **0.005 nm**. Each branch has 80 ms integration in four disjoint
windows spread over 170 ms.

| LLOWFS flat peak | LLOWFS signal | LLOWFS null | SCC signal | SCC null |
| --- | ---: | ---: | ---: | ---: |
| 16.65 e⁻ | 63.80–79.71 | 59.90–91.47 | 15.81–21.06 | 11.61–24.69 |
| 1,000 e⁻ | 1.47–2.02 | 1.41–2.10 | 0.37–0.58 | 0.38–0.64 |
| 10,000 e⁻ | 0.35–0.48 | 0.34–0.43 | 0.12–0.15 | 0.11–0.15 |

The null compares two independent reads without injection. Its comparable
false signal highlights the noise contribution. Propagating independent
variances through the stored map gives an [optimistic noise estimate](noise-budget.csv)
of 0.329–0.401 nm for LLOWFS and 0.125–0.163 nm for SCC at each branch's
own mean full-well boundary. Even the smallest is 25 times the target.
This applies to this estimator and sampling budget. It is not a fundamental
sensitivity limit. A useful next test would compare noise-weighted fits
and longer integration of static modes separately from drift tracking.

## Verification

All 51 synthetic checks passed. CPU, [CUDA](recovery-cu.csv) and
[AMDGPU](recovery-amd.csv) agreed on all 224 [score decisions](parity.csv).
The maximum change in clean error against CPU was 1.67 × 10⁻⁷ nm on
CUDA and 2.08 × 10⁻⁵ nm on AMDGPU. Maximum relative arithmetic errors
against Float64 application of the stored maps were 2.53, 1.49 and
193.39 ppm for CPU, CUDA and AMDGPU respectively.

CUDA generated the common optical sequences. Each backend applied the
same maps to identical integrated observations and noise draws. Both
GPUs captured every CAL2 camera graph node. [Native propagation checks](native.csv)
independently exercised baseline, injection and one signed derivative
per camera on CPU and both GPUs. Relative image and derivative differences
against CPU stayed below 9.86 ppm and 0.131%. These sampled checks do
not constitute three independent end-to-end atmospheric runs.
