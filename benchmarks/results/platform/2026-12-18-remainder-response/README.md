# Is the CAL2 remainder response linear?

**Linear leakage dominates both sensors.** After removing the four mirror
modes from the pupil, the local linear response still predicts most of
the apparent downstream aberration. At full amplitude the departure from
that prediction is 6.9% of the LLOWFS signal RMS and 8.4% of the SCC
signal RMS. The departure itself is much larger than the 0.005 nm goal.

The [three replays](../2026-12-18-modal-leakage/README.md) separated
leakage from mixing between two parts of the pupil. Here we hold the
fitted part at zero and measure nonlinearity **within the remaining
wavefront**. We flip only that wavefront about the flat and keep the
four-mode inverse fixed. The remainder is orthogonal to the fitted modes
in the physical pupil. Its camera response can still project onto the
same four calibration columns.

## What changed with amplitude?

All values are nm RMS across eight signed window means on four simulated
skies. No downstream aberration or CAL2 detector noise was added.
LLOWFS scores mode 1 and SCC scores mode 29. The local linear estimate
uses a central difference at 1/16 of the wavefront amplitude.

| Sensor | Scale | Positive response | Linear estimate | Even response | Excess odd response | Departure from linear |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| LLOWFS | 1 | 207.700 | 206.970 | 14.991 | 3.555 | 14.420 |
| LLOWFS | ½ | 104.188 | 103.485 | 3.911 | 0.429 | 3.800 |
| SCC | 1 | 0.47394 | 0.47184 | 0.00775 | 0.03948 | 0.03969 |
| SCC | ½ | 0.23589 | 0.23592 | 0.00201 | 0.00529 | 0.00560 |

The even response survives sign reversal. The excess odd response is
the part that changes sign beyond the estimated linear term. Their
signed sum is the departure from linearity. Calculate it before taking
RMS because the terms can cancel. Subtracting the first two RMS columns
would substantially understate the error.

* **LLOWFS** has a large even contribution. Halving the amplitude
  reduced it by a factor of 3.83, close to quadratic scaling.
* **SCC** has a larger nonlinear odd contribution. Halving the amplitude
  reduced it by a factor of 7.47, close to cubic scaling. A sign flip
  at one amplitude would have classified this response as odd along
  with the linear leakage.

These ratios are consistent with low-order behavior. They do not identify
a unique polynomial or a particular optical element. The slope between
the full and half scales changed by 2.70 nm for LLOWFS and 0.02894 nm
for SCC. Halving the short difference step from 1/8 to 1/16 changed
the estimated local slope by 0.0405 and 0.000692 nm respectively.

## Variation across skies

Full-amplitude RMS of the two windows per sky, in nm.

| Sky | LLOWFS response | Linear | Departure | SCC response | Linear | Departure |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 89 | 338.41 | 340.60 | 6.70 | 0.327 | 0.318 | 0.0181 |
| 90 | 132.97 | 124.78 | 20.92 | 0.317 | 0.304 | 0.0560 |
| 91 | 80.37 | 93.91 | 15.83 | 0.453 | 0.470 | 0.0473 |
| 92 | 184.12 | 175.91 | 9.93 | 0.697 | 0.690 | 0.0245 |

The ranking holds on both interleaved subsets of times. Individual
windows can behave differently. In the first window of sky 91 the
linear SCC estimate was +0.0174 nm while the actual response was
−0.0447 nm. The [signed windows](windows.csv) and [RMS summary](summary.csv)
include all four output modes. Sampling uses 16 times per 160 ms window.
This is a diagnostic of the estimator on the simulated skies.

## Numerical sensitivity

The [regenerated loop summaries](tracks.csv) matched the prior run
byte for byte. All 128 [remainder RMS values](pupils.csv) matched.
The largest fitted coefficient remaining after the split was
4.71 × 10⁻⁷ nm. The positive full-scale replay differed from the
[previous estimates](prior.csv) by at most 0.00186 nm in LLOWFS mode 1
and 0.000800 nm in SCC mode 29.

The additional [CUDA piston check](piston.csv) removed a spatially
uniform OPD before rendering. This should leave ideal intensity unchanged.
It changed the full-amplitude SCC slope difference by 0.000079 nm RMS
across window means, well below the measured 0.02894 nm. The local SCC
slope was more sensitive, shifting by 0.00048 nm RMS across window means
and up to 0.00533 nm at one instant. Using 1/8 instead of 1/16 for the
slope gave 0.03913 nm full-scale SCC departure and 0.00534 nm at half
scale. The latter is too close to the target for a reliable threshold
decision from this sample.

## CPU and GPU verification

All 144 regression checks passed. Both GPUs captured the optical graphs.
CUDA supplied all 3,072 signed images for the main comparison. CPU and
AMDGPU independently rendered 96 matching images each, covering every
sky, arm, sign and amplitude at four selected pupils.

| Largest native difference from CPU | CUDA | AMDGPU |
| --- | ---: | ---: |
| Relative intensity | 1.10 × 10⁻⁵ | 2.59 × 10⁻⁶ |
| Relative flux | 9.43 × 10⁻⁶ | 2.60 × 10⁻⁶ |
| Signed estimate, nm | 0.00121 | 0.000722 |
| Slope at 1/16, nm per unit scale | 0.00350 | 0.00283 |

The [native comparisons](native.csv) include optical rounding. On the
same input images, the [three projections](parity.csv) agreed to within
1.13 × 10⁻¹¹ nm across 4,096 rows with both signs. Separate known flat
injections on [CPU](injection-cpu.csv), [CUDA](injection-cu.csv) and
[AMDGPU](injection-amd.csv) recovered the scored ±0.1 nm signals within
0.000102 nm.

## Next experiment

Measure which additional mirror directions produce the largest camera
overlap with the four current columns. Fit those directions jointly as
nuisance terms and test on independent skies with zero and known nonzero
injections. Check conditioning and noise gain before accepting a larger
inverse. Even perfect subtraction of the local linear estimate would
leave the nonlinear departures measured here. No controller, deployed
calibration or production algorithm changed.

[Methods and reproduction](METHODS.md) · [Analysis plan](ANALYSIS_PLAN.md)
