# Paired CAL2 aberration recovery

**Keep the calibration offline.** Only one of four modes passed the 5%
criterion on both clean tracks. With independent detector noise, none
did. Temporal averaging reduced noise but did not isolate these signals
at the assumed photon rate. A matched atmospheric baseline is already
more information than a single live detector provides.

[Methods and reproduction](METHODS.md) cover the paired inputs, exposure
timing, detector assumptions, training and controls. [The plan](ANALYSIS_PLAN.md)
precedes scoring. These are simulations, with no hardware commands.

## What was recovered

The mean corrected pupil RMS was 55.02 and 50.47 nm for seeds 71 and 72.
Static and drifting aberrations were injected together downstream of GPI2,
with a 0.10 nm peak per direction. Fit the constant, sine and cosine to
each output over 160 ms and include spurious components in the error.
A perfect fit scores zero and predicting zero scores 100%.
The [input check](injection.csv) recovered the injected coefficients
from the rounded pupil differences within 7.8 × 10⁻⁷ nm absolute error.

Clean [harmonic errors](harmonics.csv) for CPU reconstruction of the
common image pairs are below. Training used only seeds 31–34. Seeds 71
and 72 were also scoring seeds in the preceding atmospheric study.

| Branch and injected coefficient | Flat 71 | Flat 72 | Corrected 71 | Corrected 72 |
| --- | ---: | ---: | ---: | ---: |
| LLOWFS 1, +0.10 nm | 29.04% | 59.08% | 79.67% | 113.48% |
| LLOWFS 2, −0.10 nm sine | 123.94% | 16.83% | 80.65% | 22.56% |
| SCC 29, −0.10 nm | 14.20% | 3.55% | 19.00% | 14.03% |
| SCC 30, +0.10 nm cosine | 4.51% | 5.07% | **3.46%** | **2.95%** |

The corrected map recovered the 5 Hz cosine at 0.0978 and 0.0972 nm.
For static SCC on seed 72 the intercept looked good at −0.1016 nm,
but spurious sine and cosine terms of −0.0084 and −0.0111 nm caused a
failure. A single time average would hide this leakage.

The measured [response](responses.csv) changed by 81.2% for LLOWFS
and 13.7% for SCC from flat to the mean over 16 corrected training
pupils. Each inverse reconstructs its own four linear columns within
4 × 10⁻¹⁵. On [frozen test pupils](frozen.csv), a response measured at
that very pupil recovered the static two-component vectors within
0.27–0.44% relative error. The fixed corrected map missed by 5.6–98.4%
on those same images. The sensor response depends on the operating
point even with no temporal change or detector noise. Calibrating on
the exact test pupil is a diagnostic and is unavailable in operation.

## What averaging buys

[Windowed errors](windows.csv) are in nm RMS against equivalently
averaged truth. The table uses the corrected map, independent detector
noise in the two arms and eight trials. Each entry gives seed 71 / 72.
The full trailing window is centered 80 ms before the last readout.

| Output | Native | 160 ms window |
| --- | ---: | ---: |
| LLOWFS static | 6.03 / 6.27 | 0.33 / 0.93 |
| LLOWFS drift | 6.50 / 6.05 | 0.79 / 0.73 |
| SCC static | 29.47 / 33.78 | 11.32 / 10.16 |
| SCC drift | 9.33 / 7.95 | 2.63 / 2.47 |

Even the smallest full-window error exceeds the injected peak. Without
any injection the RMS norm of the false harmonic vector was 1.32–1.81 nm
on LLOWFS and 7.98–25.31 nm on SCC. The noisy injected errors were
1.39–1.75 and 7.38–24.78 nm respectively. These figures depend on the
assumed 1,000 e⁻ low flat peak and detector model. They do not establish
an instrument sensitivity limit. Before choosing a gain, measure the
photon rate and detector noise and test response variation over a wider
set of independent pupils.

## Numerical checks

CPU, CUDA and AMDGPU applied both maps and temporal weights to the same
80 low exposures and 15 rolling pairs per track from CUDA. All three
made the same pass/fail decisions. Clean fitted coefficients differed
from CPU by at most 2.99 × 10⁻⁸ nm on CUDA and 4.70 × 10⁻⁷ nm on AMDGPU.
Relative errors for the combined Float32 projections compared with
Float64 evaluation of the same stored maps were at most 0.54, 0.51 and
7.58 ppm respectively on the common images.

Both GPUs captured all CAL2 camera graph nodes. AMDGPU independently
propagated the first 20 ms of each arm per seed. These [native comparisons](native.csv)
differed from CUDA by ≤11.37 ppm in raw exposures, ≤0.052% after paired
subtraction and chopping, and ≤0.000032 nm RMS in clean estimates with
the corrected map. CPU independently propagated a full 2 ms low exposure
and one sample from each SCC state per arm and seed. The full CPU and
AMDGPU recovery tests used the common CUDA exposures. This separates
reconstructor precision from the much more expensive optical comparison.

### Why CUDA differed more from CPU

The [earlier maximum](../2026-12-17-residual-calibration/optics-cu.csv)
was a relative image norm, not the largest error of an individual
pixel. Across both seeds and both arms the maximum raw image errors
were 10.23 ppm on CUDA and 2.58 ppm on AMDGPU against CPU. After paired
subtraction the relative errors were at most 0.075% on either GPU.

In the new [seed 72 fringed anchor](anchors.csv) the injected
image differed by 10.23 ppm. Total flux was 9.29 ppm below CPU.
Rescaling to match flux for diagnosis reduced the image error to
3.81 ppm. The unperturbed image gave almost identical figures. No such
rescaling was used for estimation.

As an independent check, [round trips](roundtrip.jl) transform the same
random ComplexF32 array forward and backward with a 1/n factor after
each transform. Exact arithmetic preserves energy. Signed energy drift
in ppm after 24 pairs was

| Grid | [CPU](fft-cpu.csv) | [CUDA](fft-cu.csv) | [AMDGPU](fft-amd.csv) |
| --- | ---: | ---: | ---: |
| 3072² SCC | −4.57 | −12.52 | −2.72 |
| 4096² LLOWFS | −6.25 | −12.02 | −8.67 |

At 3072² CUDA thus lost 7.95 ppm more energy than CPU, while AMDGPU
lost 1.85 ppm less. At 4096² the relative losses were 5.77 and 2.42 ppm.
Both the direction and scale agree with the optical flux differences.
The FFT implementations accumulate different Float32 rounding errors.
This provides evidence for a substantial FFT contribution. The isolated
probe omits the actual train's phases, apertures, pixel integration and
changing fields, so it cannot attribute the entire discrepancy or establish
CPU as ground truth. The two GPUs' larger relative disagreement after
paired subtraction is expected because the differential image is small.
Its measured effect on the estimates is far below the recovery errors.
