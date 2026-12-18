# Can GPI2 history predict the CAL2 reference image?

**Keep the predictor offline.** Even with the correct optical sensitivity
provided by the simulator, none of the learned references met the
0.005 nm RMS criterion for zero injection, static recovery or 5 Hz drift.
Knowing which physical mirror commands were applied helped LLOWFS on these
two skies. That improvement did not carry over consistently to SCC.

We trained on four independent skies, selected regularization by holding
out one training sky at a time, and tested on two new skies. The most
complete model used current measurements, 2 and 4 ms measurement lags,
applied commands and their 4 ms change. See the [methods](METHODS.md)
and [analysis plan](ANALYSIS_PLAN.md) for timing and controls.

## Zero-injection result

The table shows the false modal signal in nm RMS without aberration or
CAL2 detector noise, in seed 85 / 86 order. The static window spans the
whole 100 ms test sky. Drift uses both available 80 ms trailing windows.
The matched control is zero throughout.

| Camera and fit | Training mean | Measurement history | With mirror commands |
| --- | ---: | ---: | ---: |
| LLOWFS static | 157.4 / 106.0 | 155.9 / 100.3 | 135.9 / 63.0 |
| SCC static | 3.036 / 0.676 | 3.504 / 0.885 | 3.167 / 0.760 |
| LLOWFS drift | 45.09 / 60.92 | 45.02 / 62.23 | 40.16 / 49.13 |
| SCC drift | 0.631 / 3.685 | 0.451 / 3.810 | 0.464 / 3.763 |

Across all widths the command model reduced clean null RMS relative to
the training mean in 12/14 LLOWFS and 4/14 SCC cases. Its median
[relative image residual](images-cpu.csv) was 0.32% smaller for LLOWFS
and 4.59% larger for SCC. Its residual was still 1,175 and 586 times
the corresponding static differential signal in median pixel norm.
Large fitted values indicate failure of the linear inverse outside its
working range. They do not measure physical aberrations of that size.

## Recovery

With a noiseless matched reference all 28 clean recovery cases passed.
The worst error was 0.000334 nm. All four estimated reference methods
failed all 28 cases each. The best clean measurement-plus-command result
was 0.464 nm, about 93 times the target. Across the [signed estimates](estimates-cpu.csv),
subtracting each corresponding clean null recovers the matched result
to within 10⁻⁸ nm. This diagnostic requires the unobservable zero-injection
image, so it is unavailable in normal operation.

With eight detector noise trials per case at the assumed 1,000 e⁻ flat
peak, even the best matched result had 0.150 nm RMS error. The absolute
CAL2 rate remains uncalibrated. [CPU](scores-cpu.csv), [CUDA](scores-cu.csv)
and [AMDGPU](scores-amd.csv) tables include every window, noisy nulls
and detector-only predicted noise.

A useful next test is a small, known, alternating mirror probe that
measures the local response during operation. Check zero-injection
rejection on changing skies before fitting a controller. The evidence
here concerns a linear estimator and short histories. It cannot rule
out all possible telemetry models.

## Backend verification

All [140 score rows per backend](parity.csv) agreed on pass or fail.
Maximum clean RMS differences relative to CPU were 5.12 × 10⁻¹³ nm
on CUDA and 4.64 × 10⁻¹² nm on AMDGPU. The full sequence used common
CUDA optics with independent Float64 image prediction and pixel projection
on each backend. [Native optical samples](native.csv) covered all three
arms, with relative differences at most 1.05 × 10⁻⁵ in images, 9.43 × 10⁻⁶
in flux and 0.129% in the response. Both GPU graph preparations required
capture. These are numerical checks only. All 121 focused Julia tests passed.

The CUDA process was interrupted during seed 83. Its partial output was
replaced by a fresh replay from reset. The four already completed records
were retained. The remaining records and optical rendering completed in
the restarted process. The CPU-only differential extension was merged
during this study and was never called by the history experiment.
