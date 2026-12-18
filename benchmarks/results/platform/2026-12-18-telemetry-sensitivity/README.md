# CAL2 optical sensitivity from GPI2 telemetry

**Do not use the reconstructed GPI2 pupil as CAL2's reference.**
Same-frame Pyramid measurements improve the predicted sensitivity matrix
in all 20 camera cycles compared with flat calibration. They leave a large
unexplained image component. With no CAL2 aberration injected, a fit can
interpret that component as hundreds of nm. Those numbers diagnose a
failed linear estimate and have no physical interpretation as wavefront
measurements.

This [simulation](METHODS.md) uses two training and two independent test
atmospheres. It tests one instantaneous two-mirror estimator. It does
not establish a limit for all telemetry estimators. The
[weighted study](../2026-12-17-weighted-calibration/README.md) assumed
that both the derivative and the unperturbed reference image were known.
This experiment relaxes those assumptions separately.

## How much information is available?

A [least-squares fit](gains.csv) on seeds 77 and 78 gave gains of 0.3270
for the woofer and 0.2822 for the tweeter. Held-out [pupil errors](pupil.csv)
in nm RMS, after piston removal, were

| Test seed | Flat | Raw reconstruction | Fitted | Fitted, 0.5 ms late |
| --- | ---: | ---: | ---: | ---: |
| 79 | 51.73 | 61.97 | 49.75 | 53.55 |
| 80 | 52.90 | 62.45 | 50.74 | 54.45 |

Even a one-sample delay lost the small improvement. Optical predictions
below use the favorable same-frame estimate. The median relative
[response matrix error](response.csv) fell from 90.7% to 83.8% for
LLOWFS and from 93.3% to 79.1% for SCC. The median image residual
after subtracting the predicted reference was still 1,215 and 516 times
the norm of the respective 0.10 nm static signals.

## Recovering static offsets and drift

Each entry is RMS error in nm for seed 79 / 80. The table excludes
CAL2 detector noise. The first three columns of results use a paired
reference, with identical weights and inputs. The last column uses
telemetry for both the derivative and reference. Drift refers to the
known-frequency 5 Hz fit evaluated at the end of each trailing window.

| Camera and window | True response | Flat response | Telemetry response | Telemetry for both |
| --- | ---: | ---: | ---: | ---: |
| LLOWFS static 100 ms | 0.00017 / 0.00014 | 0.00388 / 0.00251 | 0.00788 / 0.00945 | 169.82 / 383.15 |
| SCC static 100 ms | 0.000007 / 0.000002 | 0.00440 / 0.00891 | 0.133 / 0.0807 | 9.61 / 5.48 |
| LLOWFS drift 80 ms | 0.000047 / 0.00012 | 0.00904 / 0.01158 | 0.00321 / 0.01396 | 165.41 / 40.84 |
| SCC drift 80 ms | 0.000061 / 0.00023 | 0.05815 / 0.02835 | 0.151 / 0.152 | 7.07 / 7.07 |

Across [all window lengths](scores-cpu.csv), the 0.005 nm threshold
was met in 28/28, 6/28, 1/28 and 0/28 cases respectively. A smaller
matrix error alone does not guarantee a better inverse. For SCC, using
the telemetry derivative with a paired reference increased clean error
in all 14 comparisons to the flat derivative but reduced noisy error
in all 14. At the assumed 1,000 e⁻ peak, no method met the threshold
with detector noise, even with the true state. The absolute CAL2 photon
rate remains unmeasured.

**The zero-injection control explains the largest failure.** In the
first LLOWFS cycle a [direct pixel solve](direct.csv) returned −116.64 nm
for zero and −116.51 nm for +0.10 nm. Only 0.129 nm of the fitted
difference came from the injection. Longer integration alone cannot
be assumed to remove this error.

A useful next experiment would estimate the reference in CAL2 image
space from a short history of GPI2 measurements and applied commands.
Validate on new skies with the same zero-injection test before attempting
to close a loop. The present study changes no controller settings.

## Numerical checks

CPU, CUDA and AMDGPU agreed on all [112 decisions per backend](parity.csv)
for both clean and noisy recovery. The maximum clean RMS difference
from CPU was 0.000000208 nm on CUDA and 0.0000192 nm on AMDGPU.
The full temporal reconstruction used the same CUDA optical sequence.
Independent [true](native.csv) and [predicted](native-model.csv) optical
samples from all three arms agreed within 1.04 × 10⁻⁵ relative image
error, 9.31 × 10⁻⁶ relative flux error and 0.153% relative derivative
error. Both GPU graphs required capture.

The large synthetic-reference offset exposed a separate
[precision issue](precision.csv). Widening both stored Float32 operands
for the pixel projection changed individual AMDGPU LLOWFS null estimates
by up to 0.0111 nm. In the first cycle, widening reduced the largest
discrepancy against an independent Float64 pixel solve from 0.00483 nm
to less than 0.00000030 nm. This rules out accumulation precision as
the explanation for the large false signal in that cycle.

All 95 focused Julia checks passed. The original AMDGPU process exited
with signal 15 after the native checks and five preliminary projections.
A fresh process completed all ten projections at both precisions from
the saved optical data. The cause of the interruption is unknown.
