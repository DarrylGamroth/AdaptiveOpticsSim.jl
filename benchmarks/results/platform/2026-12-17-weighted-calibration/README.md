# CAL2 static integration and causal drift estimates

**Weighting helps, especially on SCC.** It reduced predicted detector
noise in all 64 comparisons and measured RMS error in 57 of 64 sets of
eight noise trials. None of the noisy estimates reached the 0.005 nm
target on fresh 200 ms atmospheric tracks. Keep both estimators offline.

The [methods](METHODS.md) and [analysis plan](ANALYSIS_PLAN.md) describe
the experiment and limitations. All results assume the exact response
at the current pupil and a comparison arm with identical atmosphere.
[The preceding study](../2026-12-17-state-calibration/README.md) showed
substantial errors when that response was just 2 ms old. This experiment
isolates detector noise in favorable conditions. Neither brightness has
an absolute hardware calibration.

## Static offsets

The two GPI2 sequences averaged 53.39 and 52.38 nm corrected RMS.
The table shows predicted detector standard deviation in nm, expressed
as seed 75 / 76. The final column gives the reduction from weighting at
200 ms. The injection is 0.10 nm in absolute value.

| Camera | Flat peak e⁻ | Weighted 20 ms | Equal 200 ms | Weighted 200 ms | Reduction |
| --- | ---: | ---: | ---: | ---: | ---: |
| LLOWFS | 1,000 | 1.392 / 1.442 | 0.459 / 0.492 | 0.436 / 0.467 | 4.9–5.1% |
| SCC | 1,000 | 0.441 / 0.555 | 0.141 / 0.154 | 0.127 / 0.136 | 10.3–11.7% |
| LLOWFS | 4,000 | 0.495 / 0.521 | 0.181 / 0.195 | 0.156 / 0.168 | 13.7–13.9% |
| SCC | 4,000 | 0.162 / 0.196 | 0.062 / 0.068 | 0.047 / 0.051 | 23.7–25.7% |

At 4,000 e⁻, the actual [noisy static errors](scores-cpu.csv) after
200 ms with weighting were 0.114 / 0.170 nm for LLOWFS and 0.053 /
0.055 nm for SCC. No simulated read clipped. The number of noise draws
is small. The covariance calculation avoids choosing a window from a
lucky draw.

## Drift tracking

The [trailing harmonic fits](estimates-cpu.csv) know the frequency,
but must infer amplitude and phase using only completed exposures.
The table gives **measured RMS error** in nm for the weighted fits,
scored at the same seven readout times for all widths.

| Camera | Flat peak e⁻ | 20 ms | 40 ms | 80 ms |
| --- | ---: | ---: | ---: | ---: |
| LLOWFS | 1,000 | 2.54 / 2.63 | 1.82 / 1.71 | 0.861 / 1.09 |
| SCC | 1,000 | 0.511 / 0.590 | 0.306 / 0.384 | 0.232 / 0.272 |
| LLOWFS | 4,000 | 0.859 / 0.961 | 0.637 / 0.677 | 0.301 / 0.429 |
| SCC | 4,000 | 0.185 / 0.225 | 0.123 / 0.147 | 0.094 / 0.109 |

The longest tested drift window gave the lowest error on both tracks.
Even its best noisy result is nearly 19 times the target. A static
average over an entire 200 ms period would cancel this 5 Hz signal.
The harmonic estimator retains it, but depends on the known frequency
and stability of the drift during the fit.

## How long would static integration take?

The [conditional forecast](forecast-cpu.csv) includes the observed
clean bias and the propagated variance of the 200 ms weighted fit.
The following are estimated seconds to 0.005 nm RMS **if the same
optical sequence repeats exactly with independent detector noise**.

| Flat peak | LLOWFS | SCC |
| --- | ---: | ---: |
| 1,000 e⁻ | 1,526 / 1,747 s | 129 / 148 s |
| 4,000 e⁻ | 196 / 225 s | 18.2 / 20.6 s |

A separate [accumulated-charge simulation](accumulated-cpu.csv) gave
the following weighted RMS errors in nm for eight new paired draws
at each duration. These repeat the same atmosphere with fresh detector
noise. The durations are equivalent exposure totals, not continuous
long atmospheric observations.

| Camera | Flat peak e⁻ | 20 s | 200 s | 2,000 s |
| --- | ---: | ---: | ---: | ---: |
| LLOWFS | 1,000 | 0.04755 / 0.04407 | 0.01782 / 0.00744 | 0.00545 / 0.00463 |
| SCC | 1,000 | 0.00712 / 0.01518 | 0.00315 / 0.00303 | 0.00151 / 0.00173 |
| LLOWFS | 4,000 | 0.01783 / 0.01580 | 0.00728 / 0.00230 | 0.00192 / 0.00166 |
| SCC | 4,000 | 0.00327 / 0.00504 | 0.00111 / 0.00120 | 0.00056 / 0.00056 |

At 4,000 e⁻ the SCC trial narrowly missed on one seed at 20 s and
passed both at 200 s. LLOWFS split at 200 s and passed both at 2,000 s.
At 1,000 e⁻ one LLOWFS trial still missed at 2,000 s. A predicted
time to threshold describes an expectation, not a guarantee for eight
draws or an operating recommendation. Stability of the calibration and
static aberration over those intervals remains untested.

## Verification

All 78 focused Julia checks passed, including a direct pixel-space
comparison, separate signal injections, a future-frame perturbation
and independent charge aggregation. Each backend passed all 128 clean
recovery cases. None of the corresponding noisy cases passed. The
maximum clean error was below 0.000394 nm.

[CPU](scores-cpu.csv), [CUDA](scores-cu.csv) and [AMDGPU](scores-amd.csv)
used the same CUDA-rendered camera observations and keyed detector
draws. Each device applied the weighted and equal-weight pixel projections.
The reduced temporal fits ran on the CPU. [Score parity](parity.csv)
shows maximum absolute changes in clean error against CPU of
2.72 × 10⁻⁷ nm for CUDA and 1.70 × 10⁻⁵ nm for AMDGPU.

Both GPUs captured all CAL2 camera nodes. [Native optical checks](native.csv)
repropagated the reference, both injections and all four directions at
one time per camera on CPU and AMDGPU. Image differences against CPU
were below 10.7 ppm and individual derivative differences below 0.121%.
The full atmospheric sequences were generated once on CUDA.

For the longer conditional checks, [all 24 decisions agreed](accumulation-parity.csv)
across [CPU](accumulated-cpu.csv), [CUDA](accumulated-cu.csv) and
[AMDGPU](accumulated-amd.csv). The maximum change in RMS error against
CPU was below 2.42 × 10⁻⁷ nm.

**Recommendation.** Keep noise weighting as the reference for future
offline fits. Before choosing an integration time, measure the detector
rate and how long the response remains calibrated. Test an estimate
of that response from available fast-loop telemetry before considering
feedback. The known-frequency drift fit still misses the target even
with the exact response.
