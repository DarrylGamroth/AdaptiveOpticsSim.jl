# CAL2 atmospheric error floor

**Faster chopping helps SCC, but timing alone leaves a large false signal.**
The best sequential SCC schedule without probes reported 0.526 nm RMS
in mode 29, 105 times the 0.005 nm target. For LLOWFS the best result
was 7.64 nm RMS in mode 1 with probes. No sky passed at any of the 246
sequential settings or 82 simultaneous controls.

These are false estimates of a static downstream aberration when none
was injected. The [experiment](METHODS.md) retains GPI2 detector noise
and feedback, and omits CAL2 detector noise. It measures the floor of
these four-mode flat estimators on four simulated skies. A hardware
sensitivity limit or an optimum with realistic photon counts cannot
be inferred from this experiment.

## Timing sweep

Each estimate covers 160 ms. The table shows back-to-back reads with
equal total observing time. At each exposure duration e, SCC alternates
fringed and unfringed every e. The two probe signs start e apart on
LLOWFS and 2e apart on SCC. RMS includes both rotations on each sky
and all read orders. Values are in nm.

| Exposure (ms) | LLOWFS ordinary | LLOWFS probed | SCC ordinary | SCC probed |
| ---: | ---: | ---: | ---: | ---: |
| 0.5 | 206.6 | 7.64 | 0.526 | 2.52 |
| 1 | 206.6 | 8.34 | 0.551 | 3.62 |
| 2 | 206.6 | 10.95 | 0.549 | 4.31 |
| 2.5 | 206.6 | 9.03 | 0.667 | 4.99 |
| 5 | 206.6 | 16.40 | 0.800 | 4.94 |
| 10 | 206.6 | 57.32 | 0.954 | 12.67 |

At 0.5 ms the individual sky scores were as follows.

| Seed | LLOWFS probed | SCC ordinary | SCC probed |
| ---: | ---: | ---: | ---: |
| 89 | 5.33 | 0.769 | 3.35 |
| 90 | 7.32 | 0.480 | 1.76 |
| 91 | 8.79 | 0.490 | 1.09 |
| 92 | 8.61 | 0.211 | 3.16 |

These settings minimize the pooled score and the worst sky in their
respective sweeps. A fixed forward order can rank settings differently.
For example, ordinary SCC reached 0.410 nm in forward order at 0.5 ms
exposure and 1 ms chop lag. The fastest cadence tested has only one
upstream sample per read and assumes instantaneous switching.

### Varying one timing parameter at a time

The [full sweep](floor-cpu.csv) also uses one centered group per 40 ms
slot, holding read count fixed. Centering means that changing a delay can
change which part of the atmosphere is sampled.

* **Exposure duration.** At 10 ms chop lag and 20 ms sign lag, increasing
  each SCC probe read from 0.5 to 2 to 10 ms reduced the error from
  23.67 to 20.60 to 12.67 nm. Short reads help most when they also
  enable more frequent alternation.
* **Chop cadence.** With ordinary 2 ms SCC reads, moving the second arm
  from 2 to 5 to 10 ms later raised the error from 1.25 to 1.41 to
  1.86 nm. The simultaneous control gave 0.637 nm.
* **Probe separation.** At 2 ms LLOWFS exposure, start separations of
  2, 10 and 30 ms gave 32.6, 60.2 and 120.3 nm. Probed SCC with 2 ms
  exposure and chop lag gave 10.56, 7.98, 9.09 and 5.32 nm at 4, 10,
  20 and 30 ms separation. There is no common monotonic rule.

## What remains at simultaneous sampling?

Reversing the read orders separates the matched-state part of the
estimate from terms that change sign with the order. See the
[decomposition](METHODS.md) and [signed data](trace-cpu.csv).
With full duty cycle the matched contribution is invariant across the
six cadences because each state then samples every time in the control.

* At the fastest ordinary SCC cadence the matched term is 0.525 nm
  and the chop term is 0.0354 nm. Over 99% of the mean square error
  remains in the matched term. This is the strongest reason to focus
  next on the atmospheric reference.
* For probed SCC, the term odd in **both** chop and sign order drops
  from 12.62 nm at 10 ms to 2.37 nm at 0.5 ms. It still dominates
  the 0.868 nm matched term.
* For probed LLOWFS, reducing the exposure and sign separation from
  2 ms to 0.5 ms cuts the sign-order term from 8.78 to 3.95 nm. The
  matched term stays at 6.54 nm.

### Are these actual wavefront amplitudes?

The mean post-settling pupil RMS was 51.1–53.3 nm across the four
[distinct tracks](distinctness.csv). Each track included actuator
clipping. The ordinary LLOWFS inversion giving 206.6 nm is far outside
its small-signal calibration. Its invariance to contiguous exposure
length follows from averaging all the same unchopped samples.

Two extra checks investigated this large estimate. On a flat, the
[ordinary fit](ordinary-flat.csv) recovered +0.10 nm in mode 1 within
0.000059 nm. The [time-mean physical pupil](pupil.csv), projected
directly onto the same four piston-removed mirror directions, contained
2.91 nm RMS in mode 1 and 0.915 nm in mode 29 across the eight rotations.
Thus the large LLOWFS number is an estimator output. Its origin cannot
be assigned to a specific optical term from this test.

## Verification

All 1,496 analytic checks passed. The separate [probe calibration](conditioning.csv)
recovered the scored flat injections within 0.00079 nm. [Direct pixel
integration](pixel-check.csv) agreed with projecting first within
6 × 10⁻¹³ nm on the first rotation.

CUDA rendered 23,040 images. Both GPU optical paths required capture.
CPU and AMDGPU each independently rendered 36 anchor images. The worst
[native differences](native.csv) against CPU were 1.11 × 10⁻⁵ relative
in intensity, 9.47 × 10⁻⁶ in flux and 0.0272% in signed probe differences.
At these times the [scored modes](native-modes.csv) differed by at most
0.00161 nm for an ordinary sample and 0.000752 nm for a single probe
block. This sample check does not bound an entire native rotation.

The complete common-image projection on [CPU](floor-cpu.csv),
[CUDA](floor-cu.csv) and [AMDGPU](floor-amd.csv) gave identical pass
counts. Across 10,496 signed rows, the largest [backend difference](parity.csv)
was 4.78 × 10⁻¹¹ nm. The shared timing reduction ran on CPU.

## Next experiment

Keep ordinary SCC as the baseline. On new skies, separate residual
pupil content in the four mirror directions from leakage outside those
directions by replaying each component separately and together. Compare
the three responses to quantify nonlinear mixing. Use the true pupil
only for diagnosis. Then test a reference correction using quantities
available to the RTC, including clipping telemetry. Check zero injection
and known static recovery together before choosing a cadence with detector
noise. No calibration, controller or deployment changed.
