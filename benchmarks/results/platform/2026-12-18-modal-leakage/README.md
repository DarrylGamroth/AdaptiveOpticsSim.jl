# What drives the CAL2 false signal?

**LLOWFS is dominated by leakage from outside the four fitted modes.
SCC senses actual residual OPD in those modes, partly cancelled by
leakage.** Mixing between the two fields is smaller in both sensors,
but exceeds the 0.005 nm error goal in both.

The three replays use exactly the same corrected GPI2 pupils. The target
downstream aberration is zero. Numbers below are RMS of signed window
means in nm over four simulated skies, two 160 ms windows per sky and
16 sampled times per window. The ordinary estimator uses simultaneous
SCC states, no alternating probes and no CAL2 detector draws. The GPI2
loop retains detector noise, feedback and clipping.

| Quantity | LLOWFS mode 1 | SCC mode 29 |
| --- | ---: | ---: |
| Physical pupil coefficient | 2.954 | 0.929 |
| Fitted modes alone | 2.929 | 0.928 |
| Orthogonal remainder alone | 207.701 | 0.474 |
| Interaction between the two fields | 0.317 | 0.0535 |
| Original pupil | 206.045 | 0.610 |

The interaction is the original camera response minus the two isolated
responses plus the flat, projected through the same inverse. The signed
terms add at every sample. Their RMS magnitudes cannot be added. See
[methods](METHODS.md), [window estimates](windows.csv) and [summary](summary.csv).

## Interpretation

* **LLOWFS.** The isolated modal response agreed with the true pupil
  coefficient to 0.0624 nm RMS. The remainder had less than 0.0000005 nm
  of the fitted modes left after Float32 conversion, yet produced
  207.7 nm RMS of apparent mode 1. This explains the scale of the
  [previous 206.6 nm estimate](../2026-12-18-atmospheric-floor/README.md).
  The error is in interpreting the image with a four-mode flat fit.
  The remainder response can include both linear leakage and nonlinear
  effects within the remainder itself.
* **SCC.** The isolated mode 29 estimate matched the projected pupil
  coefficient to 0.00380 nm RMS. The remainder had the opposite sign
  in all eight window means. Combining the two isolated estimates
  reduced the RMS from 0.928 to 0.659 nm. The interaction reduced it
  further to 0.610 nm. This cancellation is a poor basis for a controller.
  Even a perfect subtraction of the in-mode response would leave the
  remainder and interaction at 0.502 nm RMS.

| Sky | LLOWFS remainder | LLOWFS full | SCC modal | SCC remainder | SCC mixed | SCC full |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 89 | 338.41 | 334.31 | 1.202 | 0.327 | 0.064 | 0.928 |
| 90 | 132.97 | 131.02 | 0.713 | 0.317 | 0.036 | 0.439 |
| 91 | 80.37 | 78.96 | 0.770 | 0.453 | 0.068 | 0.600 |
| 92 | 184.12 | 186.16 | 0.948 | 0.697 | 0.038 | 0.275 |

## Sampling limits

The two interleaved eight-sample subsets retained the same ranking of
terms. Full LLOWFS estimates were 209.64 and 203.99 nm RMS. Full SCC
estimates were 0.710 and 0.543 nm. The earlier 320-sample matched SCC
estimate was 0.525 nm. Use that earlier study for the cadence sweep.
The present sample resolves the leading contributions but leaves
uncertainty in their magnitudes.

Mean corrected pupil RMS was 51.10–53.27 nm across the four
[distinct tracks](distinctness.csv). Each sky's mean was within 0.022 nm
of the preceding study, although closed-loop trajectories differed.

**Keep propagation inside exposure integration.** At the same 16 times,
propagating the averaged wavefront instead of averaging rendered
intensities changed the full estimate by 13.33 nm RMS on LLOWFS and
0.0649 nm on SCC. The [averaging control](averaging.csv) isolates this
effect from the choice of sample times.

## Numerical checks

* All 126 analytic and indexing checks passed. After Float32 conversion,
  the largest [recomposition error](pupils.csv) was 0.000114 nm and the
  largest residual fitted coefficient was 4.71 × 10⁻⁷ nm.
* All nodes in the Radeon optical graphs were captured. For the main
  replays the Radeon rendered 136 sets of nine images. CPU independently
  rendered one complete set per window, 72 images in total. The largest
  [native errors](native.csv) were 2.60 × 10⁻⁶ relative in intensity and
  2.61 × 10⁻⁶ in flux. The largest difference across scored terms was
  0.00114 nm in the SCC interaction.
* [CPU](injection-cpu.csv) and [AMDGPU](injection-amd.csv) both recovered
  the scored ±0.1 nm flat injections within 0.000102 nm. A common inverse
  and separate native flats were used.
* Projecting the complete common image set on [CPU](estimates-cpu.csv)
  and [AMDGPU](estimates-amd.csv) produced a [maximum difference](parity.csv)
  of 7.22 × 10⁻¹² nm across 1,088 rows. This checks projection arithmetic.
  The independent optical checks above cover a subset of the samples.

## Next experiment

Reverse the sign of just the orthogonal remainder on the same skies.
Separate its odd response from its even response relative to flat.
Compare the odd response at two amplitudes with a small push–pull
derivative. This distinguishes approximately linear leakage from curvature
and higher-order terms before expanding the calibration basis. For SCC,
also test removing the part predictable from the upstream loop, with a
known injected downstream signal to guard against subtracting the signal
of interest. Keep the estimator offline pending independent validation.
