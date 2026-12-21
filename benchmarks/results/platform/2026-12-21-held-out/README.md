# CAL2 reference transfer on independent GPI2 sequences

**Keep these estimators offline.** None met the joint goal of reducing
contrast on injected skies and preserving the zero-input control. At ±10 nm
the candidates lowered mean 2–10 λ/D contrast. The static reference requested more
correction at zero input than the flat reference (61.42 nm RMS). Differencing
reduced that bias but increased zero-input contrast on three of four skies.
The static offset alone worsened seed 116 by 0.047% at zero input. The
5 Hz fit worsened it by 0.068%. The small sample does not establish a population effect.

| Estimator | Zero-input RMS (nm) | Zero change (%) | Mode 29 change (%) | Mode 30 change (%) |
|---|---:|---:|---:|---:|
| Static offset | 74.06 | −0.511 | −3.81 ± 0.23 | −3.73 ± 0.23 |
| Static with gains | 78.76 | −0.638 | −3.90 ± 0.29 | −3.86 ± 0.29 |
| Static with full response | 77.66 | −0.569 | −3.84 ± 0.28 | −3.80 ± 0.29 |
| Drift offset | 74.66 | −0.515 | −3.82 ± 0.24 | −3.73 ± 0.24 |
| Drift with gains | 79.39 | −0.644 | −3.91 ± 0.30 | −3.87 ± 0.31 |
| Drift with full response | 78.28 | −0.575 | −3.84 ± 0.29 | −3.80 ± 0.30 |
| Reversal difference | 2.65 | +0.020 | −3.29 ± 0.04 | −3.20 ± 0.04 |
| Reversal with gains | 2.80 | +0.020 | −3.26 ± 0.05 | −3.21 ± 0.04 |
| Reversal with full response | 2.74 | +0.018 | −3.26 ± 0.05 | −3.21 ± 0.04 |
| Paired control | 0 | 0 | −3.31 ± 0.03 | −3.21 ± 0.03 |
| Perfect removal | 0 | 0 | −3.33 ± 0.02 | −3.23 ± 0.03 |

Entries are means across skies with one standard error for the signed
comparisons. After subtracting the static offset's zero-input change, the
extra reduction is 3.30 and 3.22 percentage points. Inverting the full
response gives 3.27 and 3.23 points. The mode 29 gain falls from 0.938
to 0.882. The extra calibration does not consistently help.

[Per-sky results](by_sky.csv) include all four bands. Upstream command
entries clipped at steps 128 and 129 (applied at 129 and 130) were 22/26,
0/0, 0/0 and 21/21 for seeds 113–116. Training frame 130 followed 4 and
49 clipped entries respectively. The traces count all three actuator groups.

## Experiment

We tested static averaging, slow drift and a sign reversal on
[the signed sweep's optical system](../2026-12-20-injection/README.md).
[History](../2026-12-18-reference-history/README.md) did not predict the SCC
reference consistently. [Alternating probes](../2026-12-18-alternating-probes/README.md)
mixed atmospheric change with sensitivity, and the
[nuisance prior](../2026-12-18-nuisance-prior/README.md) still gave large
clean errors. We therefore tested transfer of a simple measured reference
before fitting a more complex predictor.

Use the original four flat-calibrated sensor outputs in nm. On training
seeds 111 and 112 at step 130, average the midpoints of ±10 nm pushes
over both skies and all four modes. Each column of the [response](response.csv)
is the mean signed difference divided by 20 nm. Each training pair sees
one frozen pupil, an optimistic calibration assumption.

On each new sky (113–116), steps 129 and 130 are 0.5 ms apart. Inject
either mode 29 or 30 at ±10 nm or zero. For a static signal take the
mean of the two readings and subtract the training offset. For a reversal
take half the current minus previous reading. This cancels any constant
offset. It tests a known sign reversal at the sampling limit, an optimistic
case for differencing. It cannot recover a constant or represent slow drift.
For a 5 Hz sinusoid ending at phase π/4, use the known ratio
r = sin(π/4 − 2π × 5 × 0.0005) / sin(π/4). Inject r times the final
amplitude at the previous frame. With the training offset removed from
both readings, estimate (current + r × previous) / (1 + r²). This is a
two-sample fit with known waveform and unknown signed amplitude. It
tests local drift tracking at one phase. Continuous control remains untested.
The candidate sees only two readings, the experiment type and the fixed
training model. Compare that centered estimate with diagonal gain division
and a full four-dimensional linear solve.

Apply each estimate once at step 130. The flat reference uses the current
reading alone. Only the paired control subtracts the uninjected reading
from the same pupil. Perfect removal subtracts the injected command.
All methods share the same upstream realization, signs and idealized science
focus. The upstream UInt16 detector includes simulated noise. CAL2 images are
clean optical intensities. The physical photon rate is unknown. No feedback,
delay, downstream clipping or deployment is modeled.

[Science rows](science.csv) report each estimate on the injected axis,
signed error, other-axis norm, piston-removed correction RMS, summed
science intensity and annular contrast. The [summary](summary.csv) uses
equal sky weights. Within a sky, divide the sign-averaged contrast by
the corresponding uncorrected mean. Report the zero-input percentage
change separately and subtract it from the signed percentage change
to give excess in percentage points. This descriptive difference cannot
isolate nonlinear interactions. Standard errors use the sample standard
deviation across four independent skies divided by two. Annuli, signs
and repeated zero rows are not independent replicates.

## Reproduction

On rtc, the initial AOS main checkout at 06fdbaaf in
`~/workspaces/codex/worktrees/rtc-main` contained only the preceding replay
notes and CSVs. Simulations main df6460e was clean. Use the
[verified inputs and CPU environment](../2026-12-20-injection/README.md)
with AOS 0.4.13 and AOC 0.18.8, Julia 1.13.5.
Run from AOS on a housekeeping core, with the thread and prefix settings
from the replay. Keep results in scratch until checked.

```sh
D=benchmarks/results/platform/2026-12-21-held-out
taskset -c 14 julia --startup-file=no --project="$work/current" "$D/check.jl"
taskset -c 14 julia --startup-file=no --project="$work/current" "$D/run.jl" ../adaptive-optics-simulations "$CALDIR" "$work/held"
python3 "$D/summarize.py" "$work/held"
```
