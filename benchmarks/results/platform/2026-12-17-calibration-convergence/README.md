# CAL2 and SPIDERS calibration convergence

The historical iterative comparison is reproducible at revision `4b1c8c7e`.
Current scripts omit that experiment and retain its recorded timings.


The two eight-mode calibrations recover their original test signals.
Their behavior diverges with broader wavefront structure.

* **SPIDERS** — try 112 SCC modes in closed loop. Use 104 if the
  controlled Fourier region must end on a complete radial shell.
* **CAL2** — retain eight as a reference. The current split estimator
  has no demonstrated broadband operating count. Improving estimation
  from realistic GPI2 residuals matters more than expanding the basis.
* **Reconstruction** — prepare a dense map once, keep the existing
  pixel mask and multiply only the output rows each camera supplies.
  Neither sparse CSC nor iterative least squares won on the CPU.

These are offline simulation results. The [method and limitations](#what-the-measurements-mean)
explain the optical metrics and the decision limits.

## SPIDERS

Under the linear checks and three recipe mixtures, the best broadband
prefix is 156. At each noise setting the smallest fit within one
percentage point of that result is 152 for red and 154 for equal
power. The worst recipe error rises from 4.15% at 156 to 5.08% at
158. None of the tested larger fits through 176 pass. The original
eight-mode control needs just eight.

The next table compares modeled residual pupil RMS fractions at 1%
noise with first-correction medians on the [24 later facility
screens](extended/spiders-screens.csv). Lower is better. These measure
different inputs and planes. The adjacent counts 120 and 122 differ
little on these screens.

| Modes | Red RMS | Equal RMS | SCC ratio | Image ratio | Flux / flat |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 1.106 | 1.064 | 0.965 | 0.981 | 0.995 |
| 96 | 0.4245 | 0.699 | 0.499 | 0.626 | 1.000 |
| 112 | 0.373 | 0.641 | 0.458 | 0.582 | 0.997 |
| 120 | 0.337 | 0.594 | 0.435 | 0.571 | 0.998 |
| 122 | 0.333 | 0.589 | 0.434 | 0.570 | 0.998 |
| 128 | 0.305 | 0.550 | 0.418 | 0.563 | 0.996 |
| 156 | 0.182 | 0.354 | 0.364 | 0.464 | 0.998 |

The 2.5 nm in-band mixtures change the choice. At 152, 154 and
156 modes, 9, 7 and 8 of 16 mixtures respectively exceeded the 5%
coefficient tolerance. At 0.625 nm all those tests passed. The next
64 draws at 2.5 nm passed through 122, then 5 failed at 124, 5 at
126, 9 at 128 and 12 at 132. These thresholds apply to this ordering
and amplitude. For instance the condition number climbs from 71 at
96 to 131 at 120 and 312 at 144. Ill-conditioning can magnify small
optical discrepancies in the coefficient metric.

A [third sample](finalists/spiders-stress.csv), including the
[intermediate sizes](finalists/between/spiders-stress.csv), resolves
the candidate range more conservatively.

| Modes | Failures / 256 | Worst coefficient error | Worst remaining pupil RMS fraction |
| ---: | ---: | ---: | ---: |
| 96 | 0 | 4.39% | 1.57% |
| 100 | 0 | 4.21% | 1.58% |
| 104 | 0 | 4.75% | 1.70% |
| 112 | 0 | 4.28% | 1.66% |
| 114 | 0 | 4.38% | 1.73% |
| 116 | 1 | 5.86% | 1.77% |
| 118 | 1 | 6.13% | 1.77% |
| 120 | 2 | 5.85% | 1.79% |
| 122 | 4 | 6.67% | 1.86% |

**Use 112 for the next closed-loop trial.** Of the sizes with no
failures in this sample, 114 gives the lowest predicted broadband
RMS. The smallest tested size within one percentage point for both
spectra at all three noise levels is 112. It passes 336/336 combined
2.5 nm draws and reduces the SCC metric on all 24 later screens.
Adding two modes only moves median SCC from 0.458 to 0.452 and image
ratio from 0.5824 to 0.5823. The 112-mode set ends partway through a
radial shell. If rotationally complete coverage is required, 104
completes the shell at 7 cycles per pupil diameter and gives an
[SCC ratio of 0.481](finalists/between/spiders-screens.csv).
The screen changes continue beyond these counts. The 5% coefficient
gate limits this recommendation, and the data show no physical
plateau or universal optimum.

## CAL2

**Keep eight for calibration checks. There is no validated broadband
count for the current split.** Four LLOWFS modes are a conservative
low-order comparison. Twelve joint modes merit testing for SCC
suppression only if the actual target is focal-plane contrast and the
end-to-end contrast curve improves. Additional wavefront information
or a better estimator is the priority.

The original eight-mode input is recovered with 0.16% residual RMS at
1% white pixel noise. With power extending to 192 modes the results
change. At the same noise level the 8- and 12-mode split fits leave
104% and 136% of the initial RMS for the red case. Four LLOWFS modes
give 71% and win at all three noise levels. For equal modal power zero
correction wins at all three levels. The nonlinear 2.5 nm tests
restricted to the fitted span passed 64/64 at 4, 8 and 12 modes, with
worst coefficient errors of 1.23%, 1.77% and 2.13%. At 32 modes all
16 initial 2.5 nm mixtures failed even though all three recipe mixtures
passed. Full numerical rank alone is insufficient.

The first eight GPI2 screens suggested 12 modes (median 4.85 nm
residual). Only four improved. The following medians use the [24 later
screens](extended/cal2-screens.csv), each starting at 5 nm. The
[bound](extended/cal2-projection.csv) assumes perfect pupil knowledge.

| Modes | Bound, nm | Measured residual, nm | Pupil improved | SCC ratio | Image ratio |
| --- | ---: | ---: | ---: | ---: | ---: |
| 4 LLOWFS | 2.97 | 4.97 | 13/24 | 0.962 | 0.993 |
| 8 split | 2.21 | 5.69 | 4/24 | 0.694 | 0.953 |
| 12 split | 2.11 | 6.10 | 3/24 | 0.480 | 0.969 |
| 12 LLOWFS | 2.11 | 5.08 | 11/24 | 0.905 | 1.000 |
| 14 split | 2.08 | 6.75 | 0/24 | 0.587 | 0.955 |
| 16 split | 2.02 | 6.65 | 3/24 | 0.756 | 0.944 |

The 12-mode SCC metric improves substantially while pupil error grows.
Even the unfringed image metric slightly favors 8 over 12. Repeating
the 12-mode split correction three times on a frozen screen gives
6.09 nm. Assigning all 12 to [LLOWFS](extended/llowfs/cal2-screens.csv)
improves the median relative to the split but still misses 5 nm.
The projection bound improves only 0.10 nm going from 8 to 12.
Estimation error is much larger than that difference.

A separate [whitening experiment](whiten.jl) modeled the unfitted
response through mode 160 using red power and 1% noise. It left
32 modes for evaluation. No CAL2 split fit tested with whitening
passed the three-pattern gate. Even its four-mode case gave 11.47 nm
on the initial screens. For SPIDERS it worsened the predicted red
residual at 128 modes from 30.5% to 42.2%. Keep this variant experimental.

## Is a per-frame solver worthwhile?

**Keep a dense map per owned output block.** Fit by thin SVD offline.
CAL2 can omit entire zero output rows in application. Deleting columns
from the calibration problem before fitting would change cross-talk.
SPIDERS already uses a mask with 20,445 of 1,048,576 pixels. Further
entrywise sparsity is negligible at the tested accuracy.

Median warmed CPU time in µs per branch for Float32 application.
The full map includes zero output rows. Owned includes restoring the
output layout. Sparse operates directly on owned rows, and CGLS
iterates over the whole fitted system. A dagger marks rows where all
three CGLS trials exhausted the budget without meeting tolerance.

| Camera | Modes | Full | Owned | Sparse CSC | CGLS |
| --- | ---: | ---: | ---: | ---: | ---: |
| CAL2 LLOWFS | 8 | 20.1 | 10.0 | 94.4 | 499 |
| CAL2 SCC | 8 | 29.3 | 14.6 | 249.8 | 1,146 |
| CAL2 LLOWFS | 12 | 31.0 | 10.2 | 100.6 | 1,093 |
| CAL2 SCC | 12 | 47.1 | 31.4 | 503.6 | 2,626 |
| SPIDERS SCC | 8 | 8.1 | 8.7 | 150.4 | 215 |
| SPIDERS SCC | 96 | 145.7 | 164.0 | 1,963 | 30,419 |
| SPIDERS SCC | 104 | 122.9 | 121.8 | 1,968 | 36,193 |
| SPIDERS SCC | 112 | 162.9 | 174.5 | 2,275 | 62,684 † |
| SPIDERS SCC | 120 | 169.3 | 194.6 | 2,400 | 73,001 † |
| SPIDERS SCC | 154 | 350.2 | 418.0 | 3,156 | 215,632 † |

The CAL2 12-mode maps shrink from 5.55 to 2.90 MB combined by exact
row selection. The CSC experiment keeps entries covering 99.9999%
of the squared map norm, with 32-bit indices. CAL2 LLOWFS still keeps
51.0% of entries and CAL2 SCC 94.8%. SPIDERS at 120 retains 97.5%
and grows from 9.81 to 19.13 MB. At 154 modes its worst sampled
relative coefficient error reaches 0.138% against the Float64 reference,
exceeding the 0.1% solver target.

CGLS uses right column scaling, starts from zero and applies D and Dᵀ
without explicitly forming normal equations. An oracle stops at the
first owned-output relative error ≤10⁻³ against the offline answer
or after 2k iterations. CSV iteration count zero denotes budget
exhaustion. At 120 modes the final errors were 0.215–0.598%.
Other preconditioners and a slowly changing, warm-started time series
were outside this comparison.

Three seeded draws use the half-poke response with f^(-11/3) modal power
and 1% white pixel noise. Per draw take the median of five warmed
blocks alternating forward and reverse order. Blocks contain 12 full,
12 owned, four sparse and one iterative application. Report the median
of the three results. Timings exclude optical acquisition and transport.
These are CPU measurements on this host. The earlier [structured operator
study](../2026-12-17-structured-operators/README.md) also measured
prepared QR solves on GPUs at different sizes. The new mode counts
would need separate timings to estimate GPU latency.

[Offline fitting](preparation.csv), including both arms for CAL2,
took a median 9.5 ms at 8 modes and 17.0 ms at 12. SPIDERS went from
1.7 ms at 8 to 148 ms at 112 and 173 ms at 120. These are five warm
fits from existing response columns, excluding acquisition and I/O.
Absolute times varied between runs. Compare implementations within a
timed block rather than inferring scaling from adjacent sizes.

### Whole-pixel selection

[Removing whole input pixels](pixels.csv) at the same energy budget
kept 27,993/50,176 CAL2 LLOWFS pixels at 12 modes. Owned dense
multiplication took 9.12 µs versus 14.10 µs with a shared gather and
4.75 µs with prepacked input. The worst of the three sampled relative
errors was 1.85 × 10⁻⁶ or less. At 8 modes the corresponding times
were 9.21, 12.72 and 4.40 µs. This is only interesting if an upstream
operation can produce packed pixels directly and the approximation
passes a new calibration. At 12 CAL2 SCC modes only 252 of 65,536
pixels disappear. SPIDERS at 120 saves two pixels. Use the existing
mask. Timings use five alternating blocks of 16 applications per draw.

## What the measurements mean

This follows the [analysis plan](ANALYSIS_PLAN.md). The plant uses the
nominal SPIDERS SCC and CAL2 C-RED 2 optical YAML, CPU mirror responses
and five captured CUDA camera graphs. The optical measurements are
Float32 relative intensities. A chopped SCC measurement is the fringed
image minus the unfringed image at a common mirror command. Subtract the
flat measurement before reconstruction. Row-major camera order and the
calibration support come from the simulations checkout.

* SPIDERS uses 20,445 selected pixels of the 1024² image and 334 directly
  driven coefficients completed to 468 mirror commands. The measured
  mirror grid is 128². Each native command is bounded in magnitude by 0.5.
  Counts below refer to the SCC and exclude separate centroid modes.
* CAL2 uses the GPI2 tweeter (2,304 commands, 1,412 active, 240² grid,
  1 µm command limit), 224² LLOWFS and 256² SCC. Each arm fits every
  candidate mode. LLOWFS supplies rows 1–4 and SCC supplies rows 5–k.
  Four modes use LLOWFS alone. The separate LLOWFS experiment assigns
  all k outputs to that camera while measuring both optical arms.

The existing recipes have four frequency pairs each. Preserve them in
order, then add integer half-plane frequencies by increasing radius
starting at 4 cycles per pupil diameter for SPIDERS and 1 for CAL2.
Convert diameter to radius units for the sinusoidal probes. Each pair
has a sine and cosine, individually normalized to one unit of measured
piston-removed pupil RMS. See [SPIDERS](spiders-basis.csv) and
[CAL2](cal2-basis.csv) for the exact order. This tests these prefixes of
the mirror basis. A mode count alone does not specify an equivalent fit.

The original eight columns reproduce the archived command projections
and pupil modes within 3 × 10⁻⁷ relative Frobenius error. For full and
half pokes the interaction differences are 0.313% and 0.313% for
[SPIDERS](spiders-archive.csv), 0.110% and 0.110% for CAL2 LLOWFS and
0.377% and 0.750% for [CAL2 SCC](cal2-archive.csv). These are fresh
fits with measurable differences from the archived matrices.

### From measured columns to expected pupil error

Measure all 192 directions at ±2.5 and ±1.25 nm. Let D be the full-poke
central difference for the fitted k columns and H the half-poke
difference for all 192. Both map nm to intensity. Form K from the thin
Float64 SVD of D with relative cutoff 10⁻⁴, then retain each arm's
owned rows. The diagnostics record the unsquared condition number,
derivative difference, owned recovery error and noise gain. The
`eligible` column covers full rank and the 5% derivative and recovery
checks only. Also require ≤5% coefficient error and a lower corrected
pupil RMS for each of three nonlinear recipe patterns (uniform,
alternating signs, cosine, each scaled by 2.5 nm / (4√k)).

For independent modal weights w summing to one and normalized pupil
columns G divided by √(number of pupil samples), the expected remaining
pupil variance relative to the input is

```text
R = I − KH                      (stack owned rows, zero outside the fit)
σᵦ² = η² Σⱼ wⱼ ‖Hᵦ[:,j]‖² / pixelsᵦ
E = Σⱼ wⱼ ‖G R[:,j]‖² + Σᵦ σᵦ² ‖G[:,ownedᵦ] Kᵦ‖²_F
```

The sweep reports √E. This retains correlations between physical mirror
shapes, including leakage from unfitted directions. The noise term
assumes independent white pixel noise with η = 0, 0.01 or 0.1 of the
branch signal RMS. Input power is uniform over the original eight
modes, proportional to f^(-11/3) over 192 modes, or uniform over all 192.
These are sensitivity cases. The last 32 modes are outside every
primary fit. The 162–176 extension only tests the upper boundary.
The finite 192-mode ensemble can favor large fits.

For nonlinear stress rows, draw independent Gaussian coefficients in
the fitted span and rescale by the actual mirror RMS before applying
the command. A new seed separates 16, 64 and 256 draw sets. The same
seed within each set pairs the directions across sizes. Pass fractions
characterize those inputs only. In particular, a large relative modal
error can coexist with small residual OPD in a nonorthogonal basis.

### Upstream replay

Take every 32nd frame from steps 1 through 993, using the first eight
for exploration and the next 24 as a later block. Rebuild both source
graphs and check the initial eight frames for exact repeatability.
SPIDERS uses the illustrative facility residual at native amplitude.
Its entrance and DM are different optical planes, so the score is
the norm of the selected SCC change from flat divided by the initial
norm. The image ratio uses the analogous unfringed intensity difference.
Flux is the selected unfringed sum divided by the flat sum. Neither
image statistic establishes absolute contrast.

For CAL2 take the GPI2 production pupil with zero commands, remove
piston and scale to 5 nm RMS on support. It supplies structure outside
the fitted modes, with no upstream closed-loop controller. On each
frozen screen subtract a full estimated correction up to three times,
stopping if the SCC ratio exceeds three. Report the first correction
to avoid survivor bias. The projection bound fits the same measured
mirror columns directly to the known screen by QR without command
limits. It isolates the headroom from better estimation.

These static trials omit controller cadence, gains, chopping motion,
detector statistics, transport delay, actuator dynamics and temporal
control. Qualification requires representative post-RTC residuals,
calibrated detector noise, and delayed closed-loop contrast and stability
checks. No calibration bundle, RTC setting or runtime default changed.

## Reproduction

Source was local main at `51c4998d10dc0179002f2f8838a024e8c8b72b29` in
`~/workspaces/codex/AdaptiveOpticsSim.jl`. The separate simulations
checkout at `63de4419a92e09246ae6fc34b3be38e4d4f11139` had local edits.
Verify the listed input hashes and retain its generated optics and FITS
assets. See the [initial record](ANALYSIS_PLAN.md) for pre-existing work.

Julia 1.13.5 on Ryzen 7 6800H and RTX 3080 with one Julia, BLAS and FFTW thread. AOS 0.4.5 requires Julia
1.13 and excludes LTS 1.10. Use the [first-axis study](../2026-12-17-first-axis/README.md)
CPU/CUDA application project with this AOS checkout, Proper 0.4.7 at
`9df4ed4`, AdaptiveOpticsCalibration 0.18.1, AdaptiveOpticsSimPipeWireHIL
0.6.1, PipeWireAORTC 0.9.1, CUDA.jl 6.6.0, YAML 0.4.18 and FITSIO 0.17.5.
Set `app` to its path and `PIPEWIREAO_PREFIX` to the installed PipeWireAO
artifact. Use the standard library for the Python summary.

```sh
here="$PWD/benchmarks/results/platform/2026-12-17-calibration-convergence"
simulations="$PWD/../adaptive-optics-simulations"
(cd "$simulations" && sha256sum -c "$here/inputs.sha256")
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_LOAD_PATH="@:@stdlib"
julia --startup-file=no --project="$app" "$here/check.jl"
out=$(mktemp -d)
julia --startup-file=no --compiled-modules=existing --project="$app" \
    "$here/run.jl" "$simulations" "$out"
python3 "$here/summarize.py" "$out"
```

The recorded data came from successive calls in one warm Julia
process. The driver consolidates those calls for a fresh run. Timings
can vary with host load. To regenerate just the summary use
`python3 "$here/summarize.py" "$here"`. The top level holds the coarse
sweep, `refined` extends the recipe checks, `low` adds the four-mode
case, `edge` refines SPIDERS and `confirm`, `boundary` and `finalists`
give the additional stress results. The `extended` block contains
the later screens indexed locally from 1 to 24. Alternative estimators
are kept in `llowfs` and `whitened`.
