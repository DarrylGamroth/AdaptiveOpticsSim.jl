# Estimating a nuisance penalty from upstream residuals

[Plan](ANALYSIS_PLAN.md) · [Instrument comparisons](REFERENCE_LEVELS.md) · [Results](README.md)

## Study controls

Use the [previous study's optical model, timing and detector assumptions](../2026-12-18-nuisance-fit/METHODS.md).
For each camera keep the four target columns in order 1, 2, 29, 30.
Freeze three sets of additional mirror modes from the [earlier flat
rankings](../2026-12-18-nuisance-fit/ranking.csv). Use the first eight
by leakage into the two owned outputs, the first eight by normalized
pattern overlap with all four targets, and modes 3 through 18 in mirror
order. These cover the clean improvements seen in that study. Remeasure
all selected derivatives on AMDGPU at ±0.5 nm.

For each set compare free nuisance coefficients, independent penalties
(diagonal) and a joint penalty (including cross terms). Include a common
four-target baseline, making ten fits per branch. Analyze the four
reported modes separately. No gain changes, feedback or calibration
deployment are part of this experiment.

## Training in physical units

Generate [GPI2 corrected pupils](../2026-12-17-residual-calibration/tracks.jl)
with atmospheric seeds 97–104 and detector seeds 1097–1104. Keep the
actual command clipping and 128 settling steps. Use 640 further steps
per sequence at 2 kHz. For each of two consecutive 160 ms windows use
indices 10, 30, …, 310. For every pupil subtract the flat, restrict to
illuminated support, remove piston and convert metres of OPD to nm.
Project by QR onto the four target and selected nuisance directions
**together**. Each direction has unit RMS on that support. Retain only
the nuisance coordinates z. This is a pupil projection of the corrected
wavefront, independent of camera measurements and target injections.

Use 256 sample vectors for drift and 16 window means for static signals.
For the latter average the coordinates within a window before computing
the second moment, preserving the effect of temporal correlation.
Record C = Z Zᵀ / n in [moments.csv](moments.csv) with columns of Z in nm.
Use a zero prior mean. A persistent upstream offset contributes to this
second moment. The estimator never subtracts a learned reference image.
The number of independent skies is eight. In particular, 16 window means
cannot establish a precise 16-dimensional correlation structure.

## Weighted fit

Let A and N be the camera derivatives for targets and nuisances. Let V
be diagonal per-pixel variance on the flat for one read, or 1/16 of
that for the mean of 16 independent reads. For SCC sum the two arms'
variances. Given a factor L with LLᵀ = C, represent z = Lu and solve

```text
minimize over x,u     ‖V⁻¹ᐟ² (y − A x − N L u)‖₂² + ‖u‖₂²

augmented design      [ V⁻¹ᐟ² A   V⁻¹ᐟ² N L ]     observation   [ V⁻¹ᐟ² y ]
                      [    0          I      ]                   [    0   ]
```

Use thin QR of Zᵀ divided by √n to form L from the transpose of its
triangular factor. For the diagonal case take square roots of the
diagonal of C. Neither requires C to be invertible. Use Float64 QR
of the augmented design for the measurement weights and discard the
rows associated with zero observations. No prior is applied to x.
Each camera returns one static and one drift estimate with separately
calibrated weights. Applying a static row and averaging its estimates
is equivalent to applying that row to the mean measurement.

For a retained pixel weight vector k, verify Aᵀk selects just the
requested coordinate. In [budget.csv](budget.csv) report

* Flat detector RMS √(kᵀVk), excluding penalty rows, and its ratio to
  the four-mode baseline for the same output.
* Selected linear leakage RMS ‖ZᵀNᵀk‖₂ / √n, evaluated on the same
  training samples for every fit of the set, including the baseline.
* Their quadrature sum. The joint solution minimizes this model risk
  under the response constraint. This risk omits target-mode atmospheric
  content, unmodeled directions and optical nonlinearity.
* The condition number of the solved design. Regularized designs use
  dimensionless nuisance coordinates with penalty rows. Free fits use
  physical nm. Condition numbers depend on that scaling. Compare detector
  gains directly to assess sensitivity.

## Independent evaluation

Use seeds 105–108 and detector seeds 1105–1108, disjoint from training
and the earlier nuisance study. [Distinctness](distinctness.csv) compares
all first retained pupils after piston removal. Render three cases on
the same pupil at every sampled time. The zero case adds no downstream
offset. Static adds +0.10 and −0.10 nm on modes 1 and 29. Drift adds
−0.10 sin(10πt) and +0.10 cos(10πt) nm on modes 2 and 30 using the
continuous sample midpoint clock in seconds. These are separate cases.

Use [signed estimates](trace.csv), [windows](windows.csv), [per-sky
scores](skies.csv) and [pooled results](recovery.csv). For static
average over the window first. For drift score each sample. Compare
absolute error against the injected truth. Paired error additionally
subtracts the same-sky zero estimate, an oracle control. Always
returning zero incurs the RMS of the sampled truth. This is a useful
estimator comparison without inferring closed-loop performance.

Propagate the instantaneous injected images' shot, dark and read
variances through the squared weights. For static use the sum of
independent variances divided by 16². The expected RMS includes
clean error and this conditional noise in quadrature. Keep the
assumed 1,000 electrons at the 2 ms LLOWFS flat peak, the same
conversion rate for each 10 ms SCC arm, 365 dark electrons/s,
23 electrons read RMS and 33,000 electron well. There is no measured
CAL2 flat, matching dark or gain in this comparison. No random CAL2
draws, physical exposure integration or chop separation are modeled.
The upstream detector draws are part of the GPI2 simulation.

## Reproduction

AOS main bcbbbd94 supplies the prior study. Its shared scripts now
take the sky list from each driver and check projection dimensions
against the actual estimator count. Use simulations main 83c846f.
The direct-camera inputs match the [saved input list](../2026-12-17-modal-calibration/cal2-inputs.sha256)
except for the previously documented differential calibration selector.
The mirror commands, interaction matrix and both archived flat products
match the [modal bundle](../2026-12-17-modal-calibration/bundle.sha256).
Set CALDIR to that bundle's cal2 directory and PIPEWIREAO_PREFIX to
the local runtime. Use fresh scratch with 3 GiB available plus caches.

Tested Julia 1.13.5 with registered AdaptiveOpticsSim 0.4.6,
AdaptiveOpticsCalibration 0.18.2, Proper 0.4.7, PipeWireAORTC 0.9.1,
AdaptiveOpticsSimPipeWireHIL 0.6.1, AMDGPU 2.13.1 on Radeon 680M
and FFTW.jl 1.10.0 on CPU. The project excludes Julia 1.10 LTS.
The serial driver combines the stages executed in persistent sessions.

```sh
base=benchmarks/results/platform
here=$base/2026-12-18-nuisance-prior
work=$(mktemp -d)
export JULIA_LOAD_PATH="@:@stdlib" JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export HSA_OVERRIDE_GFX_VERSION=10.3.0 ROCM_PATH=/opt/rocm
unset GPU_MAX_HW_QUEUES
cp -r "$base/2026-12-18-atmospheric-floor/amd" "$work/amd"
printf '[ROCm_Runtime]\nlocal = true\n' > "$work/amd/LocalPreferences.toml"
julia --startup-file=no --project="$work/amd" -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project="$work/amd" "$here/check.jl"
for backend in amd cpu
do
    julia --startup-file=no --project="$work/amd" "$here/run.jl" "$backend" \
        ../adaptive-optics-simulations "$work/raw" "$CALDIR" "$work/results"
done
```
