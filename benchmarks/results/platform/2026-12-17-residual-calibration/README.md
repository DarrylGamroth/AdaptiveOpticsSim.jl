# Recalibrating CAL2 on corrected GPI2 sequences

**Keep both fits offline.** At the 1,000 e⁻ reference point, empirical
regularization suppresses the extreme response of the flat inverse but
predicts almost the same coefficients as a constant. The separate
response-based fit also fails 5% recovery. With the existing gain of
−0.05 and limit of 0.2 nm even the true projected atmospheric coefficients
would exceed authority within two updates in every case.

## What was exercised

This builds on the [28 LLOWFS + 128 SCC basis](../2026-12-17-modal-calibration/README.md).
The earlier flat maps are baselines. The optical model is unchanged.
The projected fast residual is the estimation target. This is a stress
test of atmospheric correction, distinct from identifying a small static
non-common-path aberration underneath it.

The captured production GPI2 graph on CUDA supplied independent atmospheric
seeds and UInt16 detector seeds 1000 + seed. The numerical fast controller
uses the recorded 1,509-coordinate map and previous-frame normalization.
Discard 128 samples after each reset. Train on four 80 ms tracks (31–34)
and reserve two 40 ms tracks (71–72) exclusively for scoring. The held-out
sequences start with 57.18 and 50.06 nm mean residual RMS over the retained
intervals. Fast-loop clipping averaged 37.8 and zero actuator hits per step.
The seed directories contain the full upstream traces including warmup.

One initial duplicate check used a raw grid norm. Seeds 34 and 71 differed
by just 8.25% in that metric. Repeating 34 reproduced its full fast-loop
CSV. Restricting to the illuminated pupil and subtracting piston, their
first fields differed by 1.41 times the larger RMS. The maximum absolute
correlation across all [first-field pairs](distinctness.csv) was 0.053.
The separate seeds establish the split. This check detects duplicate
screens and does not establish statistical independence of nearby frames.

For each realization, integrate camera intensities at 0.5 ms sampling.
Average four samples per LLOWFS exposure and 20 per SCC state. Form F₁−U₂,
F₃−U₂, F₃−U₄ after priming, reusing the same noisy exposure on each side
of an update. Fit wavefront coordinates through a joint QR projection
onto the measured piston-removed mirror basis. Each target averages the
owned coordinates over 2 ms for LLOWFS or the complete 20 ms chop pair
for SCC. Rolling pairs are correlated.

The noise parameters follow the sibling simulations project's
`cal2/NOISY_LLOWFS_COMPARISON.md`. A 1,000 e⁻ flat LLOWFS peak defines
the common rate, with 365 e⁻/pixel/s dark current, 33,000 e⁻ full well,
23 e⁻ RMS Gaussian read noise and subtraction of expected dark charge.
[Detector sampling](detector.jl) uses AOS's counter sampler, including
its rounded normal approximation for Poisson means ≥30. The conversion
is assumed. No CAL2 training or validation exposure saturated.

## Estimation results

The [empirical map](fit.jl) centers clean training intensities and targets.
For a pixel covariance Σ estimated from shot, dark and read variances,
minimize mean squared residual plus λ tr(K Σ Kᵀ). This accounts for
the expected noise contribution without making training depend on one
random realization. A Cholesky solve in sample space produces a dense
affine map. Choose λ by holding out complete noisy tracks within training.
Both branches selected the largest [candidate](folds.csv), 10⁵.
There were 160 LLOWFS samples and just 28 rolling pairs for 128 SCC
outputs. The centered SCC training matrix has rank at most 27.

The [follow-up model](response.jl) fixes the optical sensitivity D to the
measured ±2.5 nm columns, takes per-mode power from the training tracks
and models the remaining signal X − D A as independent interference.
Its covariance includes the full training residual correlations and the
detector variance. This assumption is exploratory. The test tracks were
reused for reporting, so this second comparison needs a fresh holdout
before selecting a model.

Relative coefficient error ‖estimate − truth‖ / ‖truth‖ on CUDA is shown
below. A zero estimate scores 1. Lower is better. The limit is 0.05.

| Seed | Camera | Flat inverse | Training mean | Regularized | Response-based |
| --- | --- | ---: | ---: | ---: | ---: |
| 71 | LLOWFS | 762.36 | 1.088 | 1.084 | 19.53 |
| 72 | LLOWFS | 241.10 | 1.037 | 1.039 | 11.47 |
| 71 | SCC | 154.44 | 1.043 | 1.043 | 0.997 |
| 72 | SCC | 182.09 | 1.034 | 1.034 | 0.985 |

Removing CAL2 detector noise alone leaves errors above 1 for the empirical
fit. The two low-order models disarmed after 4 and 2 ms respectively
in [guarded feedback](feedback-cu.csv) and the [response comparison](response/feedback-cu.csv).
SCC stayed inside its limit over three updates. Neither model reduced mean
pupil RMS by more than 0.004 nm or annular contrast by more than 0.03%.
Contrast uses the same 4–9 λ/D annulus and tilted unfringed reference
as the parent study. There are only two unfringed windows per track.
The guarded replay repropagates the held mirror offset on the next frame
of the fixed GPI2 trajectory. It omits coupled upstream reference updates,
the full production receiver and transport. No hardware commands were sent.

The guard comparison in validation-*.csv accumulates shadow commands on
unchanged measurements and reports the first rejection (0 means none).
Later peaks are hypothetical. The separate feedback files clear a rejected
branch and keep it disarmed. The ideal command check uses exactly the same
gain and timing with the known atmospheric projection. A better next
target is the slow differential aberration remaining after temporal averaging
of the fast residual. Test paired injected and unperturbed tracks before
changing any guard, gain or mode count.

## Validation and reproduction

* CPU, RTX 3080 and Radeon 680M applied both saved maps to identical noisy
  measurements on both held-out sequences. AMDGPU also used independently
  propagated exposures. Maximum relative arithmetic error versus Float64
  evaluation of the stored maps was 9.42 × 10⁻⁶ across all comparisons.
* CUDA and AMDGPU captured all camera graph nodes. Across the 48 complete
  validation [exposures](exposures.csv), maximum relative image and flux
  differences were 1.14 × 10⁻⁵ and 1.10 × 10⁻⁵. CPU independently propagated
  a complete low exposure and one sample per chop state per seed.
  [CUDA](optics-cu.csv) and [AMDGPU](optics-amd.csv) differed from these
  reference images by at most 1.03 × 10⁻⁵ and 2.59 × 10⁻⁶. Only CUDA ran
  the guarded optical feedback replay. The CPU reference uses the host
  backend with KernelAbstractions POCL and four FFTW threads.
* Validation filenames identify compute backend then optical source.
  Both fit variants reproduced identical FITS bytes on refitting.
  [Input hashes](input-maps.sha256) refer to the parent CAL2 bundle and
  [output hashes](maps.sha256) to the new offline files. For each camera
  evaluate mapᵀ (pixels − center) + bias, with row-major detector order
  and estimates in nm. Use F−U as the SCC input. Keep the files together.

Use the parent study's Julia 1.13.5 application projects, package versions,
simulation checkout, PipeWire and ROCm environment. Set CALDIR to the
parent bundle's cal2 directory. The driver consolidates the steps run in
persistent processes. Start with empty scratch and results directories.
The three invocations share them. The small checks require the application
project and no instrument files.

```sh
here=benchmarks/results/platform/2026-12-17-residual-calibration
sim=../adaptive-optics-simulations
work=$(mktemp -d)
julia --startup-file=no --project="$APP" "$here/check.jl"
for backend in cu cpu amd
do
    project="$APP"
    if [ "$backend" = amd ]
    then
        project="$AMD"
    fi
    julia --startup-file=no --compiled-modules=existing --project="$project" \
        "$here/run.jl" "$backend" "$sim" "$work/raw" "$CALDIR" \
        "$work/maps" "$work/results"
done
```
