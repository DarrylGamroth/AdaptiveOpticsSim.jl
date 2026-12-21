# CAL2 nuisance fit methods

[Analysis plan](ANALYSIS_PLAN.md) · [Results](README.md) · [Previous sign reversal](../2026-12-18-remainder-response/README.md)

## Calibration and conditioning

Use the original [mirror commands](../2026-12-17-modal-calibration/bundle.sha256)
and [pupil convention](../2026-12-17-paired-ncpa/input.jl). Each mirror
direction has 1 nm piston-removed RMS on the illuminated pupil. The four
columns of interest are modes 1, 2, 29 and 30 in that order. Each branch
fits **all four** and reports just its two assigned coefficients. LLOWFS
uses intensity. SCC uses simultaneous fringed minus unfringed intensity.
Keep the graph inputs and camera products in Float32. Widen before taking
differences in the new calibration and in recovery.

Use the [archived](../2026-12-17-modal-calibration/basis.jl) ±2.5 nm
derivatives to screen the other 1,407 directions separately per camera.
Let V be the diagonal flat detector covariance, W = V⁻¹ᐟ², A the four
target columns, Q an orthonormal basis for WA and K₀ᵀ the two reported
rows of the four-column weighted inverse. For candidate d compute

```text
leakage = ‖K₀ᵀ d‖₂                   nm estimated per nm applied
overlap = ‖Qᵀ W d‖₂ / ‖W d‖₂         dimensionless
```

Leakage measures the false signal in the two outputs. Overlap measures
how much of the camera pattern can be explained by **any** of the four
columns, regardless of its strength. A zero response gets zero overlap.
Use descending scores with mirror index as the tie breaker. Freeze nested
sets of 1, 4, 8, 16, 32 and 64 directions per rule, plus modes 3–18 in
mirror order as a control. No atmospheric data enter the selection.

Remeasure the union including the four targets with ±0.5 nm probes on
AMDGPU. The derivative in camera units per nm is the difference divided
by the 1 nm separation. Compare against the archive in the image 2-norm
relative to the archived column. This comparison also includes changes
in backend, rounding and response construction. It cannot establish
the ordering of the omitted modes at the smaller amplitude.

For each joint design D = [A N] with nuisance columns N, solve in Float64
by thin QR. E selects the two output coordinates. Store K, indexed by
pixel then output. Use the same weights for all settings of one branch.

```text
W D = Q R
K = W Q R⁻ᵀ E
estimate = Kᵀ (image − flat)
Kᵀ D = Eᵀ
```

Report the singular extremes of R and their ratio κ₂, without column
renormalization. Reject σmin ≤ max(size(D)) ε₆₄ σmax. Check the largest
entrywise deviation of Kᵀ D from Eᵀ. The full design condition number
includes poorly separated nuisance directions. Target noise amplification
is a separate quantity. For each retained column k compare √(kᵀ V k)
with the same output of the four-mode baseline. No ridge or truncation
is used. Independently inject the largest archived leak at ±0.1 and ±1 nm
on a flat pupil and compare the measured projection with the prediction
from its ±0.5 nm derivative.

## Independent recovery test

Use the [GPI2 fast loop](../2026-12-17-residual-calibration/tracks.jl)
with atmospheric seeds 93–96, detector seeds 1093–1096, 128 settling
steps and 640 recorded steps per sky at 2 kHz. Check capture of every
AMDGPU graph node. Log the loop in each seed directory and compare the
first piston-removed corrected fields in [distinctness.csv](distinctness.csv).
There are four independent simulated sequences. The two windows on each
sky and nearby samples within a window can be correlated.

For each of two consecutive 160 ms windows use upstream samples
10, 30, …, 310 relative to the window start. At each selected sample
render three separate cases on the **same** corrected pupil.

* Zero injection provides the false signal.
* Static adds +0.10 nm in mode 1 and −0.10 nm in mode 29.
* Drift adds −0.10 sin(10πt) nm in mode 2 and +0.10 cos(10πt) nm in
  mode 30. Time t in seconds is (step − 0.5) × 0.0005 across both windows.

This tests estimation of an added downstream signal in the presence of
the entire upstream residual, including actual target-mode content.
The sign reversal study removed target content to isolate the remainder.
The two experiments therefore answer different questions. All camera
arms sample the same instant. There is no chop delay, CAL2 active probe,
physical exposure integration or feedback from the downstream estimator.

For static recovery, average the 16 estimates before scoring. For drift,
score every sampled estimate without fitting a sinusoid. With zero estimate
z, injected estimate x and truth a, report RMS(z), RMS(x − a) and
RMS(x − z − a). The last is an oracle diagnostic that cancels the same
atmosphere. An observer cannot obtain the matched zero frame in operation.
Use equal weighting across skies and windows. Worst sky is the maximum
clean absolute RMS over skies, pooling the two windows per sky.

## Detector variance

Follow the [assumed camera model](../2026-12-17-residual-calibration/detector.jl).
The 2 ms LLOWFS flat peak sets 1,000 electrons. Use the same throughput
conversion and 10 ms for each SCC state, 365 dark electrons/s, 23 electrons
RMS read noise and a 33,000 electron well. For conversion s from intensity
to electrons, model variance in intensity units as (sI + dark + 23²)/s².
Check expected peak charge including dark against the well. Sum both
independent SCC variances. Treat the reference flat as known exactly.

For the injected images compute Σᵢ kᵢ² vᵢ with each image's own variance.
Assume independent pixels, arms and reads. For a static mean sum the
16 variances and divide by 16². For drift average the variances.
Report their square root as detector RMS and combine in quadrature with
clean absolute error for expected RMS. This is conditional noise
propagation for an idealized read at each sampled state. No CAL2 noise
draws enter the optical test. The photon scale lacks a measured flat,
dark and conversion gain. These estimates do not validate real cadence
or detector performance.

## Validation and reproduction

The full set uses common AMDGPU optical images. CPU and AMDGPU each
apply K and its elementwise square to every sample in Float64. Check all
estimates and variances. Independently render the flat, a known injection
at step 51, the nuisance challenge and four corrected states on CPU and
AMDGPU. Use (sky, window, stratum) = (93,1,1), (94,2,7), (95,1,9),
(96,2,15). Compare image 2-norm, total flux and estimates using native
flats and common K. Seed zero denotes the flat check. These points
sample the effects of optical rounding. The GPU verification covers
the captured optical graphs and separate dense projections. QR, ranking,
variance construction and scoring run on the host.

Use AOS main 1244dd55 for the prior scripts and simulations main e73962a.
The [input list](../2026-12-17-modal-calibration/cal2-inputs.sha256)
matched except for the calibration YAML's new differential propagation
selector. Use the original direct camera graphs via
[instrument](../2026-12-17-modal-calibration/optical.jl). The deployed
calibration is unchanged. Set CALDIR to the modal study's cal2 bundle,
PIPEWIREAO_PREFIX to the installed runtime and use fresh scratch with
3 GiB available plus package caches.

Tested with Julia 1.13.5, AdaptiveOpticsSim 0.4.6,
AdaptiveOpticsCalibration 0.18.2, Proper 0.4.7, PipeWireAORTC 0.9.1,
AdaptiveOpticsSimPipeWireHIL 0.6.1 and AMDGPU 2.13.1 on Radeon 680M.
Julia 1.10 LTS is excluded by project compatibility. The driver serializes
stages run in persistent processes. CPU used the floor study's app project
and only its CPU branch. The amd project includes FFTW and can reproduce
both paths without installing CUDA.

```sh
base=benchmarks/results/platform
here=$base/2026-12-18-nuisance-fit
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
