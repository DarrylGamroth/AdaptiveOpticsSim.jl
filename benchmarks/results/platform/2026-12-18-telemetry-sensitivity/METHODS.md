# Testing telemetry against the simulated CAL2 response

[Analysis plan](ANALYSIS_PLAN.md) · [Weighted study](../2026-12-17-weighted-calibration/METHODS.md)

## What the fast loop knows

Replay the generated GPI2 production graph on CUDA with the archived
[controller](../2026-12-17-modal-calibration/upstream.jl). After 128 settling
frames, keep 200 samples at 0.5 ms per atmosphere. The camera is UInt16.
The loop subtracts background, applies the flat, selects calibrated Pyramid
pixels and normalizes by the **previous** pupil mean. For sample k the
controller computes

```text
rₖ = K yₖ + bias
cₖ = cₖ₋₁ − 0.3 rₖ                    before limiting and anti-windup
```

Record rₖ before integration. The residual is the information available
from the current measurement. The command contains past residuals.
Use the existing physical command maps and the two calibrated GPI2 mirror
models to form piston-free optical path differences in nm on the valid pupil.

```text
wₖ = woofer(W rₖ) − woofer(0)
tₖ = tweeter(T select rₖ) − tweeter(0)
p̂ₖ = g_w wₖ + g_t tₖ
```

The full virtual woofer already includes tilt. The separate steering stage
and compensating subtraction belong to the command path. Use the positive
residual sign because the controller subtracts it and the plant adds the
mirror surface OPD. This linear combination is a hypothesis about what the
sensor measures, without a propagation delay or actuator dynamics.

[Fit](pupil.jl) a common pair of gains by minimizing the summed squared
pupil errors across all samples of seeds 77 and 78. Reduce the three
columns (woofer, tweeter, true corrected OPD) by Float64 QR per seed and
solve the stacked triangular systems. GPI2 detector seeds are 1000 plus
the sky seed. Use only the fitted gains and current measurements to
estimate seeds 79 and 80. Convert estimates to Float32 metres, zero the
unilluminated grid and apply the existing transpose at the CAL2 boundary.
The comparison with a one-sample delay uses samples 2 through 200 for
every pupil metric. Optical runs use all 200 samples **without** that delay.
The delay test evaluates pupil error only.

## Optical comparison

Use the [weighted study](../2026-12-17-weighted-calibration/METHODS.md)
directions, signs, units, exposure integration, detector and per-window
least squares. The atmosphere changes between seeds. The injected 5 Hz
phase starts at 0 and π respectively, covering opposite half-periods.
No fit spans the break. Inject the static pair (modes 1 and 29) and
drifting pair (2 and 30) separately at 0.10 nm amplitude. The injection
occurs downstream of GPI2. Each 20 ms cycle contains ten LLOWFS reads
and one disjoint SCC pair (10 ms fringed minus the next 10 ms unfringed).

At each 0.5 ms midpoint, use ±0.5 nm probes for each of the four modes
to form the local image derivative. Apply the DC and 5 Hz sine and cosine
weights **before** integrating derivatives. Difference the integrated
SCC arms with their own time coordinates. The flat control evaluates the
same probes once on the zero-command pupil and reuses them. For each
cycle compare the Frobenius error relative to the true design and the
norm of the no-injection image error relative to the static signal.
These include every pixel. Noise weighting applies in reconstruction.

| Method | Sensitivity | Reference subtraction | Variance for weighting |
| --- | --- | --- | --- |
| current | simulated true state | paired true state | true baseline |
| flat | zero-command pupil | paired true state | true baseline |
| paired | telemetry estimate | paired true state | true baseline |
| telemetry | telemetry estimate | predicted image | predicted baseline |

The first three hold data and weights fixed. They require access to a
matched unperturbed image. The last uses just the science read and
synthetic predictions after calibration. Its error includes both the
wrong reference and the change in weights. The noiseless null measures
the reference offset with no injected aberration. Paired clean nulls
cancel exactly. “Clean” omits CAL2 detector noise only. GPI2 measurement
noise is present throughout.

Use eight trials at an assumed 1,000 e⁻ peak per flat 2 ms LLOWFS read.
Reuse the science draws across all four methods. Independent reference
reads enter only paired cases. For the predicted reference, propagate
one read's variance per exposure. Use true injected flux only to check
noise covariance. No calibrated CAL2 flat, dark or conversion gain was
available. Response errors are dimensionless. All recovery scores are in nm.

Use growing static prefixes of 20, 40, 80 and 100 ms. For drift, estimate
the four sine and four cosine coefficients over the last 20, 40 or 80 ms
and evaluate the selected mode at the endpoint. Frequency is known.
Report all available endpoints (5, 4 or 2 per seed). Different widths
therefore cover different phases. Overlapping estimates are correlated.
The 0.005 nm criterion applies to RMS error per seed, camera, kind and
window. These two short sequences cannot establish long-term performance.

## Accumulation check

An initial direct pixel solve found a 0.00483 nm discrepancy on the
first AMDGPU LLOWFS drift estimate with the predicted reference. The
large false signal made the ordinary Float32 projection error relevant
at this study’s 0.005 nm scale. As a follow-up, repeat the synthetic
reference multiplication on all backends with both operands widened
to Float64. Keep the same Float32 weights and observations, QR factors
and final temporal fit. Report the widened result for this method
and retain [the differences](precision.csv) over all windows. Paired
methods retain the earlier Float32 projection.

For the first cycle, independently flatten the images in Float64, compute
the per-exposure variances and solve directly on all weighted pixel rows.
Compare the noiseless signal and null estimates to both projections.
Check the widened estimates against the original 0.001 nm absolute
tolerance. In this diagnostic, subtracting the fitted null estimates
the contribution of the injected signal alone at the predicted weights.
This would require the unknown true baseline in operation.

## Reproduce

Use the [weighted study environments](../2026-12-17-weighted-calibration/METHODS.md)
and the same calibrated command bundle. The simulation inputs matched
[these hashes](../2026-12-17-modal-calibration/cal2-inputs.sha256).
Julia 1.13.5, CUDA.jl 6.6.0 and AMDGPU.jl 2.13.1 were used. The package
excludes Julia 1.10 LTS. The driver combines stages exercised in persistent
Julia processes. Use fresh scratch with at least 2 GiB free.

CUDA supplies the full optical sequence. CPU and AMDGPU independently
render the first true and predicted sample of each arm (seed 79, samples
1, 1 and 21), including probes and true injected images. Both GPUs require
all graph nodes captured. Each backend repeats the full Float32 pixel
projection on the common sequence. Detector draws, QR, covariance and small
temporal fits use the host. Compare each projection with Float64 and check
cross-backend scores and decisions. This is an offline identifiability test.
There is no real-time budget or hardware qualification claim.

```sh
here=benchmarks/results/platform/2026-12-18-telemetry-sensitivity
work=$(mktemp -d)
export JULIA_LOAD_PATH="@:@stdlib" JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export HSA_OVERRIDE_GFX_VERSION=10.3.0 ROCM_PATH=/opt/rocm
unset GPU_MAX_HW_QUEUES
julia --startup-file=no --project="$APP" "$here/check.jl"
for backend in cu cpu amd
do
    project="$APP"
    if [ "$backend" = amd ]
    then
        project="$AMD"
    fi
    julia --startup-file=no --compiled-modules=existing --project="$project" \
        "$here/run.jl" "$backend" ../adaptive-optics-simulations \
        "$work/raw" "$CALDIR" "$work/results"
done
```
