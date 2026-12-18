# Static recovery and drift tracking

[Analysis plan](ANALYSIS_PLAN.md) · [Previous atmospheric study](../2026-12-17-state-calibration/README.md)

## Controlled inputs

The two GPI2 tracks use fresh atmosphere seeds 75 and 76 and the preceding
study's detector seed rule. After 128 settling steps, run 400 consecutive
0.5 ms samples per sky. Downstream of GPI2, render the following three
cases with the same corrected pupil. Each coefficient multiplies its
physical 1 nm RMS mirror direction. Time t is the sample midpoint in seconds.

| Case | LLOWFS direction | SCC direction |
| --- | --- | --- |
| Reference | zero | zero |
| Static | mode 1, +0.10 nm | mode 29, −0.10 nm |
| Drift | mode 2, −0.10 sin(10πt) nm | mode 30, +0.10 cos(10πt) nm |

[Acquisition](acquire.jl) also renders ±0.5 nm probes of all four modes
on the reference pupil at every time step. The resulting sensitivity is
an optimistic diagnostic. The exact unperturbed atmosphere, paired reference
and drift frequency are available by construction. An operating RTC would
have to estimate them. Neither injection is used to choose the weights or
fit the response. These separate trials cannot establish rejection of an
unknown static bias during drift tracking.

Within each 20 ms cycle average four intensities per low exposure and
20 per SCC state. Subtract the two arms, then form F−U from the two SCC
states. Use disjoint pairs. The ten LLOWFS images and one SCC difference
are estimated separately by camera. The [earlier design function](../2026-12-17-state-calibration/design.jl)
integrates each local response with its instantaneous DC, sine and cosine
weights before chopping. All four spatial directions enter both fits.

## Noise weighting

Use the [previous camera model](../2026-12-17-residual-calibration/detector.jl).
The nominal and brighter cases assume 1,000 and 4,000 e⁻ per peak pixel of
the 2 ms flat. Neither is a measured flux. The higher setting is below
the saturation boundary in the prior test. Verify every actual read for
clipping. The source, response, noise keys and sampled observations are
paired between estimators. Each of eight independent trials per sky has
a distinct reference, static, drifting and zero-injection draw. The same
reference is used in those three differences. Reuse random keys across
brightness levels. Noise is drawn on the CPU after optical integration.

For a read with expected reference intensity I, scale s electrons per
unit intensity, dark expectation d electrons and read standard deviation
r electrons, use this predicted variance in calibrated image units.

```text
v_read = (s I + d + r²) / s²
v_low  = 2 v_read
v_scc  = 2 (v_F + v_U)
```

The factors of two account for both arms. The two SCC variances use their
own reference images. The weighted estimator divides each row of the
response A and the observation y by √v. The ordinary comparator gives
all rows equal weight. For error propagation only, compute variances with
the actual expected signal in each arm.

[Projection](projection.jl) uses thin Float64 QR on WA, where W is the
diagonal matrix of inverse standard deviations or the identity. Retain
R and the projected measurements QᵀWy for each cycle. The pixel projection
uses the same stored Float32 coefficients on each device. The arithmetic
check compares with Float64 application of those coefficients. The
remaining temporal fit uses a small Float64 SVD on the host. Restricting
R to the requested columns preserves the original least-squares objective
up to a term independent of the coefficients. No normal equations are
formed.

## Estimation and scoring

[Static estimates](estimation.jl) fit four constant coefficients over
prefixes of 20, 40, 80, 160 and 200 ms. Score the owned static coordinate
at each duration. Drift tracking fits eight unknown quadratures over
trailing windows of 20, 40 or 80 ms. Evaluate the owned instantaneous
coefficient at the **end** of the last exposure without future samples.
The seven endpoints from 80 through 200 ms are common to every width.
Overlapping windows are correlated. No extra processing delay is modeled.

Report clean error, RMS error across noise draws, false RMS on zero
injection and predicted detector standard deviation. For drift, pool
squared errors over the same endpoints before taking the square root.
The absolute criterion is 0.005 nm, 5% of the injected peak, including
at zero crossings. Repeat the decision separately for each seed,
brightness, method and camera. Do not select an estimator from the
lowest single random trial.

The [forecast](forecast.jl) repeats the same 200 ms static design with
independent detector noise. If b is the measured clean error and σ² is
the propagated variance, expected squared error after N repeats is
b² + σ²/N. Round N up to complete blocks. Leave the required time
undefined if the clean bias already exhausts the error budget. These
conditional times exclude unmodeled drift, evolving sensitivity errors
and correlated detector noise. No optical sequence longer than 200 ms
is simulated per sky.

## Conditional long integrations

As a separate check on the forecast, [accumulate static counts](accumulation.jl)
for 20, 200 and 2,000 s on the same repeated 200 ms reference scene.
Only the weighted static fit enters this check. One detector sample
represents N repeats of a particular pixel at the same point in the
scene. This keeps 2 ms and 10 ms readout noise and timing. It would be
incorrect to simulate one long exposure with a single read.

Use N times the expected photoelectrons and dark current per read,
√N times the read standard deviation and N times the unit conversion.
This uses additivity of independent Poisson charges and Gaussian read
noise. AOS applies the same Poisson approximation to the total expected
charge, so its draws need not match a sum of individually approximated
draws. Verify the largest expected charge plus ten shot-noise standard
deviations is below full well per read before using the unclipped model.
Use fresh keys and eight independent pairs per duration. The relative
pixel weights are unchanged by a common repeat factor. Project onto
the four DC columns on each backend, then solve the stacked system.
The atmosphere, detector calibration and static OPD are exactly repeated.
The estimated errors describe this conditional experiment only.

## Reproduce

Use the Julia 1.13.5 application and AMD projects and calibrated mirror
bundle specified by the [preceding study](../2026-12-17-state-calibration/METHODS.md).
The package excludes Julia 1.10 LTS. The same sibling simulation input
hashes were checked. Source versions include Proper 9df4ed4, CUDA.jl
6.6.0 and AMDGPU.jl 2.13.1. The driver combines the stages run in
persistent processes. Use fresh shared scratch with at least 2 GiB free.
Retain the CSV tables and remove the temporary camera blocks after verification.

```sh
here=benchmarks/results/platform/2026-12-17-weighted-calibration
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
