# Estimating CAL2 sensitivity with signed mirror probes

[Analysis plan](ANALYSIS_PLAN.md) · [Previous reference experiment](../2026-12-18-reference-history/README.md)

## Optical experiment

Replay the generated GPI2 production graph with the [calibrated fast loop](../2026-12-17-modal-calibration/upstream.jl).
Use independent atmosphere seeds 87 and 88, with camera seeds 1087 and
1088. After 128 settling steps retain 400 consecutive 0.5 ms pupil OPD
samples per sky. Mean corrected RMS was 53.32 and 49.71 nm. Up to seven
command coordinates clipped in the upstream controller during a step.
The two piston-removed initial pupil residuals had correlation 0.0133.

For each corrected pupil, simulate three downstream cases separately.
The null has no additional aberration. The static case adds +0.10 nm
in mode 1 and −0.10 nm in mode 29. The drift case adds −0.10 sin(10πt)
nm in mode 2 and +0.10 cos(10πt) nm in mode 30. Time t is in seconds
at each sample midpoint. Use the same four calibrated mirror directions
for both probes and injections. Convert the signed commands to physical
OPD through the mirror response. Check both signs against the directions
from a separate 10 nm calibration and check the probe command alone
against the 1 µm limit.

Alternate ±2.5 nm RMS in one mode at a time, cycling through 1, 2, 29
and 30. Repeat with the order reversed, using exactly the same underlying
atmosphere. LLOWFS takes a 2 ms exposure at each sign. SCC takes a 10 ms
fringed and a 10 ms unfringed exposure at each sign. Integrate intensity
before adding detector noise. Each sky yields 50 LLOWFS pairs or five
SCC pairs, with no averaging across restarts. The two camera schedules
are separate experiments. This is an ideal downstream optical probe,
with instantaneous settling and no feedback into GPI2. It does not
exercise shared mirror headroom, timing transients or science throughput.

## Estimation

For probe amplitude p, form the directional secant D = (I₊ − I₋)/(2p).
For SCC, I is fringed minus unfringed at each sign. For each exposure e
let kₑ be its probe sign times the chop sign divided by 2p. On a flat,
store the mean image Fₑ and four intensity derivatives Jₑ at that probe
setting. Use ±0.5 nm around each setting for the derivatives. They
measure how the response to the **probe** changes with the **unknown**
aberration. No science sequence contributes to calibration.

```text
y = Σₑ kₑ (Iₑ − Fₑ)
A = Σₑ kₑ [Jₑ, ⟨sin(10πt)⟩ₑ Jₑ, ⟨cos(10πt)⟩ₑ Jₑ]
```

Keep the separate exposure times even within one SCC chop. The sign
order changes the harmonic design. The simultaneous control averages the
two orders before fitting, so each underlying exposure has both signs.
It requires twice the photons. Compare the clean null D to this control
using relative image 2-norm, before subtracting the flat secant.

Use predicted flat variances Σₑ kₑ² Var(Fₑ) for the weights. Repeat the
[detector model](../2026-12-17-residual-calibration/detector.jl) with
eight independent trials per case, sign and exposure. The assumed
LLOWFS peak is 1,000 electrons per 2 ms on a flat. All arms use the
same conversion per second, 365 electrons/s dark current, 23 electrons
RMS read noise and a 33,000 electron well. Reject saturation. The
absolute rate is unmeasured. Propagate actual model variances separately
for the reported detector standard deviation.

Compress each weighted design by thin QR. Fit either four DC amplitudes
or eight 5 Hz quadratures by SVD over the stacked pairs. Score LLOWFS
modes 1 (static) and 2 (drift), SCC modes 29 and 30 respectively.
Static windows start at zero. Drift estimates use the trailing interval
at every 40 ms endpoint with sufficient history. Window lengths have
different endpoint counts. Each sky covers just one period. The fits
assume the frequency and signal class are known, with no extra latency.
Scores are RMS errors in nm across the listed endpoints and trials.
The paired diagnostic subtracts the matched clean zero-injection estimate
from the clean estimate. This requires a second, unobservable atmosphere
replay. The flat static check uses a distinct +0.10/−0.10 nm injection.

## Reproduction

Use Julia 1.13.5, AOS bd003dd1, simulations 903a5b3, Proper 9df4ed4,
CUDA.jl 6.6.0 on RTX 3080 and AMDGPU.jl 2.13.1 on Radeon 680M. Use
the [previous projects and bundle](../2026-12-18-telemetry-sensitivity/METHODS.md).
The driver combines stages run in persistent processes. Use empty scratch
with at least 1 GiB free. CUDA renders both full sequences. CPU and AMDGPU
independently render both signs and all cases at seed 87 samples 9, 161
and 261 for LLOWFS, fringed and unfringed respectively. GPU preparation
requires graph capture. Each backend repeats the full Float64 pixel
projection against host Float64. The detector draws, demodulation, QR,
variance propagation and small temporal solves run on the host.

```sh
here=benchmarks/results/platform/2026-12-18-alternating-probes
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
