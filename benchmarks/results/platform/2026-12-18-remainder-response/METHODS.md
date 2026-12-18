# Measuring the response to sign reversal

[Analysis plan](ANALYSIS_PLAN.md) · [Results](README.md) · [Previous matched replays](../2026-12-18-modal-leakage/README.md)

## What is being reversed?

Regenerate the GPI2 production loop on the Radeon with the same atmosphere
seeds 89–92, detector seeds 1089–1092, controller, stroke limits and settling
period used in the [matched replays](../2026-12-18-modal-leakage/METHODS.md).
The [loop log hashes](tracks.csv) compare the incident and corrected pupil
RMS, detector normalization, clipping logs and first-pupil distinctness
diagnostic. These summaries alone cannot prove identical wavefronts.
Also check the [remainder RMS](pupils.csv) and the [positive full-scale
camera estimate](prior.csv) against the original experiment.

For each corrected pupil, [project out modes 1, 2, 29 and 30](../2026-12-18-modal-leakage/split.jl)
by Float64 QR on the piston-removed illuminated pupil. Use the same
full-grid complementary field r as the original study. For flat f render
f + ar and f − ar with a = 1 and 1/2. Both signs keep the flat. Reuse the
Float32 complementary input at a = +1, widen for scaling, then convert back
to Float32 for the optical graph. Use the same instantaneous pupil for
LLOWFS and both SCC states. Add no science signal, CAL2 detector draws,
chop delay or mirror probes. Upstream sensing noise remains in the loop.

## Distinguishing response terms

Let I be LLOWFS intensity or simultaneous fringed minus unfringed SCC
intensity. Use the same [four-column weighted inverse](../2026-12-18-modal-leakage/acquire.jl)
K as in the replay study. Subtract the unperturbed flat and widen all
intensities to Float64 before differencing. For each mode define

```text
y(a) = K [I(f + ar) − I(f)]
O(a) = [y(a) − y(−a)] / 2
E(a) = [y(a) + y(−a)] / 2
D(a) = O(a) / a
L    = D(1/16)
y(a) = aL + [O(a) − aL] + E(a)
```

The sign-even response E cannot arise from a fixed linear mapping of r
once the flat is removed. The sign-odd response O contains linear leakage
and higher odd powers. Use short push–pull evaluations at 1/8 and 1/16
to estimate the slope around the flat and its sensitivity to step size.

The [window scores](windows.csv) are signed averages. The [summary](summary.csv)
reports RMS across those window estimates, including any bias. All response
columns use nm of estimated OPD. The applied scales are dimensionless.

| Column | Meaning |
| --- | --- |
| plus, minus | Estimates at the positive and negative scaled pupil |
| odd, even | O(a) and E(a) |
| linear | aL, the local linear estimate scaled to the test amplitude |
| odd_excess | O(a) − aL |
| nonlinear | y(a) − aL, including the even term |
| step_change | D(1/16) − D(1/8), sensitivity to halving the short step |
| slope_change | D(1) − D(1/2), zero for a linear odd response |
| curvature_change | E(1) − 4E(1/2), zero for a quadratic even response |

The last three columns compare scales and repeat on both rows. The
finite-difference L is an estimate. Truncation and numerical cancellation
can both change it. The step check is a sensitivity diagnostic, not an
error bound. Do not add the RMS values of signed contributions.

Use the same two consecutive 160 ms windows per sky and 16 instantaneous
samples per window as before. The samples are 10, 30, …, 310 on a 0.5 ms
clock. The odd and even **sampling** subsets are the two interleaved
sets of eight times, independent of the optical sign decomposition.
Use all samples as the primary result. Windows from a given sky and
nearby samples are correlated. Four simulated skies do not establish
a hardware limit or the best operational calibration.

## Numerical verification

The common optical samples use CUDA. All three backends project every
pair in Float64 through the same inverse derived on AMDGPU. Each projection
is checked against CPU. For the [independent native comparison](native.csv)
choose (sky, window, stratum) = (89, 1, 1), (90, 2, 7), (91, 1, 9) and
(92, 2, 15). Render all scales and signs on each device, including the
flat and a separate +0.1 nm mode 1 and −0.1 nm mode 29 calibration check.
Use native flats and the common K. Compare image 2-norm, flux, individual
estimates, odd slopes and even terms on the scored modes. Hardware
differences in slopes can be amplified by division by a small step.
The four selected states are checks on numerical scale and do not
bound numerical errors on untested inputs.

## Reproduction

Use AOS main 16ea3ab6 for the prior scripts, simulations a14fec3,
Julia 1.13.5 and the two registered [floor study projects](../2026-12-18-atmospheric-floor/METHODS.md).
Julia 1.10 LTS is excluded by project compatibility. Tested with
AdaptiveOpticsSim 0.4.6, AdaptiveOpticsCalibration 0.18.2, Proper 0.4.7,
PipeWireAORTC 0.9.1, AdaptiveOpticsSimPipeWireHIL 0.6.1, CUDA 6.6.0
on RTX 3080 and AMDGPU 2.13.1 on Radeon 680M. The 44 [simulation
inputs](../2026-12-17-modal-calibration/cal2-inputs.sha256) and both
[bundle files](../2026-12-17-modal-calibration/bundle.sha256) matched.
Point CALDIR at the modal study's cal2 bundle and use the installed
PipeWireAO runtime. Allow 3 GiB fresh scratch plus package caches.

The [driver](run.jl) combines stages executed in persistent processes.
AMDGPU produces the tracks and inverse. CUDA supplies the common
signed images. Start those two processes together so they can exchange
completed batches, then run CPU for the final comparisons.

```sh
set -e
here=benchmarks/results/platform/2026-12-18-remainder-response
work=$(mktemp -d)
for project in app amd
do
    cp -r "$here/../2026-12-18-atmospheric-floor/$project" "$work/"
done
export JULIA_LOAD_PATH="@:@stdlib" JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export HSA_OVERRIDE_GFX_VERSION=10.3.0 ROCM_PATH=/opt/rocm
unset GPU_MAX_HW_QUEUES
printf '[ROCm_Runtime]\nlocal = true\n' > "$work/amd/LocalPreferences.toml"
for project in app amd
do
    julia --startup-file=no --project="$work/$project" -e 'using Pkg; Pkg.instantiate()'
done
julia --startup-file=no --project="$work/amd" "$here/check.jl"
run_remainder() {
    julia --startup-file=no --project="$work/$1" "$here/run.jl" "$2" \
        ../adaptive-optics-simulations "$work/raw" "$CALDIR" "$work/results"
}
run_remainder amd amd &
radeon=$!
run_remainder app cu
wait "$radeon"
run_remainder app cpu
```

## Additional numerical control

The short SCC slope varied across devices. To gauge sensitivity to
finite precision, [repeat the CUDA renders](piston.jl) after subtracting
the spatial mean OPD of the remainder on the illuminated pupil. Apply
the same constant over the full grid before scaling and rounding.
This changes the global phase at each wavelength. Ideal intensity is
invariant. The CSV reports centered minus original estimates and maximum
relative intensity and flux differences over both signs and all scales.
The slope-change column compares D(1) − D(1/2) with and without piston.
For the alternative 1/8 slope, add a times the signed step-change
column to the nonlinear column in each window before computing RMS.
This is a sensitivity check, not an absolute numerical error bound.
