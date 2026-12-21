# Matched CAL2 replays

[Analysis plan](ANALYSIS_PLAN.md) · [Measurements](README.md) · [Preceding timing study](../2026-12-18-atmospheric-floor/README.md)

## Inputs and conventions

Reuse the [production GPI2 loop](../2026-12-17-modal-calibration/upstream.jl)
and [CAL2 camera graphs](../2026-12-17-modal-calibration/optical.jl).
The regenerated skies use atmosphere seeds 89–92 and detector seeds
1089–1092. Keep the same 128 settling steps, previous-frame normalization,
controller limits and 0.5 ms sample interval. Each sky provides two consecutive
160 ms windows. The 640 post-settling samples are correlated. Keep the
four skies separate and do not count the eight windows as eight independent
skies. No downstream aberration, probe, sequential chop delay or CAL2
detector draw enters the estimates.

Recompute the ordinary four-column derivative on a flat with ±0.5 nm
push–pull. Use the [same weighted QR](../2026-12-18-atmospheric-floor/projection.jl)
as the timing study. The camera weights use the nominal 2 ms and 10 ms
LLOWFS and SCC settings. The flat 1,000 electron peak per 2 ms remains
an assumption and enters only through these fixed weights. SCC uses
fringed minus unfringed, both evaluated at the same pupil. Verify the sign
and scale with the separate +0.1 nm mode 1 and −0.1 nm mode 29 injection.

## Three input states

Let w be corrected OPD relative to the flat. The columns of D give the
physical OPD of the four mirror directions 1, 2, 29, 30 in metres per nm.
C selects the illuminated samples, removes piston and converts to nm.
Fit all four coefficients jointly and reconstruct on the original grid.

```text
P = CD
a = argmin ‖Pa − Cw‖₂
m = Da
r = w − m
```

[Fit by QR](split.jl) in Float64. Only the fit removes piston. Preserve
the physical modal maps, including their own piston. The remainder keeps
the difference from the original. At the Float32 graph boundary supply
the flat plus m, the flat plus r, and the original pupil. Check the
maximum full-grid reconstruction error, residual projection back onto P
and energy closure on the piston-removed support. The projection is
unweighted on the support, distinct from the camera weighting.

Let I(z) denote the camera response at flat plus z and K the fixed
reconstructor. The following values are signed four-component estimates.

```text
M = K[I(m) − I(0)]
R = K[I(r) − I(0)]
X = K[I(w) − I(m) − I(r) + I(0)]
F = K[I(w) − I(0)] = M + R + X
```

Widen intensities to Float64 before subtraction. Form X at the pixel
level, project it independently and check signed closure. X measures
nonadditivity between the two fields. It includes interactions of every
order and numerical error. R measures apparent signal from the complementary
field alone, including its own nonlinear response. M − a checks the
response to the isolated mirror modes. This design cannot separate linear
leakage from self-nonlinearity within R.

## Sampling and scores

[Replay](acquire.jl) frames 10, 30, …, 310 of each 320-frame window.
These are the earlier of the two central samples in each 10 ms stratum.
Use the same times for every arm and state. The signed mean over the 16
states estimates the window mean. Report RMS of these signed window
estimates across all windows. Also score alternating sets of eight to
check whether sampling changes the ordering of the terms. These checks
do not demonstrate convergence to 320 optical samples.

The [sample table](estimates-cpu.csv) stores k = 1–16 and an extra
k = 0 for propagation of the mean of all 320 OPDs. The
[averaging control](averaging.csv) separately subtracts the response to
the mean of the same 16 sampled OPDs from the mean of their responses.
The latter holds sampling fixed when testing propagation and averaging
order. Projection of the physical pupil is linear, so its mean must agree
across these two orders.

[Windows](windows.csv) and [summary](summary.csv) retain all modes.
A term's signed share is its dot product with F across the eight windows
divided by FᵀF. These shares add to one and can be negative or exceed one
under cancellation. RMS magnitudes do not add. The prior comparator uses
the earlier full-duty matched component at 0.5 ms. Its difference includes
the sampling, regenerated closed-loop trajectory and calibration changes.
It cannot be interpreted as the native backend error.

## Verification and reproduction

Use Julia 1.13.5 with the [registered project](../2026-12-18-atmospheric-floor/amd/Project.toml).
The project excludes Julia 1.10 LTS. The measured versions were AOS 0.4.6,
AOC 0.18.2, Proper 0.4.7, PipeWireAORTC 0.9.1, AdaptiveOpticsSimPipeWireHIL
0.6.1, KernelAbstractions 0.10.9 and AMDGPU 2.13.1. Use the installed
PipeWireAO runtime and the [modal calibration bundle](../2026-12-17-modal-calibration/README.md).
Set CALDIR to its cal2 subdirectory. The 44 [instrument inputs](../2026-12-17-modal-calibration/cal2-inputs.sha256)
and both [bundle files](../2026-12-17-modal-calibration/bundle.sha256)
matched the recorded hashes. Use fresh scratch with 2 GiB free beyond
the package and compilation caches.

```sh
here=benchmarks/results/platform/2026-12-18-modal-leakage
work=$(mktemp -d)
cp -r "$here/../2026-12-18-atmospheric-floor/amd" "$work/env"
printf '[ROCm_Runtime]\nlocal = true\n' > "$work/env/LocalPreferences.toml"
export JULIA_LOAD_PATH="@:@stdlib" JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export HSA_OVERRIDE_GFX_VERSION=10.3.0 ROCM_PATH=/opt/rocm
unset GPU_MAX_HW_QUEUES
julia --startup-file=no --project="$work/env" -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project="$work/env" "$here/check.jl"
for b in amd cpu
do
    julia --startup-file=no --project="$work/env" "$here/run.jl" "$b" \
        ../adaptive-optics-simulations "$work/raw" "$CALDIR" "$work/results"
done
```

The driver combines stages exercised in persistent processes. AMDGPU
regenerated the tracks, calibration and full optical sample set with
all optical graph nodes captured. CPU and AMDGPU each projected the same
images in Float64. Native CPU verification separately rendered the three
fields through all arms at strata 1, 3, …, 15 in chronological window
order, using the same input arrays and inverse and a native flat.
The previous study's CUDA figures were read from disk. No CUDA execution
was performed. An interrupted AMDGPU session resumed from completed
samples after reproducing the flat and the last triplet exactly.
