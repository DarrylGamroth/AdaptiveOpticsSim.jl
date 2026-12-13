# High-contrast imaging and control

## Objective and scope

Deliver reusable, independent Julia optical models, calibration algorithms and
repeatable numerical evidence for instrument designers. Treat a validated
prescription, a controller simulation and a physical bench as separate results.
Keep runtime execution independent of reference generators. Preserve scalar
capture, ownership, deterministic reset and the public propagation contract.
No releases, upstream writes, data regeneration in instrument repositories or
modifications to live RTC services.

## Sources and environment at entry, 2026-12-12

Remote default branches checked using git ls-remote. Reproducible source IDs
below are commits, not instructions to follow moving heads.

| Source | Revision and existing coverage |
|---|---|
| AdaptiveOpticsSim.jl | main d405e0ed3b6a8c883d1776e8ccf0fdf200a18188, 0.4.1. Scalar FFT/Fresnel, typed optical planes and optical trains, sampled DM, LiFT, atmospheric and spectral replay, detector integration and graphs. |
| public-packages/AdaptiveOpticsCalibration | main 5759cc9bdf625630a6ddb40b304f00954b87a6fa, released 0.18.0. Signed probes, reconstruction, phase retrieval, covariance. Exclude private 90c92a1 (0.17.6). New numerical methods require the local development tree. |
| Proper.jl | main 7f95d51a00ed2a7470bd7d80a4ebdef9e008d3cf, 0.4.5. Evolving reference surfaces, sampling, FFT relays, explicit physical masks and Roman parity harness. Scalarized polarization aberration maps. |
| adaptive-optics-simulations | origin/main 2424a6670c6482df5e385d47fbd602be5c61f441. Local 321af0da7231597ce1a279a67e7607f76213a5e4 plus user edits excluded from pinned evidence. |
| JuliaFilterGraph | origin/main 53590f5ec67a5e87af8a52d3567d7b71dfbe4773, FGA 0.13.12. Existing operational SCC, command adoption and controller execution. Leave local 2242406 and its changes alone. RTC 0.7.45 weak dependencies exclude this AOS/AOC pair. |
| AdaptiveOpticsSimPlots | main c5d4585df300fcbd120454b74f76606260c74e3b. Optional visualization only. |
| HCIPy | RTC_planning/hcipy master 69ec95b372e3dc6fc16b34cde8291feeffb13cc9 (MIT), linearization, MFT, zoom, Lyot, EFC tutorial, Jones and phase-preserving fiber modes. Older hcipy a4f6ce55d49a2d58d9e7235edddaea9b7a20cb7c for existing fixtures. |
| SPECULA | Existing MIT references d36e8d20eb541b5d32341baba696fb295116b399, remote main 21087fe48e68bbe2bf52301292d1d4d29963e112. Preserve pinned baseline. |
| proper-models | master a68306f9bda8170be2d9c9a4cb9bad0d2970969f. Proper Phase B harness uses equivalent filenames mapped from public Roman preflight data 2.0.2, including substitutes. |

Julia 1.13.5, one Julia, FFTW and BLAS thread. Older LTS excluded by package.
Separate CPU, CUDA and AMDGPU environments and ordinary hardware runs.
Use Pkg.develop in disposable environments for unreleased AOC. Never commit
manifests. Reference Python 3.13.5, NumPy 2.4.4, SciPy 1.17.1. Prefer small
deterministic fixtures with generation scripts, pinned revision checks and
attribution. No GPL reference code. Evaluate overhead separately from warm
runs. Inspect array sizes before materializing response matrices.

Local branches science/high-contrast (integration), science/coronagraphs and
science/jones-fiber from clean AOS, science/focal-control from public AOC.
Worktrees under /tmp/aos-hci-20261212/{aos,lyot,vector,aoc}. Keep deliverables
in local Git, excluding ephemeral test outputs. Benchmarks/results archives
omitted from sparse trees. No competing performance runs.

## Follow-up validation, 2026-12-12

Starting point is clean AOS main at 0fa0bbeb. Use the tracked instrument
prescriptions at 321af0da without changing the simulations checkout. Keep
native packets and full images temporary. Preserve scripts, input identities,
quantitative tests and results here.

1. **GPI2 to CAL2** (complete). Freeze a simulated GPI2 pupil. Compare
   the published packet path with a separate HCIPy calculation from native
   amplitude and OPD. Check signed probes, fields, flux, SCC modulation,
   LLOWFS response, radial contrast and companion transmission. Separate
   the scalar 1024² prescription from the larger C-RED 2 camera profiles.
   Test sampling and axis conventions without fitting shifts, gain or piston.
2. **Numerical limits** (complete). Hold physical
   coordinates and the contrast definition fixed while varying pupil pitch,
   support, focal extent and integration separately. Measure a known null
   alongside physical leakage, comparing CPU and CUDA in both precisions.
   Report discretization separately from arithmetic error. Keep convergence
   results specific to the tested geometries.

### CAL2 optical handoff

[Reproduction and conventions](test/reference_propagation/README.md#gpi2-pupil-to-cal2) · [224 comparisons](benchmarks/results/platform/2026-12-12-optical-validation/cal2-hcipy.csv)

The 240² native pupil SHA-256 was
`4706647f3880c05c006f832253d18c220f025aae00832bacc205e8b5a33276a6`.
The publisher produced packet
`c629161b4a478b73e7a489cb012b4a0e2a857be9f31600a55fae65ff1b26f1e2`.
Only the packing subprocess used the HIL 0.5.14 environment with AOS 0.3.33.
The optical calculations used AOS 0.4.2, Proper 0.4.5, Julia 1.13.5 and
CUDA.jl 6.6.0 on an RTX 3080. The registered AOS source and extensions
matched this checkout. CUDA graph capture and reset passed for each branch.
The software replay passed 83 checks per precision at 1024² and 15 camera
checks. CPU/CUDA agreement and external accuracy are separate criteria.

For the 1.55 μm scalar prescription, relative errors use the HCIPy norm
for each quantity. The 1024² Float64 grid gave maximum envelope, intensity
and flux errors of 1.26 × 10⁻¹⁰, 2.48 × 10⁻¹⁰ and 2.48 × 10⁻¹⁰ on either
backend. The SCC difference error stayed below 2.89 × 10⁻¹⁰. The LLOWFS
response to opposite 40 nm OPD ramps agreed within 2.22 × 10⁻¹⁰.
As negative controls, transposing the incident arrays or reversing the
OPD sign in HCIPy increased the GPI2 SCC image error to 0.935 and 0.987.

Unfringed raw contrast for unit-width bins from 2 to 10 λ/D, with the
flat-phase GPI2 illumination, was 1.8704e-4, 9.7200e-4, 2.6238e-4,
9.1081e-5, 1.1429e-4, 9.5809e-6, 8.1107e-6 and 3.1348e-6. Each mean
uses the same clear on-axis peak. The ray scale was −4.46937 cells per
λ/D. The companion landed within half a pixel per axis of its prediction.
Within 1 λ/D, the masked and clear powers were 54.386% and 53.993% of
incident power. The ratio 1.00727 compares two finite-aperture outputs.
The entire masked grid collected 72.566% of incident power.
Maximum relative disagreement with HCIPy was 1.27 × 10⁻¹² across the
eight annuli and 2.38 × 10⁻¹⁰ in companion core fractions.

The Float32 C-RED 2 profile used the GPI2 frame and independent Float64
HCIPy propagation followed by rectangular pixel integration. Errors below
are relative to each HCIPy product. The signed difference uses the same
incident pupil in the two SCC states.

| Product | CPU image | CUDA image | CPU flux | CUDA flux |
|---|---:|---:|---:|---:|
| SCC | 2.229e-4 | 2.251e-4 | 1.549e-5 | 2.481e-5 |
| SCC unfringed | 2.229e-4 | 2.251e-4 | 1.549e-5 | 2.482e-5 |
| SCC difference | 1.432e-3 | 1.432e-3 | — | — |
| LLOWFS | 2.603e-4 | 2.603e-4 | 6.803e-7 | 5.885e-6 |

CPU and CUDA agreed within 1.072e-5 for images and 9.34e-6 for flux.
The SCC difference is only 0.239% of the fringed image norm. Compare it
directly because image parity alone gives a weak bound on the difference.
These errors describe the specified input, nominal masks and discrete
grids. They do not quantify alignment uncertainty or achievable contrast
on a physical instrument.

### CAL2 precision limit with Proper 0.4.5

On the same 1024² grids the Float32 SCC envelope **missed the exploratory
0.5% full-field target** on both backends for the GPI frame, flat and both
signed probes, in both chopper states. The largest error was 0.610%.
The table uses relative norms against HCIPy. The annular entry is the
largest relative error of any single annulus.

| Float32 quantity | CPU | CUDA |
|---|---:|---:|
| GPI frame, entire SCC envelope | 5.5293e-3 | 5.5289e-3 |
| GPI frame, SCC envelope within 10 λ/D | 1.1982e-3 | 1.1984e-3 |
| GPI frame, SCC difference | 1.3677e-3 | 1.3722e-3 |
| GPI frame, LLOWFS envelope | 6.6096e-4 | 6.6029e-4 |
| LLOWFS signed response | 3.5363e-3 | 3.4960e-3 |
| Worst contrast annulus | 7.2444e-4 | 7.2256e-4 |
| Companion core fractions | 2.5303e-5 | 3.2806e-5 |

The [CPU trace](benchmarks/results/platform/2026-12-12-optical-validation/cal2-scc-precision.csv)
compares the same GPI frame against the Float64 graph after each surface.
The first large jump from 2.39e-4 to 5.69e-3 occurs on propagation 69.
The error reaches 1.09e-2 on propagation 79. Both change reference
surface. Rounding only the field to ComplexF32 after each operation leaves
8.33e-8 final error. With Float32 operations, translating both axial
coordinates by the current position before each step reduces final pitch
error from 29.0 to 1.47 ppm and field error from 5.53e-3 to 2.39e-4.
This isolates sensitivity to the axial origin in the reference geometry.
The translation is an offline experiment. Applying it indiscriminately
would change the meaning of absolute surface positions.

### CAL2 geometry precision, 2026-12-13

[HCIPy comparison](benchmarks/results/platform/2026-12-13-cal2-geometry/cal2-hcipy.csv) · [CPU trace](benchmarks/results/platform/2026-12-13-cal2-geometry/cal2-scc-precision.csv) · [Captured replay](benchmarks/results/platform/2026-12-13-cal2-geometry/cal2-replay.csv)

The comparison used the AOS 0.4.3 candidate based on `0fa0bbeb` and
the Proper 0.4.6 candidate based on `7f95d51`. AOS requires the
new Proper geometry option. The same
GPI2 native input, published packet, instrument YAML, Julia 1.13.5,
CUDA.jl 6.6.0, RTX 3080 and HCIPy revision were used for the comparison.

AOS preserves the authored prescription in Float64. Proper computes
z, waist location, radius of curvature, sampling and phase coefficients in
Float64 before rounding the separable phasors into ComplexF32 storage.
This keeps absolute surface positions intact. Field buffers and FFTs stay
ComplexF32. Aperture edges are tested in geometry precision and sampled
mask phases are evaluated before their complex multipliers are rounded.
A declared detector grid still uses the requested output type.

The CPU SCC pitch agreed exactly with the Float64 trace at every surface.
Field errors at surfaces 69 and 79 fell from 5.69e-3 and 1.09e-2 to
2.61e-6 and 3.62e-6 respectively. Changing the axial origin in the
diagnostic now changes the final field error by less than 2e-9. The
ordinary path reproduces the CPU graph's saved field exactly. In the small
regression, a 10.34 mm focus after a 127.98 m path produced relative field
error 1.21 on the released packages and 1.68e-7 after the change. The
corrected Float32 and Float64 trains both returned 2.8588891553920515e-8 m
per pixel.

All 30 full-field comparisons at 1024² passed the 0.5% target on CPU and
CUDA combined. The released versions missed 16. The independent script
now fails on any miss. Each entry below is relative to HCIPy.

| ComplexF32 result at 1024² | CPU | CUDA |
|---|---:|---:|
| GPI2 SCC envelope | 3.952e-6 | 8.523e-6 |
| Largest full-field error | 3.958e-6 | 8.877e-6 |
| Largest image error | 7.767e-6 | 1.754e-5 |
| Largest flux error | 7.597e-6 | 1.610e-5 |
| GPI2 SCC difference | 2.343e-4 | 2.338e-4 |
| LLOWFS signed response | 1.041e-4 | 1.064e-4 |
| Worst contrast annulus | 2.646e-6 | 6.893e-6 |
| Companion core fractions | 7.517e-6 | 1.554e-5 |

The field comparison uses the complex envelope on each native reference
surface. The camera comparison uses integrated intensity. Neither measures
a physical contrast floor.

| ComplexF32 propagation and C-RED 2 pixel integration | CPU | CUDA |
|---|---:|---:|
| SCC image | 5.970e-6 | 1.691e-5 |
| SCC flux | 5.844e-6 | 1.576e-5 |
| Unfringed SCC image | 5.974e-6 | 1.691e-5 |
| Unfringed SCC flux | 5.845e-6 | 1.575e-5 |
| SCC difference | 1.401e-4 | 1.343e-4 |
| LLOWFS image | 6.013e-6 | 1.175e-5 |
| LLOWFS flux | 5.961e-6 | 1.172e-5 |

The AOS Proper CPU suite, CUDA train suite and CUDA plane response checks
passed, as did Proper's propagation numerics, geometry, prepared propagation
and prepared phase tests on CPU and CUDA. The final focused check covered
the fixed-grid Fourier mode, device entrance and reset on both backends.
The CAL2 replay passed 181 checks including native capture of every branch
and exact post-reset CUDA images. All 224 HCIPy comparisons passed. The
Float64 comparison results were unchanged at the reported precision.
The candidate was tested on Julia 1.13.5. The package excludes older
Julia versions. AMDGPU was outside this comparison.

The [benchmark](benchmarks/cal2_precision.jl) used the same first pupil
in both builds. Each branch ran independently with one Julia, BLAS and
FFTW thread. Each sample includes one captured graph step and completion.
Preparation, input copies and image readback were outside the timed region.
Three blocks of 32 steps follow warmup and separate host and device
allocation probes. The sample distribution describes these runs on one
GPU. It cannot establish a latency guarantee.

The first candidate evaluated every aperture subcell in Float64.
Changing just the centered circle arithmetic back to Float32 on SCC
reduced the 1024² median from 11.28 to 6.19 ms, but changed the image
by 5.22e-7 in relative norm. The final device path retains the Float64
radius. With an odd number of subcells per pixel, subcell centers have
integer coordinates when measured in subcell widths. Comparing squared
integer distances to the floored squared limit avoids repeated floating-point
divisions. A fused multiply-add detects products rounded up to an integer.
Large grids and shifted apertures retain floating-point evaluation.

All 126 saved products matched byte for byte after this optimization.
Separately, the device circle previously expanded the radius by 1e-10
before squaring, while the CPU applied that tolerance to squared distance.
At radius 1 − 7.5e-11 pixels, the adjacent pixel included 54 of 121
subcells on CUDA and 53 on CPU. Both now include 53 for Float32 and
Float64 fields. The two tolerance formulas selected the same subcells
in all 97 in-grid aperture edge regions of the six CAL2 prescriptions.
The final CUDA replay also matched the saved data in all 85 capture,
field, image and reset checks.

Median synchronized CUDA time in milliseconds per branch, 96 samples each.
The three builds in the raw data are `before` (registered packages),
`float64_edges` (first candidate) and `after` (integer subcell distances).
All nine configurations in each build recorded zero warmed host and device
bytes. The probes measure replay allocations, excluding preparation and
resident storage.

| Branch and grid | Released | Float64 edges | Final | Final vs released |
|---|---:|---:|---:|---:|
| Float32 SCC 1024² | 5.953 | 11.216 | 6.197 | +4.11% |
| Float32 unfringed 1024² | 5.961 | 11.185 | 6.201 | +4.04% |
| Float32 LLOWFS 1024² | 4.862 | 8.584 | 5.084 | +4.57% |
| Float32 SCC camera 3072² | 59.901 | 74.566 | 62.497 | +4.33% |
| Float32 unfringed camera 3072² | 59.948 | 74.746 | 62.515 | +4.28% |
| Float32 LLOWFS camera 4096² | 92.358 | 109.325 | 94.499 | +2.32% |
| Float64 SCC 1024² | 36.461 | 36.517 | 36.484 | +0.06% |
| Float64 unfringed 1024² | 36.513 | 36.483 | 36.460 | −0.15% |
| Float64 LLOWFS 1024² | 28.694 | 28.800 | 28.680 | −0.05% |

For this prescription, retain Float64 geometry with ComplexF32 storage.
The largest full-field error fell from 0.610% to 0.000888% for a measured
2.3–4.6% increase in Float32 replay time. Keep the full Float64 path as
the numerical control for tighter error budgets and other prescriptions.

### Registered Proper integration, 2026-12-13

After publication of [Proper 0.4.6](https://github.com/DarrylGamroth/Proper.jl/releases/tag/v0.4.6)
at `fcc216b`, the installed source matched registry tree
`b5b55bea45f8cf5a983b8b61b766403e2c7d939b`. The AOS 0.4.3 checkout
was the only path dependency. Julia 1.13.5 resolved CUDA.jl 6.6.0,
PipeWireAORTC 0.7.46 and AdaptiveOpticsSimPipeWireHIL 0.5.15 together.
Both the native GPI2 pupil and the packed packet reproduced the
[original SHA-256 values](#cal2-optical-handoff).

With one Julia, BLAS and FFTW thread, the Proper integration suite passed
5,922 CPU checks. The CUDA optical train, spectrum and compiled path suites
passed 858, 297 and 6,661 checks respectively. The high-contrast selector
passed 436 checks on CPU and 456 on the RTX 3080. CUDA passed 779
external-pupil checks.

The [offline instrument replays](docs/backend-validation-guide.md#instrument-replays)
passed all 238 checks for REVOLT Classic, Copper, GPI2, GPI2 optical
and the three CAL2 branches. Every CUDA graph captured all its nodes.
Each warmed replay allocated zero measured host and device bytes.
The largest relative flux discrepancy against CPU was 1.001 × 10⁻⁵.
The largest difference in quantized detector frames was one code.

The GPI2 → CAL2 replay passed 181 checks over the reference, matched
and camera grids. Across 33 exposures, the largest relative image and
flux differences from CPU were 1.118 × 10⁻⁵ and 9.912 × 10⁻⁶.
The 62-step SCC trace reproduced the archived CSV byte for byte.

### Charge-two vortex convergence

[Numerical study](test/vortex_convergence.jl) · [160 measurements](benchmarks/results/platform/2026-12-12-optical-validation/vortex-convergence.csv)

Run from the repository root with both projects instantiated. Omit
`cuda` for a CPU-only sweep. Julia 1.13.5 with one Julia and one BLAS
thread passed 554 checks on CPU and CUDA across 40 configurations.

```sh
JULIA_LOAD_PATH="@:$PWD/test/cuda:@stdlib" julia --startup-file=no --threads=1 --project=. \
    test/vortex_convergence.jl /tmp/vortex-convergence.csv cuda
```

At 700 nm and D = 1 m, compare 1,596 fixed samples from 2 to 6 λ/D on
a 64² science grid with pitch 0.25 λ/D. Normalize each complex output by
the matching unocculted peak amplitude with the same stop. For the clear
disk the true field vanishes inside the Lyot stop. For the 0.15 m radius
obstruction the transmitted field in 0.21 < r < 0.42 m is
(0.15/r)² exp(2iθ). Its analytic Fourier integral gives mean raw contrast
4.12109568001798e-4. Independent SciPy integration of r J₀ and J₂/r gives
4.12109568001797e-4. The CSV reports relative complex field and mean
contrast errors against this result. Delta power is mean |E − E₆₄,CPU|²
on the identical discrete grid, with reductions in Float64.

![Numerical leakage versus focal support and pupil sampling](benchmarks/results/platform/2026-12-12-optical-validation/vortex-convergence.svg)

With 256 samples across D, extending the outer focal half-width from 8 to
128 λ/D reduced clear leakage from 2.11e-6 to 1.79e-11. At 32 λ/D the
mean stayed within 0.004% when padding increased from one to four pupil
diameters. Increasing pupil sampling alone at that extent did not lower
the residual. Four subcells per mask axis at a coarse 0.25 λ/D pitch
increased the obstructed contrast error from 0.131% to 1.04%. Refining
the pitch to 0.0625 λ/D with four subcells reduced it to 0.113%.
Mask averaging alone cannot resolve the varying focal field.

The finest run used 512 samples across D, outer half-width 256 λ/D,
outer and inner pitches 1/8 and 1/40 λ/D, one mask sample per cell and
16 × 16 integration at the pupil and Lyot edges. The inner half-width
was 2.4 λ/D and the raised cosine transition spanned 0.75 to 2.25 λ/D.

| Backend | Precision | Clear mean | Brightest clear pixel | Obstructed mean | Relative field error |
|---|---|---:|---:|---:|---:|
| CPU | Float64 | 1.2117e-13 | 7.538e-13 | 4.1208755e-4 | 1.0531e-4 |
| CPU | Float32 | 1.2292e-13 | 7.783e-13 | 4.1208734e-4 | 1.0544e-4 |
| CUDA | Float64 | 1.2117e-13 | 7.538e-13 | 4.1208755e-4 | 1.0531e-4 |
| CUDA | Float32 | 1.2301e-13 | 7.744e-13 | 4.1208761e-4 | 1.0534e-4 |

The finest obstructed mean agreed with the analytic result within 0.0054%.
The previous refinement at 256 samples and 128 λ/D still leaked 1.95e-12.
The measured residual is specific to this grid. It is still changing with
sampling and cannot establish a universal contrast floor. Across all 40
grids Float32 clear-field delta power stayed below 1.35e-16. Interference
with the sampling residual changed the deepest mean null by up to 1.53%.
Use absolute field errors near a null and check convergence again for a
different pupil, mask, spectral band or region of interest.

## Architecture and conventions

Use AOS.Optics for field products, pupil geometry, coherent operators, optical
statistics, physical sensitivity and acquisition. The existing scalar plan
and field interfaces suffice to propagate Jones components and fiber inputs.
No new package, dependency cycle or scalar vector-storage cost. Keep Proper
as the physical prescription executor and use the AOS extension boundary.
Preserve AOC prepare/process/process! for independent mathematics. Applications
own iterations and disturbance schedules. FGA/RTC owns bounded execution and
adoption, instruments own measured maps, calibrations and commissioning rules.
Check metadata, backing device, aliasing, exposure normalization, mode ordering
and signs at boundaries. Give preparation, replaceable workspace and products
distinct owners. Never silently transfer device results.

## Capability matrix and acceptance gates

Statuses start at design. Each row separates the baseline from intended
deliverables. Update the evidence ledger with implementation, numerical tests,
backend coverage, prescription qualification, independent review and blockers.
For well scaled small deterministic transforms use normwise Float64 2e-12
and Float32 3e-5 relative to incident norm or response norm. At a null use
absolute errors in units of incident amplitude or clear peak. Direct sums use
independent coordinate formulas. Check deliberately wrong signs, shifts,
weights and invalid metadata. Numerical equality says nothing about flight data.

### M1 — AOS field sensitivities, then Proper (baseline partial)

Extend LiFT's phase derivative idea to complex output at an explicit incident
plane, including an intermediate plane by splitting a train. Propagate A and
each directional input through the same complex-linear suffix F. The OPD,
phase, fractional-amplitude and additive field tangents are i2πAm/λ, iAm,
Am and m. A normal reflecting surface contributes twice its displacement,
and a calibrated OPD basis must not be doubled. Keep column order, units and
normalization explicit. J = 2 Re(conj(E₀) G). Offer directional actions before
dense allocation and wavelength-specific evaluation. Compare with direct sums,
[HCIPy](https://github.com/ehpor/hcipy/blob/69ec95b/hcipy/optics/linearization.py),
symmetric push–pull and held-out nonlinear fields and intensities. Halving
small perturbations should divide central difference and first-order Taylor
residuals by about four (3.7–4.3 away from roundoff). At a perfect null check
vanishing J and nonzero quadratic leakage. Check changing wavelength and signs.
[Roman control](https://arxiv.org/abs/2507.23738).

### M2 — AOS metrics (existing SPIDERS-specific reductions)

Use cell powers on a shared angular grid, specified λ₀/D and calibrated
weights. Raw contrast is local stellar power divided by the declared clear
peak. Aperture throughput divides off-axis encircled power by declared incident
power. Expose area-weighted mean and total, aperture geometry and missing
domain explicitly. Sum incoherent bands before taking ratios. Use the existing
pupil Strehl. Bracket declared threshold crossings and flag undefined results.
Check exact synthetic pixels, independently integrated annuli, off-axis HCIPy,
empty/zero/incompatible cases and SPIDERS limits (0.2% rings, 0.1% throughput
and peak). No detection limit inferred. [Guyon et al.](https://arxiv.org/abs/astro-ph/0608506)
and [JPL](https://exoplanets.nasa.gov/exep/files/exep/krist_TDEM_milestone1_report_revised.pdf).

### M3 — AOS sampled Fourier relay (square native FFT exists)

Preserve native FFT. For rectangular arbitrary uniform angular samples use
K(u,x)=√(Δx Δu/λ) exp(−2πixu/λ) per axis with cell amplitudes. Keep the
phase origin, offsets, orientation and adjoint explicit. A cropped adjoint
is generally not an inverse. Compare with independent sums, HCIPy, weighted
inner products and full-grid Parseval, odd/even padding and quadrature
refinement. Evaluate [Bluestein](https://doi.org/10.1109/TAU.1970.1162132)
for large zooms. No automatic selection without comparable CPU/GPU crossover
measurements. [Soummer et al.](https://arxiv.org/abs/0711.0368).

### M4 — AOS coronagraphs (partial physical prescriptions, depends on M3 for zoom)

Rank-one ideal rejection U−b(bᴴU)/(bᴴb), sampled complex transmission,
shaped pupil, APP, Lyot, APLC, signed vortex and four-quadrant phase masks.
For a compact mask use L[U+Fᴴ(M−1)FU] with the apodized input U. Check
singular-mask convergence with separate spatial refinements. Test clear and
blocked limits, obstruction, segmentation, tilt, finite incoherent disk,
shear, chromatic and parity controls. Compare complex leakage and throughput
with HCIPy, radial curves with SPIDERS and matched Roman prescriptions only.
Separate physical and numerical leakage. [APLC](https://arxiv.org/abs/astro-ph/0412221),
[FQPM](https://doi.org/10.1086/317707), [vortex](https://academic.oup.com/mnras/article/384/2/515/1024161).

### M5 — AOC estimation and correction, AOS probes (new, M1–4)

For realized fields p± use ΔI−Δ|p|² = 2 Re(conj(E)(p+−p−)). Fit
noise-weighted rank-two observations with explicit weak-probe rejection,
constant incoherent background and saturation. Use resolved spectral rows,
not unobservable free fields from an unresolved band. For real bounded
commands minimize ‖√W(E+GΔ)‖²+β‖LΔ‖² on one or two mirrors. Verify ridge
scaling β=(rcond σmax)² against HCIPy's truth-field tutorial, bound optimality,
applied signs, weak and noisy controls, nonlinear improvement, throughput,
stroke RMS/max, saturation and mismatch. [Pair probing](https://doi.org/10.1117/12.895117),
[two mirrors](https://doi.org/10.1364/AO.48.006296).

### M6 — AOC statistical budgets (partial covariance support, M1–2)

Linearized mean |E₀+Gμ|² + diag(GCGᴴ). Weighted M=Re(GᴴWG) is PSD.
The order-two optical correction adds Re(conj(E₀) H:(C+μμᵀ)), which
can be indefinite. Higher orders need higher moments. Check correlated and
diagonal covariances, basis congruence, allocated tolerance and segment piston,
tip and tilt. Compare HCIPy and seeded nonlinear ensembles within five sample
standard errors plus 1% systematic at ≤0.03 rad RMS, then sweep beyond.
[PASTIS](https://doi.org/10.1117/1.JATIS.4.3.035002),
[tolerancing](https://doi.org/10.1117/1.JATIS.7.1.015004).

### M7 — AOS Jones optics (new, scalar stages reused)

C=⟨EEᴴ⟩, S₃=−2 Im Cxy. Propagate incoherent states separately. Check
retardance signs and basis rotation, Malus, flux and HCIPy Jones fields
(3e-13 Float64, 8e-6 Float32). Verify vector vortex/vAPP helicity, conversion
sin²(δ/2) and chromatic leakage against absolute null controls.
[Jones](https://doi.org/10.1364/JOSA.31.000488), [vortex](https://arxiv.org/abs/0912.0311),
[vAPP](https://arxiv.org/abs/2104.11211).

### M8 — AOS fiber overlaps (new, M7 for polarization)

Use a=MᴴWE and passive transfer Ta. Distinguish independent array overlaps
from joint power. Check Gaussian mismatch and displacement against
2w₁w₂ exp(−d²/(w₁²+w₂²))/(w₁²+w₂²) within 1e-8 and 2e-5 on a resolved
grid. Verify LP Bessel matching, cutoff, degenerate subspaces, orthogonality,
lantern power, phase, AO residuals, vortex nulls and HCIPy. [Gloge](https://doi.org/10.1364/AO.10.002252),
[coupling](https://doi.org/10.1364/AO.27.002334), [lantern](https://arxiv.org/abs/1503.02837),
[VFN](https://arxiv.org/abs/1809.06483).

### M9 — Application qualification (existing replays, depends on M1–8)

Run scalar residual, probed two-mirror, Monte Carlo, vector and coupling
experiments through public methods. Reset and repeat, change commands, vary
wavelength, compare detector products and exercise supported RTC boundaries.
Use pinned SPIDERS, CAL2, GPI2 and Roman harnesses. Preserve existing gates,
including capture and warmed allocation checks. CAL2 masks are idealized and
the GPI2 optical relay ends before its masks. Never infer a measured end-to-end
coronagraph from those inputs. Publish a comparative evidence table locally.

## Decisions and evidence

- Bind Proper only for the tested planar convention. The independent
  prescription harness covers evolving surfaces separately.
- Keep MFT selection explicit. Bound dense memory by reporting
  pixels × modes × sizeof(complex sample) per channel and stream when needed.
- Each numerical change requires a separate technical reading and adjudication.
  Keep verification logs out of the package. Preserve seeds, commands,
  limitations and quantitative observations below.

### Reproduction and first field checks

The focused baseline passed 528/528 with test/runtests_head.jl and all five
algorithm-graphs fixtures in test/test_selection.jl, calling
test_optical_train_graph(Backends.CPUBackend()) and test_physical_replay(Array).
Two incomplete exploratory include lists omitted shared oracle/allocation
helpers. Both were corrected in the invocation without changing the baseline.
M3/M1 CPU passed 40 matrix-Fourier, 120 independent response, 7 nonlinear,
null and DM and 12 Proper checks. Reproduce with the high-contrast selector
and test/proper/field_response.jl. HCIPy reference generated at 650/820 nm
with scripts/field_response_reference.py. CUDA passed 172/172 field and Proper
checks. Proper support here is fixed-pitch planar propagation. No implicit
spherical phase conversion. No automatic Fourier crossover policy.

AMDGPU gfx1030 passed the same 172 field checks as CUDA. On either
accelerator load test/high_contrast.jl and test/proper/field_response.jl,
then call test_sampled_fourier, test_field_response and test_proper_response
with CuArray or ROCArray and scalar indexing disabled. M2 CPU passed 20
synthetic geometry, band, bounds and invalid-data checks plus four HCIPy
photometry checks. These reductions are explicitly offline host analysis.

M4 integrated from science/coronagraphs b94b639f. Its initial CPU selector passed 135
checks (local operators, independent HCIPy complex samples, finite source
and multiscale convergence). M5 acquisition reproduced 2/8 failures when
a live baseline was modified by the apply callback. A private baseline copy
made all eight checks pass, including restoration after failed exposure.

M9 predeclared comparison for the two-DM case. Use the AOC reference generated
by HCIPy at 650 nm and D=1.6 mm with z=D²/(16λ), inside the transfer-function
sampling limit for n=12. A 0.003 nm normal-incidence poke gives phase
5.8e-5 rad, so allow 2e-9 relative error for second-order finite differences
against analytic tangents. Use 2e-12 absolute normalized complex-field tolerance
at fixed commands and 2e-11 absolute contrast tolerance through four feedback
iterations, allowing a 1e-7 nm command difference from the analytic model.
Require a factor 1e4 nonlinear reduction in the monochromatic estimated-field
experiment, and at least 10× in three resolved wavelengths. Require the
two-mirror improvement to exceed the one-mirror case. Disallow saturated
solutions in the nominal case. These are numerical demonstration thresholds.

## Integrated qualification, 2026-12-12

The initial plan was recorded at AOS `e9f7b44d`. The integrated runtime and
tests are at `f057ee01`. The public AOC development revision is
`3d1d1b8c08b13d2426106d85e956bb3b4adcb29c`. AOC source and tests match
the fully tested `821c19b`. The final AOC commit split two API sections
between existing manual pages. Proper, the instrument repositories, graph
packages and plots remain unchanged. See the [application examples](examples/integrations/high_contrast/README.md)
and [hardware guide](docs/backend-validation-guide.md#high-contrast-optics).

### Capability comparison

| ID | Julia capability and demonstrated agreement | Boundary and further work |
|---|---|---|
| M1 | AOS field and intensity derivatives for five perturbation conventions, registered DM modes, two wavelengths and intermediate planes. Exact tangents match HCIPy complex fields, direct sums and measured central differences. Halving perturbations reduces Taylor residuals by about four. Dark-bin tests retain quadratic leakage. | Linear field suffix per channel with shared scratch, directional or streamed column evaluation. Proper support covers planar, fixed-pitch envelope propagation. No automatic differentiation across changing reference surfaces. LiFT retains its detector-specific derivative. |
| M2 | Host photometry on registered angular images. HCIPy tilted crop, independent SPIDERS annuli, synthetic apertures, fractional pixels, threshold intervals, spectral sums and invalid data. Existing Strehl retained. | Core and encircled power use the specified center, weights and crop. No missing flux reconstruction or detection significance. |
| M3 | Rectangular MFT, offsets and adjoint. Complex sums, dual-grid power and round trips, cell-weighted adjoint and padding origin tests. Unit-square midpoint error decreases by factors 3.95–4.05 on refinement. Deliberate half-cell error fails the field test. | Choose MFT explicitly. HCIPy also offers zoom transforms. A Bluestein implementation would require chirp coefficients, convolution padding and additional FFT storage. No tested workload requires it. No automatic cost policy. |
| M4 | Sampled, shaped-pupil, phase plate, ideal projection, Lyot/APLC, signed vortex, quadrant and multiscale masks. HCIPy fields and throughput, obscuration, segmentation, shear, chromatic and incoherent finite-source tests. | AOS describes components and sampled relays. Proper owns detailed prescriptions. Sampling truncation and subcell assumptions limit depth. |
| M5 | Applied probe settings, rank, noise and observability diagnostics, regularized bounded EFC and nonlinear one- and two-mirror control with the matched HCIPy sequence. | Host estimator and solver. Application owns iteration, exposure, clipping and settling. Two selected samples in a periodic pupil. |
| M6 | Biased and correlated moments, optional field covariance, PASTIS, supplied Hessians, basis changes and tolerance allocation. Matched HCIPy response, direct NumPy sums, AOS nonlinear ensembles and projected AO residuals. | Aligned real coefficients on CPU. Revalidate for a new pupil, weighting, spectrum or disturbance range. |
| M7 | Jones fields and spatial maps, Stokes and coherency, incoherent mixtures, polarizers, retarders, vAPP and vector vortex. HCIPy complex samples, helicity signs and leakage tests. | Paraxial transverse fields. No general depolarizing medium or measured polarimetric calibration. Scalar fields retain scalar storage. |
| M8 | Complex Gaussian and sampled overlaps, weak-guidance LP modes, arrays, passive lanterns, vortex fiber nulling. Analytic overlaps, cutoff and orthogonality, HCIPy and AO comparisons. | LP tests span V = 1.5–6. Supplied transfer matrices describe lanterns. No vector eigenproblem or taper design. Independent overlapping ports need a splitter before summing powers. |
| M9 | Scalar and vector coronagraphs, fiber injection, noisy control, projected residual moments and nonlinear ensemble. CPU/CUDA SPIDERS, CAL2 and GPI2 software replays. Separate Julia and Python PROPER parity. | No bench, on-sky, flight, live service or hard deadline qualification. |

### Scientific results

[Scalar vortex](examples/integrations/vortex_floor.jl). Increasing the pupil
grid and outer focal extent together from 48 to 96 to 128 changes clear
2–6 λ/D mean contrast from 3.07635e-5 to 2.28943e-7 to 9.65994e-8.
With a 0.15 m radius obstruction in the 1 m aperture the corresponding
values are 7.64534e-4, 4.27560e-4 and 4.24045e-4. The changing clear
floor illustrates discretization error. Persistent excess leakage in the
obscured aperture is physical within this model. The regression tests
also vary mask quadrature separately.

[Two-mirror control](examples/integrations/high_contrast/dark_hole.jl)
passed 26 checks. Contrast excludes background. Throughput is the relative
companion peak. Strokes are sampled surface motion over both faces.
All bounded runs had zero candidate and realized modal saturations.
Each case used four updates. The 2 nm bounds apply to modal coefficients.

| Case | Initial | Final | Peak throughput | RMS nm | Max nm |
|---|---:|---:|---:|---:|---:|
| 650 nm true field | 5.92472e-5 | 1.54757e-11 | 0.999767 | 0.59228 | 0.90238 |
| One DM, probes | 5.92472e-5 | 2.00000e-5 | 1.000000 | 0.32389 | 0.64760 |
| Two DMs, probes | 5.92472e-5 | 1.54926e-11 | 0.999767 | 0.59228 | 0.90238 |
| With CCD shot and read noise | 5.92472e-5 | 3.20617e-9 | 0.999764 | 0.59375 | 0.90260 |
| True field, assumed separation 15% high | 5.92472e-5 | 4.06103e-10 | 0.999769 | 0.59095 | 0.90101 |
| 620, 650, 680 nm at ±2λ/D | 5.94149e-5 | 1.88152e-8 | 0.999767 | 0.59229 | 0.90263 |
| Same bands at fixed ±2λ₀/D | 5.84460e-5 | 1.83603e-8 | 0.996391 | 0.59243 | 0.90306 |

[Contrast budget](examples/integrations/high_contrast/contrast_budget.jl).
The HCIPy field response and PASTIS matrix match to 2e-12 relative norm.
The independent-coordinate 10⁻⁶ budget gives OPD standard deviations of
0.293786, 0.494530 and 0.655875 nm for each segment's piston and edge
slopes. A separate 128-frame AO residual projection, including bias and
cross-covariance and scaled to 0.003 rad RMS, predicts 3.69655e-7 versus
3.69728e-7 nonlinear mean. Reset reproduces the time series exactly.
This finite population carries no independent-frame standard error.

| RMS rad at 625 nm | Prediction | AOS nonlinear mean | Standard error | Within 5 SE + 1% |
|---:|---:|---:|---:|---|
| 0.01 | 3.60205e-6 | 3.59516e-6 | 1.43013e-8 | yes |
| 0.03 | 3.24184e-5 | 3.23458e-5 | 1.28656e-7 | yes |
| 0.10 | 3.60205e-4 | 3.57923e-4 | 1.42158e-6 | yes |
| 0.30 | 3.24184e-3 | 3.10465e-3 | 1.21646e-5 | no |
| 0.60 | 1.29674e-2 | 1.09977e-2 | 4.12082e-5 | no |

The independent NumPy mean at 0.03 rad was 3.23482e-5. All five nonlinear
AOS ensembles agree with the direct sums within five combined standard
errors. Each uses 32,768 draws. The tested amplitudes bracket a breakdown
of the linearized prediction for these inputs. AOC's reconstruction guide
derives the Hessian term at a nonzero reference and the higher moments
needed to square a quadratic field.

[Vector, scalar and fiber replay](examples/integrations/vector_vortex_and_fiber.jl)
uses six frames of a seeded two-layer screen at 1 ms intervals with a
changing signed OPD ramp. With the spatial rejection model, mean 3–5 λ/D
scalar Lyot contrast changed from 0.00550754 to 9.90326e-5. Gaussian
coupling changed from 0.00859–0.01315 to 0.78158–0.79908. Both histories
repeat exactly on reset. Charge-1 and charge-2 vortex fiber powers are
below 1e-28 on axis under matched symmetry. Off-axis samples at 1 and
1.4 λ/D give 0.18304 and 0.10055. Vector vortex same-helicity leakage at
600, 700 and 830 nm is 0.0669873, 3.43e-33 and 0.0593185. Converted
700 nm residual falls from about 4.745e-4 to 1.21187e-4 on doubling the
pupil grid from 40 to 80. Weighted post-stop residual power is 0.0283448.

### Instrument and operational qualification

Pinned instrument source `2424a667` was read from a detached worktree.
The CPU/CUDA software tests used PipeWireAORTC 0.7.45 on a separate
`JULIA_LOAD_PATH` entry behind the AOS/CUDA/Proper test environment.
This exercises its instrument loader and external-pupil exchange. The
package resolver cannot select the current AOS/AOC pair with that RTC
release's weak dependency bounds. No compatibility override was published.
Live RTC transport, service deployment and instrument measurements remain
outside the evidence. FGA and JuliaFilterGraph retain operational state
and adoption policy.

- `test/spiders_external_pupil.jl cuda SIM_ROOT coronagraph` ran with
  `-O1` for host compilation, a single thread and scalar indexing disabled.
  Four captured nodes, 20 prefix operations, zero host and device bytes
  over the 2,000-step allocation test. Maximum detector image and flux
  errors were 3.419e-6 and 2.688e-6. Both SCC states passed the established
  curve gates. Worst relative annular error was 9.665e-4 and worst
  crop-throughput error 2.660e-4. The curve harness now retains the
  actual diameter from the clear reference prescription. Node count
  alone does not establish a kernel launch count.
- `test/instrument_replay.jl SIM_ROOT cal2 gpi2 gpi2-optical` passed
  33, 58 and 67 checks. CAL2's three cases include 0 and 400 nm probes.
  GPI2's three-layer replay included detector conversion, commands, reset
  and a science relay. ADC differences were at most one code. Science
  image and flux errors stayed below 2.91e-6 and 1.59e-6. Each selected
  warmed graph step passed both host and device allocation checks.
  CAL2 masks are idealized. The GPI2 science relay stops before its masks.
- Proper.jl at `7f95d51` and Python PROPER 3.3.4, models `a68306f9`,
  compared three 128² ComplexF64 planes per case on CPU. Use
  `bench/python/wfirst_phaseb_external.py` and
  `bench/julia/wfirst_phaseb/run_case.jl` with `--case CASE --samples 0 --parity-only`
  then `bench/python/compare_wfirst_phaseb_outputs.py --cases compact_spc_wide,full_hlc`.
  Set `WFIRST_PHASEB_DATA_ROOT` to the same mapped Roman preflight 2.0.2
  data, archive SHA-256 `0028dff5d0274e8a91b95f4c1b0805d2504f94b735d647074bbd253d171ca334`.
  NumPy 2.4.2, SciPy 1.17.1 and Astropy 7.2.0 in the separate parity
  environment. Compact SPC wide at 783.75/825/866.25 nm gave relative
  complex L₂ 1.124e-15 and maximum absolute difference 1.354e-17.
  Its zero pitch return supplies no sampling evidence. Full HLC at
  546.25/575/603.75 nm gave 2.579e-15 and 1.266e-18 with identical
  approximately 3.361 µm pitches. The harness limits are 1e-10 relative,
  1e-12 absolute and 1e-15 sampling error. Matched nominal data including
  substitutions validate implementation agreement. No timing comparison
  with Python or sensitivity of the complete Roman prescription was made.

### Tests and independent review

Julia 1.13.5 under Linux x86-64 with `--startup-file=no --threads=1` and
`--compiled-modules=existing`. FFTW.jl 1.10.0, FFTW 3.3.12, CUDA.jl and
cuBLAS.jl 6.6.0, AMDGPU.jl 2.9.2, KernelAbstractions 0.10.9 on CPU/CUDA and
0.10.1 on AMDGPU. The new CPU selectors plus core-optics passed 1,516
checks including the API gate. The separate KA CPU inventory passed 1,322.
The high-contrast backend driver passed 384 CPU, 404 CUDA and 388 AMDGPU
checks, including overlapping reference fixtures and the Proper extension.
One ordinal per accelerator family was exercised. Cross-backend rejection
was tested. Multiple ordinals in one family were reviewed in source only.
AOC passed 4,036 package checks including 163 focal-control and statistical
tests, plus its Documenter 1.20 build. These are targeted AOS checks and
the full AOC suite, with no hosted workflow.

| Finding | Evidence and disposition |
|---|---|
| R1, reference ownership and registration | Two products could share reference storage. A DM could be accepted on the wrong grid. Reproduced, fixed and tested independent storage, metric registration, shape and orientation. Gaussian columns stream without dense actuator materialization. |
| R2, masks | A clear exterior could hide a truncated disk. Offset singularities and rotated quadrant boundaries lost their zero sample. Four scalar regression failures then eight passes. The same displaced-center test in vector optics and VFN first gave power 1 and amplitude 0.2 instead of zero. Shared coordinate bounds now pass both center and nearby-offset controls. |
| R3, acquisition | Live baseline aliasing failed twice. Snapshot requests and return both initial and restored realized commands. The new slew and detector failure checks pass. Probed single-mirror control now drives only the active basis. |
| R4, AOC | Fixed or saturated high-gain axes could hide a nonzero free gradient. AOC now checks feasible projected optimality. Zero or tiny weights could cause premature Float32 overflow. Regression cases and independent comparisons pass at `821c19b`. |
| R5, numerics and ownership | Reject overflowed coherency, enforce exact optical devices, check Proper scratch before planning, distinguish point-valued fiber modes from cell amplitudes. Preserve the caller's stream on the actual coefficient device. |
| R6, prepared products | Before the input alias guard, the CUDA square MFT accepted its own scratch as input, corrupting the subsequent inverse comparison. Reject overlapping scratch. Dense CUDA uses typed BLAS, stepped matrices retain ordinary array dispatch. Both precisions pass round trips, stepped-row sentinels and allocation tests. Review confirmed the final dense restriction and scalar ownership. |

### Pre-merge numerical review

Reviewed clean worktrees `/tmp/aos-hci-20261212/{aoc,aos}` on
`science/focal-control` at `3d1d1b8` and `science/high-contrast` at
`22a96f76`. Both branches started at their respective current main tips
`5759cc9` and `d405e0ed`. The new tests reproduced all five findings.

| Finding | Evidence and disposition |
|---|---|
| R7, modal covariance | With C = D R D and G = D⁻¹ the field covariance must equal R. For D = diag(1, 10⁻⁴, 1) the middle Float32 variance was 12.25 instead of 1. Factoring in correlation units limited the maximum unit-variance error across scales 10⁻³ through 10⁻⁹ to 2.39 × 10⁻⁷ in Float32 and 1.56 × 10⁻¹⁵ in Float64. Reject impossible correlations and negative variances. |
| R8, EFC convergence | A rounded Float32 command left half the correctable intensity while reporting convergence. The solver now tests command errors projected into retained singular modes and accounts for higher-precision baselines. Both precisions used zero warmed host bytes in the two-command reproducer with caller-owned scratch. |
| R9, actuator bounds | An upper limit of 0.1 admitted 0.10000000149011612. Round inward and verify against the original endpoints. Include reversed, empty and rational intervals. |
| R10, polarization | Cancellation in (I ± Q)/2 rejected pure states and could overestimate weak power by 50%. Recover the coherent contribution from U and V within the rounding uncertainty. Over 1,001 amplitude ratios from 10⁻¹⁰ to 1, three phases and both axes, maximum relative weak-power errors were 1.19 × 10⁻⁷ and 2.22 × 10⁻¹⁶ respectively for Float32 and Float64. |
| R11, plan ownership | Aliasing EFC result storage to a prepared weight changed a subsequent command from 0.5 to 0.25. Reject overlaps with plan and solver arrays before writing results or scratch. |

The fixes at public AOC `16ea727` passed 4,077 package checks and the
documentation build on Julia 1.13.5. AOS passed 1,566 checks across
`core-optics`, `coronagraphy`, `vector-optics` and `high-contrast`.
The separate `test/high_contrast_backend.jl` runs passed 434 CPU, 454 CUDA
and 438 AMDGPU checks, including shared fixtures. The first sandboxed
CPU run failed to link four Proper OpenCL tests. The same command passed
outside the sandbox. Both cross-package science examples passed all 42
checks. EFC and field statistics run on CPU. The accelerator suites cover
optical propagation and polarization, including the CUDA allocation checks.

### Performance and storage

[Benchmark](benchmarks/benchmark_high_contrast.jl) on a Ryzen 7 6800H,
GeForce RTX 3080 (driver 620.70.06) and Radeon gfx1030. Separate processes on an idle Julia
host, one thread, ComplexF32, dual angular pitch. Preparation median over
five repeats after initial setup. Warm execution median over 101 synchronous
calls after ten warmups. Host allocations cover a separate 100 calls.
The first 64² driver invocation measured Julia compilation of 2.166 s CPU,
11.158 s CUDA and 10.450 s AMDGPU excluding package loading. Native library
initialization and JIT are outside the warmed statistic. Every cropped
field agrees with the retained FFT cells within 3e-5 of incident field norm.

| Device | Pupil side | Full FFT µs | 16² MFT µs | Half-side MFT µs | Full MFT µs |
|---|---:|---:|---:|---:|---:|
| CPU | 64 | 12.56 | 9.17 | 18.71 | 44.56 |
| CPU | 128 | 69.79 | 29.70 | 120.59 | 303.47 |
| CPU | 256 | 1504.73 | 102.74 | 860.62 | 2251.53 |
| CPU | 512 | 11220.62 | 395.38 | 6846.73 | 18089.32 |
| CUDA | 64 | 16.08 | 27.85 | 25.24 | 25.13 |
| CUDA | 128 | 17.67 | 33.76 | 35.23 | 30.50 |
| CUDA | 256 | 17.81 | 32.35 | 32.09 | 41.55 |
| CUDA | 512 | 29.86 | 34.68 | 86.17 | 147.98 |
| AMDGPU | 64 | 24.84 | 23.53 | 23.42 | 24.14 |
| AMDGPU | 128 | 27.86 | 42.89 | 43.17 | 64.77 |
| AMDGPU | 256 | 57.90 | 66.38 | 138.63 | 329.72 |
| AMDGPU | 512 | 307.94 | 124.33 | 867.86 | 2068.59 |

For 512², preparation in ms in FFT, crop, full MFT order was
0.803/0.266/10.754 CPU, 0.361/0.239/10.263 CUDA and
1.203/0.297/12.640 AMDGPU. CUDA crop p95 was 35.08 µs. AMDGPU full MFT
had a long 13.72 ms p95 and remains a portability target. The small CPU
crop wins throughout. At 512² the measured CPU break-even lies between
256 and 512 retained samples per axis and AMDGPU between 16 and 256.
CUDA had no measured crossover on these native pitches. The MFT still
provides angular offsets and pitches outside the native FFT contract.

Original warmed CUDA MFT cost 1,680 host bytes per call. Ordinary complex
BLAS also allocated 16 device bytes per multiply in isolation. Retaining
the scalars removed the transient device storage. Profiling identified
repeated context selection and library property queries in the remaining
624 host bytes. Dense typed submission with active-context reuse reduced
forward, adjoint and fiber projection to zero measured host and device
bytes for both CUDA precisions. CUDA 512→16 improved from 48.03 to 34.68 µs,
512→512 from 160.06 to 147.98 µs. CPU used zero measured host bytes.
AMDGPU MFT used 64 host bytes, down from 80. Native AMDGPU FFT used 128.
These setup-independent figures concern individual projections. No new
whole-train capture or latency guarantee is inferred.

MFT coefficients, scratch and output require (3nm + m²) complex elements
for square input side n and output side m. At n = 512 this gives 198,656
bytes for m = 16 or 8 MiB for m = 512 in ComplexF32, excluding the input
and vendor workspace. Dense G costs pixels × modes × complex sample bytes
per band. For 512² × 4096 at ComplexF64 this is 16 GiB per wavelength.
A dense real modal covariance then costs 128 MiB. A full 512² complex
field covariance would cost 1 TiB. Prefer selected output regions, one
wavelength at a time, marginal variances and directional propagation.
The actual segment example caps each response at 27,648 bytes before
allocation, then retains 12 × 12 complex control coefficients across
the two bands. AOC checks dimensions and leaves full covariance opt-in.
