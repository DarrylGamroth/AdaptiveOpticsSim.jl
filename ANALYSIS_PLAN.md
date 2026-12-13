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

## Open decisions and evidence

- Resolve applicable Proper reference-surface conversions and availability
  of instrument inputs by reproducing existing fixtures first.
- Measure MFT costs before any cost model. Bound dense memory by reporting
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

M4 integrated from science/coronagraphs b94b639f. Its CPU selector passed 135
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
