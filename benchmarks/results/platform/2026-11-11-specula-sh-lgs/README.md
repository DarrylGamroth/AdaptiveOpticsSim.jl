# Matched Shack–Hartmann laser guide star comparison

AOS and SPECULA agree on narrow-spot geometry when the focus, launcher,
lenslet centers and received photon weights are matched. Their detector
pixel integration and flux normalization give different detector frames.
In the short-period wide case, both models show finite-grid effects,
with different treatment of light outside the FFT period.

## Physical prescription

The [fixture](cases.toml) uses an 8 m square illuminated pupil, 4 × 4
lenslets, 589 nm, and 32 × 32 detector pixels per lenslet at 0.03037249
arcsec/pixel. The input is flat OPD with 1 photon/s/m² irradiance. Every
lenslet is active. Frame comparisons use the known Julia x-first to
NumPy row-first storage conversion. No fitted shift or gain was applied.

Both kernels reference the photon-return-weighted harmonic altitude.
The focus is 90.000 km for the single layer, 93.699 km for the narrow
multilayer profile, and 97.614 km for the wide profile. Zenith pointing
and zero mechanical rotation give a SPECULA launcher of `(-y, x, 0)`
for AOS input `(x, y)` in metres. SPECULA’s stored spectrum uses the
opposite phase sign for displacement and places the response at a
half-period offset. Its native detector integration accounts for the
half-period offset. The reconstructed kernels share the AOS displacement
sign with this mapping.

SPECULA input intensities are multiplied by (h/h_focus)² to compensate its
inverse-square weighting and match received photons. SPECULA retains
its range-dependent angular Gaussian widths, proportional to h_focus/h.
AOS uses the declared angular width for every layer. AOS’s optional
peak-relative cutoff was set to zero. SPECULA’s pupil oversampling margin
was set to 1 so both engines realize the same 1.944 arcsec FFT period.
The wide control increases pupil sampling from 128 to 512 per axis and
the FFT period to 7.775 arcsec at the same detector and FFT pixel scale.
This control changes both pupil sampling and period.
[SPECULA kernel implementation](https://github.com/ArcetriAdaptiveOptics/SPECULA/blob/de72af70aa93b15dd5f8aa6af837c172964bc509/specula/data_objects/convolution_kernel.py)

## Measured results

Errors are maxima across the 16 lenslets. Width is the RMS about each
spot centroid along each detector axis. Frame L2 uses complete mosaics
and SPECULA’s physical flux before its native post-trigger normalization.
The conversion from SPECULA’s integrated FFT units uses Parseval and the
known pupil pitch and angular period. The native output is also retained.

| Case | Kernel centroid difference (arcsec) | Kernel RMS width difference (arcsec) | Detector centroid difference (arcsec) | Detector RMS width difference (arcsec) | AOS / SPECULA physical flux (photons/s) | Detector frame relative L2 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| No elongation | — | — | 2.1 × 10⁻¹⁷ | 6.72 × 10⁻⁴ | 62.734 / 62.734 | 11.44% |
| Single layer | 8.18 × 10⁻⁹ | 1.72 × 10⁻⁹ | 9.0 × 10⁻¹⁸ | 4.90 × 10⁻⁴ | 62.716 / 62.715 | 1.67% |
| Narrow multilayer | 6.95 × 10⁻⁹ | 1.22 × 10⁻⁵ | 1.35 × 10⁻⁴ | 4.62 × 10⁻⁴ | 62.569 / 62.565 | 1.88% |
| Wide, short period | 0.0615 | 0.0408 | 0.00705 | 0.00393 | 46.192 / 45.457 | 3.95% |
| Wide, large period | 2.57 × 10⁻¹⁵ | 2.55 × 10⁻⁴ | 0.00707 | 0.00398 | 44.705 / 45.104 | 3.40% |

The single and narrow multilayer kernel widths agree with each model’s
analytic unclipped widths to 1.8 × 10⁻⁹ arcsec. The recovered kernel sums
agree with unit flux to Float64 roundoff. The unbroadened square-pupil
frame agrees with independent midpoint diffraction in AOS to 4.2 × 10⁻¹⁵
relative L2 and with independent detector integration in SPECULA to
6.1 × 10⁻⁶ using 128-point midpoint quadrature per axis per detector pixel.
Thus the unbroadened frame mismatch is expected from the two pixel
models. In this fixture AOS integrates piecewise-constant FFT cells,
while SPECULA integrates the band-limited periodic intensity.
[SPECULA detector integration](https://github.com/ArcetriAdaptiveOptics/SPECULA/blob/de72af70aa93b15dd5f8aa6af837c172964bc509/specula/lib/pixel_integration.py)

In the short-period wide case, the largest layer offset is 0.894 arcsec
along one axis and the half-period is 0.972 arcsec. The worst AOS lenslet
has about 10.1% of its continuous kernel outside the period before
normalization. AOS truncates and renormalizes the sampled kernel before
circular convolution. SPECULA periodizes the Gaussian, including its
out-of-period tails. The independently sampled truncated and periodic
Gaussian mixtures reproduce the respective measured wide kernels to
better than 3.5 × 10⁻¹⁵ relative L2. With the larger period, the kernel
centroids return to zero within roundoff and the residual RMS width
difference matches the range-dependent angular widths. The detector
frame still reflects differences in angular width and pixel integration.
Moving from the short to the large period changed the physical detector
frame by 4.71% in AOS and 0.82% in SPECULA.

SPECULA’s native post-trigger flux is 64 photons/s in every case because
it rescales the detector mosaic to the illuminated input flux. In the
wide large-period case, the physical detector crop contains 44.705
photons/s in AOS and 45.104 photons/s in SPECULA before that rescale.
CPU and CUDA agreed within 3.6 × 10⁻¹⁶ relative L2 for all detector frames
in each implementation. These measurements cover Float64 optical
photon-rate formation before stochastic detector response.
[SPECULA SH processing object](https://github.com/ArcetriAdaptiveOptics/SPECULA/blob/de72af70aa93b15dd5f8aa6af837c172964bc509/specula/processing_objects/sh.py)

## Architecture

| Concern | AOS | SPECULA |
| --- | --- | --- |
| Repository boundaries | Domain modules for optics, atmosphere, detectors, WFS, calibration and tomography. Reusable inverses and operational estimation/control integrate through companion Julia packages. | AO data and processing objects under `specula`, generic scheduling and transport in the bundled `iteras` framework, with instrument configurations and tutorials in the same repository. |
| Numerical ownership | Multiple dispatch and concrete prepared owners separate configuration, coefficients, evolving state, scratch, and caller-visible products. The SH optical rate is directly callable. | Data objects own values and timestamps. Processing objects expose connections and implement setup, preparation, trigger and post-trigger. SH output flux policy lives in the post-trigger stage. |
| Runtime and backends | Native fixed complete-frame graphs bind an exact device and allow one in-flight frame. Backend extensions cover CUDA and AMDGPU within qualified surfaces. External runtime owns RTC transport and pacing. | Iteras composes time-driven simulations from parameter files. NumPy/CuPy is selected per object. Iteras provides CUDA graph execution, placement and MPI for distributed simulation. |

AOS’s strongest architectural advantage for verification is the explicit
boundary between optical photon rate, detector acquisition, and operational
estimation. SPECULA’s strongest project-level advantage is the complete
simulation workflow bundled with realistic configurations, scheduling,
placement and data products. AOS users composing an entire loop cross
more package and configuration boundaries. SPECULA users comparing
scientific products must check where a processing object applies its
normalization. This experiment exposed that distinction directly in SH.
[AOS maintainer architecture](../../../../docs/maintainer-architecture.md)
· [SPECULA iteras architecture](https://github.com/ArcetriAdaptiveOptics/SPECULA/blob/de72af70aa93b15dd5f8aa6af837c172964bc509/docs/iteras.rst)

## Reproduction

AOS base `23f96556623f29221160dc22aea856d8119d49ff` with the corrected
working-tree LGS code, SPECULA `de72af70aa93b15dd5f8aa6af837c172964bc509`,
Julia 1.13.3, Python 3.13.5, NumPy 2.2.4, SciPy 1.18.1, CuPy 14.2.0 and
an RTX 3080. The exact AOS source patch and raw arrays are in the local
`../aos-specula-sh-lgs-evidence` directory beside the AOS checkout.
The Julia and Python environments were reused from the Copper campaign.

```sh
case_dir=benchmarks/results/platform/2026-11-11-specula-sh-lgs
out=../aos-specula-sh-lgs-evidence
env_dir=../aos-specula-copper-2026-11-11
mkdir -p "$out"
export OPENBLAS_NUM_THREADS=1
for backend in cpu cuda; do
    julia --project="$env_dir/julia-env" --startup-file=no "$case_dir/run_aos.jl" "$backend" "$out"
    PYTHONPATH=../SPECULA PYTHONDONTWRITEBYTECODE=1 "$env_dir/venv/bin/python" "$case_dir/run_specula.py" "$backend" "$out"
done
"$env_dir/venv/bin/python" "$case_dir/compare.py" "$out" > "$case_dir/summary.json"
```

## AOS linear-convolution repair

The sampled-sodium Shack–Hartmann path now zero-extends the native
diffraction intensity and uses a 2N FFT for linear convolution over
the N × N native intensity grid. This prevents a kernel tail on one
edge from re-entering at the opposite edge. Layer weights are normalized
on the full sampled angular lattice. The optional peak cutoff preserves
the mass of the reachable lags, and detector sampling uses the cropped
result directly. The diffraction grid and detector pixel model set the
remaining finite-sampling error.

| Wide-spot result | Frame relative L2 against the large-period reference | Detector flux (photons/s) |
| --- | ---: | ---: |
| Original short period | 4.710% | 46.19228 |
| Linear convolution, CPU | 0.526% | 44.97640 |
| Linear convolution, CUDA | 0.526% | 44.97640 |
| Archived large-period AOS reference | — | 44.70484 |

The corrected crop retains 70.28% of the 64 photons/s incident rate.
The larger-period reference retains 69.85%. The residual includes the larger-period control’s finer pupil sampling.
The linear convolution keeps the original native diffraction grid. An independent separable spatial sum on the
original intensity grid checks the full cropped frame and its flux on
both backends. The [regression](../../../../test/sodium_layer_profile_wfs.jl)
also covers narrow, identity and reordered-layer cases. Focused CPU
suites passed 1,511 assertions. The CUDA sodium-layer suite passed 70
assertions with scalar indexing disabled.

Run the two drivers with a fresh output directory to compare the repaired
implementation. The comparator recognizes the doubled AOS spectrum grid
and reports each engine’s kernel moments on its own grid. The detector
frames share the same grid for both kernel sizes. Use
`compare.py "$out" --devices cpu` for a CPU-only replay. The checked-in
`summary.json` preserves the original circular-convolution results.

The padded spectra and convolution scratch use seven additional native
complex image planes per lenslet relative to the original kernel stack.
They are allocated during sampled-sodium preparation. For this Float64
fixture that is 7 MiB of array storage, excluding FFT library resources.
The archived comparison above retains its original source revision and
results. The repaired frames are in the local evidence directory under
`linear/` and were produced with the same AOS runner and case file.

## Three-way runtime review

The comparison covers prepared execution and deployment controls.
The three runtimes expose different operation boundaries, so a deadline
or timing ranking would require a common arrival and completion contract.

| Concern | AOS AlgorithmGraphs | iteras | FilterGraphs 0.10.2 |
| --- | --- | --- | --- |
| Unit of work | Complete simulated frame. Direct edges use same-frame data and delayed edges publish after successful completion. | Timed processing-object triggers with explicit preparation, execution and post-trigger stages. Objects can have different cadences. | Typed port arrivals, including whole frames and progressive detector blocks. Bounded latest-hold and synchronized-input owners cover specific multi-rate and multi-input cases. |
| Ownership and publication | One mutable frame in flight. A completion ticket retains workspace and state until the caller observes completion. Failure stops the graph until reset. | Data objects carry values and generation times. The runtime orders object execution and copies remote inputs as required by placement. | Prepared routes and node plans own internal buffers. Outputs publish only when complete. Algorithm rejection has a local commit boundary. A later node rejection can suppress publication after earlier nodes have advanced. |
| Accelerator execution | One exact target per graph. Explicit grouped streams retain fixed lanes with barriers between groups. A separate policy captures the whole frame on CUDA or HIP for eligible nodes. | CUDA graphs at object or accelerator scope. Rank and device assignments can cross GPUs and processes, with explicit copies and MPI. | An explicit target for a captured graph. Specialized CPU progressive and CUDA progressive/readout profiles retain bounded staging and publish a terminal result. |
| Placement controls | The caller selects the target and optionally groups independent nodes. Preparation checks exact device bindings. | Manual pins and optional profile-guided placement. The allocator considers memory budgets and margins, process layouts, transfers, colocation constraints and declared object splits. Plan mode emits an allocation and report. | Deployment selects a preparation profile. The CPU progressive profile exposes worker count, Julia thread IDs and shared or sharded matrix storage. CUDA preparation takes a device explicitly. Physical affinity and global placement belong to deployment. |

AOS’s best first improvement is a **prepare-time resource report**. It
should account for distinct live buffers, persistent state, replaceable
scratch, FFT work areas where available, and staging at graph boundaries.
Record concrete target, shape, precision, and shared-storage ownership.
This would make changes such as the padded LGS workspace visible before
arming a graph. Admission against a caller-supplied budget would still
need a measured allowance for backend work areas.

A second step is an **optional offline placement advisor** for composed
simulation workloads. Reuse iteras’s useful controls: explicit pins,
memory headroom, measured transfer costs, and an inspectable plan. Start
with manually placed, separately owned graph partitions. Introduce a
search only after measuring one real multi-device workload. Validate
predictions against completed frame time, peak device memory and transfer
counts on held-out runs. Keep the accepted plan fixed for execution so
placement preserves exact bindings and single-writer ownership.

FilterGraphs already covers progressive detector arrivals and bounded
deployment transactions. Keep those responsibilities at its integration
boundary. An AOS partition can publish a complete optical frame through
an explicit adapter. A progressive optical interface would need a
separate sample-identity and publication contract. Multi-device admission,
recovery and pacing need to be verified at the composed application
boundary.

[AOS runtime dataflow](../../../../docs/runtime-dataflow.md) ·
[iteras allocator](https://github.com/ArcetriAdaptiveOptics/SPECULA/blob/de72af70aa93b15dd5f8aa6af837c172964bc509/docs/allocator.rst) ·
[FilterGraphs source repository](https://github.com/DarrylGamroth/JuliaFilterGraph.jl)
