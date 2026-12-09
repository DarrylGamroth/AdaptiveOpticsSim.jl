# AOS and SPECULA comparison, 2026-11-11

Compared AOS 0.3.22 at `f15265c946ef58ec7b816e7089d177cb2bff7b4f` with SPECULA
at `de72af70aa93b15dd5f8aa6af837c172964bc509`, verified against upstream
`main`. The [October matched Copper campaign](../results/platform/2026-10-22-matched-copper/README.md)
pinned SPECULA at `a06bb49`, 64 commits earlier. Its
[precision rerun](../results/platform/2026-10-22-centering-precision/README.md)
corrected AOS centering arithmetic and isolated a separate SPECULA prism
precision discrepancy. Passing SPECULA equivalence in that rerun used a
benchmark-only Float64 prism exponential.

## Confirmed AOS correctness findings

**AOS-LGS-01. Sampled sodium convolution uses the wrong FFT origin.**
The zero-width, single-layer profile produces a delta at array index
`(32, 32)` on a 64 × 64 grid. Circular FFT convolution interprets the
first element, `(1, 1)`, as zero lag. [Shack–Hartmann kernel preparation](../../src/wfs/shack_hartmann/lgs.jl)
and the [shared four-pupil kernel preparation](../../src/wfs/elongation.jl)
both transform the centered kernel directly.

A CPU probe at 589 nm compared identical flat pupil fields and equal
photon irradiance. The Shack–Hartmann FFT peak moved from `(33, 33)` to
`(64, 64)`. The central detector spot fell from 3.81045 to 6.83 × 10⁻⁵
photons/s while the full FFT-grid spot retained 4 photons/s. For Pyramid
and Bi-O-edge the full sampled frames differed by 1.13 and 1.41 relative
L2, respectively, while total photon rates agreed. In all three models,
replacing only the cached spectrum with the unit spectrum restored the
complete detector frame to Float64 roundoff. The defect affects the
sampled sodium-layer path. The Copper natural-guide-star comparison
exercised a different source path.

**AOS-LGS-02. Shack–Hartmann kernels use pupil endpoints in place of
lenslet centers.** On an 8 m pupil with four lenslets per axis, the outer
lenslet center is 3 m from the axis. AOS uses 4 m for its kernel. For an
on-axis launch with equal returns at 90 km and 95 km, the measured
outer kernel centroid was −0.244 arcsec relative to the stored kernel
center. The endpoint geometry predicts −0.241 arcsec before discrete
sampling and thresholding. The lenslet-center geometry predicts
−0.181 arcsec. A one-lenslet sampled-sodium configuration also threw
`ArgumentError` while constructing the endpoint range.

The CPU probes are stored in
`../aos-specula-copper-2026-11-11/correctness-probes` beside the AOS checkout.
They used Julia 1.13.3 and the campaign's isolated Julia environment.
Production code was unchanged. The next validation should cover identity
convolution, signed subpixel elongation at physical lenslet centers,
and detector-frame agreement on CPU and CUDA.

## Repair and follow-up

The two confirmed defects above are repaired. Kernel preparation now samples
zero lag on an integer cell and shifts it to the first FFT input element on
both backends. Shack–Hartmann kernels use the physical lenslet centers.
The shared Pyramid and Bi-O-edge preparation also handles a single pupil
sample, which previously raised the same endpoint-range error. The
[regression fixture](../../test/sodium_layer_profile_wfs.jl) exercises
identity frames for all three sensors and signed Shack–Hartmann kernel
centroids at outer lenslets and at the center of a one-lenslet grid.
The CPU selectors `wfs-common`, `wfs-shack-hartmann`,
`wfs-pyramid-bi-o-edge` and `graph-input-copy` passed. The focused CUDA
sodium-layer check passed 44 assertions on the RTX 3080 with scalar
indexing disabled. The graph-input-copy suite had been missing from the
CPU shard registry, which blocked the selector before it could load any
test. It is now registered in the foundations shard.

**AOS-LGS-03. Sodium-layer focus depended on input order.**
Before the fix, reversing the 90 km and 95 km altitude/weight pairs with
equal weights changed the CPU Shack–Hartmann frame by 0.722 relative L2.
Both kernel builders selected the altitude at the middle list index.

For a layer at altitude h, paraxial wavefront sag at pupil radius r is
r²/(2h). Its local slope and the perspective spot displacement are linear
in 1/h. AOS now subtracts the return-weighted mean inverse altitude from
each layer's inverse altitude. The corresponding focus altitude is
Σwᵢ / Σ(wᵢ/hᵢ), the weighted harmonic mean. This sets the ideal,
unclipped spot centroid to zero. The arithmetic altitude remains the
geometric source height for atmospheric footprints. Instrument focus
tracking and detector clipping are separate physical effects.
[Neichel et al., §2.3.3](https://arxiv.org/pdf/1301.3690#page=5)

The permutation regression moves unequal-weight layers and a zero-weight
sample, and compares full rate images for all three sensors. The
Shack–Hartmann test also checks the centroid and signed covariance against
the two-layer analytic result at physical lenslet centers.
All three permutation regressions failed before the repair. After the
repair, the original two-layer CPU reproduction had zero frame
difference. The focused WFS CPU suites passed 1,506 assertions and the
CUDA sodium-layer tests passed 65 with scalar indexing disabled.

## Findings and disposition

| ID | Finding | Disposition |
| --- | --- | --- |
| SPECULA-01 | **Confirmed harness incompatibility.** The [Copper adapter](specula_adapter.py) reads `pyr_tlt` after construction and writes `shifted_masked_exp`. Current SPECULA constructs `masked_exp` through `get_masked_exp`, which incorporates a pupil-plane centering ramp. The unmodified matched adapter raises `AttributeError`. SPECULA also now iterates one modulation point at a time and skips padded-zero lines in the first FFT pass. AOS uses [prepared physical modulation with measured accelerator batch policies](../../docs/supported-production-surfaces.md). [SPECULA implementation](https://github.com/ArcetriAdaptiveOptics/SPECULA/blob/de72af70aa93b15dd5f8aa6af837c172964bc509/specula/processing_objects/modulated_pyramid.py) | First refresh the Copper comparison. Preserve the October pin and artifacts. Use the current mask construction and test native prism arithmetic separately from the explicit precision correction. Qualify images, flux, raw slopes and all 277 calibration columns before measuring completed CPU/CUDA service time and device memory. Retain the native diagnostic and record SPECULA's focal-plane PSF and transmission work. The October timings characterize the October implementations. |
| SPECULA-02 | **High-value scientific cross-check.** SPECULA now integrates the band-limited SH PSF over detector pixels and builds sodium-layer Gaussian spectra analytically. AOS already uses [pixel-cell overlap](../../src/wfs/shack_hartmann/setup.jl) and [per-lenslet sampled sodium kernels](../../src/wfs/shack_hartmann/lgs.jl) with a peak-relative cutoff, normalization and an FFT. AOS places the outer kernel centers at the pupil diameter endpoints. For a uniform centered grid with N lenslets per axis, the outer lenslet centers lie half a lenslet pitch inboard, D/(2N). SPECULA moved to subaperture centers and documents wraparound of its periodized spectrum. [Pixel integration](https://github.com/ArcetriAdaptiveOptics/SPECULA/pull/839), [pixel-center geometry](https://github.com/ArcetriAdaptiveOptics/SPECULA/pull/878), [analytic spectrum](https://github.com/ArcetriAdaptiveOptics/SPECULA/pull/908) | Check AOS's physical lenslet-center and launcher coordinates against analytic geometry first. Use single-layer and asymmetric multilayer profiles with central and off-axis launch, then compare spot centroid, width, flux and integrated detector frames. Include a wide-spot case that exposes wraparound. The source difference motivates a test. Its impact on an AOS instrument remains unmeasured. |
| SPECULA-03 | **Pyramid model coverage.** AOS already represents a [rooftop term and per-face shifts](../../src/wfs/pyramid/optics.jl). SPECULA now models signed roof length, shifted-tip geometry and localized seeded tip/roof and edge defects. The parameters use different conventions. [SPECULA Pyramid defects](https://github.com/ArcetriAdaptiveOptics/SPECULA/pull/912) | Add a separate optical validation case when measured prism geometry is available. Match focal-plane coordinates, phase sign and units before comparing zero-modulation pupil flux and modulated response. Keep nominal Copper as the timing workload. |
| SPECULA-04 | **Atmosphere performance candidate.** SPECULA fuses bilinear interpolation across sources and layers for its geometric GPU path. AOS [batches directions and enqueues one kernel per layer](../../src/atmosphere/direction_batch.jl). SPECULA also gained multi-GPU wavelength and extended-source splitting. [Atmosphere fusion](https://github.com/ArcetriAdaptiveOptics/SPECULA/pull/869), [wavelength splitting](https://github.com/ArcetriAdaptiveOptics/SPECULA/pull/875), [extended-source splitting](https://github.com/ArcetriAdaptiveOptics/SPECULA/pull/874) | Use a deterministic, resident, many-direction geometric propagation workload to measure whether layer fusion is worth pursuing. Match footprint interpolation, finite-height cone geometry, boundary rules and OPD units. Measure output agreement and completed latency as layer and direction counts grow. Consider distributed execution when an instrument workload requires it. |

SPECULA also added [Gerchberg–Saxton differential-piston retrieval](https://github.com/ArcetriAdaptiveOptics/SPECULA/pull/846),
[coronagraph radial profiles and azimuthal standard deviation in contrast units](https://github.com/ArcetriAdaptiveOptics/SPECULA/pull/909),
[host-blocked implicit pseudo-open-loop reconstruction](https://github.com/ArcetriAdaptiveOptics/SPECULA/pull/904),
and [sparse influence-matrix application](https://github.com/ArcetriAdaptiveOptics/SPECULA/pull/901).
These target distinct workloads. AOS's [documented ownership](../../docs/supported-production-surfaces.md)
places inverse phase retrieval in AdaptiveOpticsCalibration and operational
estimation/control in the RTC packages. Any comparison of coronagraph profiles
needs to match the non-coronagraphic peak normalization and the order of
temporal and azimuthal reductions.

## Verification scope

The SPECULA CPU SH pixel-integration suite passed 10 tests. The Pyramid,
Gerchberg–Saxton and coronagraph suites passed 55 tests with one skip.
These are SPECULA's own checks. The unmodified native Copper diagnostic
produced finite 64×64 output, responded to a changed OPD and repeated its
flat output exactly. The common-prescription smoke test used a process-local
adapter change that overrides `get_masked_exp`, evaluates the prism
exponential in Float64 before rounding and preserves the upstream centering
ramp. All 17 archived OPD inputs produced finite nonnegative frames, with
exact flat replay. No new timing, CUDA, full calibration or instrument
qualification was performed.

Current AOS ran the same 17 OPDs on CPU via the October graph preflight in
an isolated Julia 1.13.3 environment, with one FFTW thread and the unused
CUDA import removed. The workspace manifest did not resolve the current
Interpolations dependency. The isolated environment resolved Interpolations
0.16.3 and AdaptiveOpticsCalibration 0.17.3.

The [existing evaluator](evaluate.py) passed all probe-level checks against
the [frozen protocol](protocol.toml), using the temporary matched SPECULA
adapter described above.

| CPU probe metric | Worst observed | Frozen limit |
| --- | ---: | ---: |
| Relative photon-rate image L2 | 5.64 × 10⁻⁷ | 5 × 10⁻⁵ |
| Relative integrated flux difference | 2.09 × 10⁻⁷ | 1 × 10⁻⁵ |
| Absolute raw-slope component error | 1.29 × 10⁻⁶ | 2 × 10⁻⁶ |
| Relative raw-slope L2 on excited probes | 7.20 × 10⁻⁶ | 2 × 10⁻⁴ |

The CPU preflight used the archived fixture in
`../aos-matched-copper-evidence/fixture`. The local diagnostic scripts,
resolved Julia environment and probe arrays are in
`/tmp/aos-specula-review.O76R34`. The shared slope readout measures optical
agreement under the matched prescription. Native SPECULA prism arithmetic
at the current revision still needs its own matched comparison.
