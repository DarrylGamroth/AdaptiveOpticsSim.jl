# Independent propagation references

[`fields.toml`](fields.toml) contains numerical inputs and outputs from two
MIT-licensed projects. We thank their authors and contributors.

| Project and revision | Attribution | Products |
| --- | --- | --- |
| [HCIPy a4f6ce55](https://github.com/ehpor/hcipy/tree/a4f6ce55d49a2d58d9e7235edddaea9b7a20cb7c) | [Copyright © 2018 Emiel H. Por, MIT](https://github.com/ehpor/hcipy/blob/a4f6ce55d49a2d58d9e7235edddaea9b7a20cb7c/LICENSE) | Complex Fresnel and Fraunhofer fields |
| [SPECULA d36e8d20](https://github.com/ArcetriAdaptiveOptics/SPECULA/tree/d36e8d20eb541b5d32341baba696fb295116b399) | [Copyright © 2025 FabioRossiArcetri, MIT](https://github.com/ArcetriAdaptiveOptics/SPECULA/blob/d36e8d20eb541b5d32341baba696fb295116b399/LICENSE) | Complex Fresnel field and focal intensity |

The [generator](../../scripts/propagation_references.py) calls both libraries
on the CPU in double precision. It uses no AOS outputs. Normal Julia tests read
the numbers directly and need neither Python nor a network connection.

## Physical conventions

An off-center Gaussian with unequal phase slopes illuminates a 7 × 7 or
8 × 8 grid at 800 nm. Each propagation starts from the same incident field.
Each TOML vector stores one column, in order along the first Julia axis.

- The Fresnel step is 45 m with 3 mm samples, below N Δx² / λ on both
  grids. Both libraries use a periodic grid with unit padding. HCIPy uses
  one transfer sample per frequency. Divide its field by exp(ikz) to remove
  the carrier phase.
- HCIPy takes field density. Divide the input cell amplitude by Δx and
  multiply by the output pitch to recover cell amplitudes. The focal
  pitch is λf / (N Δx) for f = 1 m. Multiplication by i removes the lens
  phase.
- SPECULA places zero frequency at pixel ⌊N/2⌋ with zero-based indexing.
  An input phase ramp samples its PSF half a bin higher on each even axis.
  Divide the unnormalized intensity by N² to match unitary propagation.

The generator checks both Fresnel fields against each other and the SPECULA
PSF against the squared magnitude of HCIPy's focal field. No phase, offset
or gain is fitted. These checks cover the stated discrete sampling and
normalization. The analytic beam and direct Fourier sum tests separately
check the physical model.

## Moving layers and wavefront sensors

The `layered` case starts with a unit plane wave on a 16 × 16 grid at
20 mm pitch. The source is 3.2 arcsec off axis at −32°. The input lists
the ground first, then 3500 m and 1250 m. Light crosses the layers from
highest to lowest. At t = 1 ms and 2 ms the generator uses SciPy bilinear
interpolation on analytic phase screens. For layer j with wind velocity vⱼ,
altitude hⱼ, turbulence fraction cⱼ and source angle θ in radians, it uses

~~~text
sample offset in pixels = (hⱼ θ − t vⱼ) / Δx
phase at λ = interpolated phase at 500 nm × √cⱼ × (500 nm / λ)
~~~

HCIPy and SPECULA propagate the same sampled screens independently over
2250 m and 1250 m. The generator checks agreement after each drift and
stores one copy of the final field from HCIPy. It also checks total power
and the phase branch against the geometric path. A 20 rad ground piston
puts every sample one turn above its principal phase at both wavelengths.
This lets the [Julia replay](../physical_replay.jl) detect a lost wavelength
of OPD even when the complex field and both images are unchanged.

The sensor references are direct Julia sums. The input cell amplitude
is Δx √(6250 w) times the pupil field, with photon fractions 0.3 at 675 nm
and 0.7 at 925 nm. The Shack–Hartmann spectral bundle uses native Fourier
cell overlap. The graph separately tests the analytic integral of pairwise
interference over each detector pixel. Both keep the angular pixel pitch
fixed across wavelengths and retain crop losses. The unmodulated pyramid
uses centered forward and inverse Fourier sums and 2 × 2 pixel binning.

The CPU and accelerator suites check each channel in Float32 and Float64.
Each monochromatic graph advances both sensor branches from one atmosphere,
checks scintillation (intensity variance divided by squared mean), complex
fields, OPD, images and absolute photon rates, then repeats the first frame
after reset. The relative tolerances are 2 × 10⁻⁵ and 2 × 10⁻¹² respectively.
Accelerator runs require graph capture. The spectral bundle is a separate
check of the public multi-channel sensor interfaces.

## Pyramid sensitivity

The [physical replay](../physical_replay.jl) illuminates a circular pupil
with one photon per second per open cell at 800 nm. With N = 16 cells across
diameter D, the coordinate along either axis is xᵢ/D = (i − (N + 1)/2) / N.
A tilt of q λ/D adds q xᵢ/D waves of phase. The independent calculation
uses explicit unitary Fourier sums on a 32 × 32 grid, an ideal four-face
mask and 2 × 2 intensity binning. At radii 1.5 and 3 λ/D it averages
intensities at 24 equally spaced angles. The unmodulated case uses one point.

For each axis, apply opposite probes of a = 1/32 λ/D. Compare each image,
its integrated photon rate Φ and the signed image response
(I(+a) − I(−a)) / (2a Φ). The response norms per λ/D are 0.18655,
0.030056 and 0.015009 at radii 0, 1.5 and 3 λ/D. This checks the optical
response before slope estimation or reconstruction.

Using the first and last cell centers as aperture edges raised the effective
radius by N/(N−1). At N = 16 this turned 3 λ/D into 3.2 λ/D. Relative
response errors were 23.2% and 35.3% at the two nonzero radii. With the
cell pitch corrected, the maximum relative 2-norm errors over both axes
and all radii were as follows on Julia 1.13.5 with CUDA.jl 6.6.0.

| Precision | CPU | Captured CUDA | Test limit |
| --- | ---: | ---: | ---: |
| Float32 | 7.26 × 10⁻⁶ | 6.97 × 10⁻⁶ | 2 × 10⁻⁵ |
| Float64 | 2.57 × 10⁻¹⁴ | 2.58 × 10⁻¹⁴ | 2 × 10⁻¹² |

The older frozen fixtures marked `modulation_span = "first_to_last_center"`
retain their original phase ramp and angular sample count. Only the
[reference reader](../reference_harness.jl) converts those radii by
N/(N−1). The stored images and comparison tolerances are unchanged.

## Scalar coronagraphs

[`coronagraphy.toml`](coronagraphy.toml) uses
[HCIPy 69ec95b](https://github.com/ehpor/hcipy/tree/69ec95b372e3dc6fc16b34cde8291feeffb13cc9)
from the local `RTC_planning/hcipy` checkout, with its
[MIT license](https://github.com/ehpor/hcipy/blob/69ec95b372e3dc6fc16b34cde8291feeffb13cc9/LICENSE).
The [generator](../../scripts/coronagraph_references.py) runs on CPU with
Python 3.13.5, NumPy 2.5.5 and SciPy 1.18.1. It calls HCIPy's compact
Lyot coronagraph and ideal rank-one projection directly. It computes
the extended and sampled masks' output with independent forward and
backward HCIPy Fraunhofer propagators on the declared focal grid.

The pupil is rectangular and has a central obstruction and narrow
blocked strips. The Lyot stop is displaced. The focal grids have unequal
angular pitches. The generator applies a signed vortex, a rotated quadrant
mask with a chromatic OPD step and a complex sampled focal mask. It
expresses the output field in cell amplitudes by multiplying the HCIPy
density by the square root of pupil cell area. The focal relay phase
cancels between the forward and backward operations.

The independent image reference uses the same science crop for clean and
masked propagation. Raw contrast divides annular mean by the clear
on-axis peak. Throughput divides all masked image power in the crop by
the clear power at the same offset. Both branches retain the apodizer
and displaced Lyot stop. No phase, offset or gain is fitted.

Generate a comparison without modifying the committed fixture.

```sh
candidate=$(mktemp)
PYTHONPATH=/path/to/pinned/hcipy OPENBLAS_NUM_THREADS=1     python3 scripts/coronagraph_references.py "$candidate"
diff -u test/reference_propagation/coronagraphy.toml "$candidate"
```

The [test suite](../coronagraphy.jl) separately checks phase-mask refinement
and a charge-two vortex with a circular central obstruction. For uniform
on-axis illumination and an inner disk of radius a, the transmitted
amplitude's magnitude is (a/r)² in the open external annulus inside the
outer aperture, away from the two edges. The clear aperture shows the
sampling floor. The obstructed aperture converges toward this nonzero
analytical leakage over the same Lyot stop.

## GPI2 pupil to CAL2

The [offline replay](../cal2_hcipy.jl) uses the first GPI2 optical-reference
frame, published as `[quantity,y,x]` in metres of OPD and field amplitude.
The [independent calculation](../../scripts/cal2_hcipy.py) reads the native
`[x,y]` arrays instead. Both use the generated CAL2 prescriptions from
`adaptive-optics-simulations` at `321af0da7231597ce1a279a67e7607f76213a5e4`.
The relay tracks the Gaussian beam parameter with ABCD matrices and uses
[HCIPy](https://github.com/ehpor/hcipy/tree/69ec95b372e3dc6fc16b34cde8291feeffb13cc9)
Fresnel and Fraunhofer operators. Thanks to Emiel H. Por and contributors
([MIT license](https://github.com/ehpor/hcipy/blob/69ec95b372e3dc6fc16b34cde8291feeffb13cc9/LICENSE)).
The circular apertures use 11 × 11 subcells. The Lyot holes use cell centers.
The complex envelopes use the same reference surfaces, unitary cell scaling
and omitted carrier. No gain, phase or position is fitted.

Check the 1024² optical model in both precisions and the C-RED 2 profile
separately. The `matched` profile uses Float32 inputs and ComplexF32 fields
and FFTs with the same Float64 geometry as the reference. Each full complex
envelope must pass the 0.5% relative norm limit independently of the image,
response and inner field checks. The C-RED 2 profile
uses a 3072² SCC grid and a 4096² LLOWFS grid, then integrates power over
15 μm pixels by area overlap. The signed OPD ramps and photometry use the
native illumination with the atmospheric OPD replaced. The companion is at
(5, −2) λ/D. A paraxial ray locates the aperture independently of the PSF.
Both comparison images retain the main Lyot stop with the SCC hole closed.
Only the focal obscuration is removed for the clear reference.

Use Julia 1.13 with the project registry installed. One environment can
load the instrument, pack the pupil and run the optics with AOS 0.4.3,
Proper 0.4.6, PipeWireAORTC 0.7.46 and AdaptiveOpticsSimPipeWireHIL 0.5.15.
The Python 3.13.5 environment used the HCIPy revision above, NumPy 2.4.4,
SciPy 1.17.1 and PyYAML 6.0.3. Allow 1.2 GiB for temporary arrays.
From the AOS root run

```sh
out=$(mktemp -d)
sim=../adaptive-optics-simulations
optics_env=$(mktemp -d)
export JULIA_NUM_THREADS=1
julia --project="$optics_env" -e 'using Pkg; Pkg.add(["AdaptiveOpticsSim", "Proper",
    "PipeWireAORTC", "AdaptiveOpticsSimPipeWireHIL", "CUDA", "YAML"])'
julia --project="$optics_env" scripts/gpi2_pupil.jl "$sim" "$out"
julia --project="$optics_env" scripts/gpi2_pupil.jl "$out"
julia --project="$optics_env" test/cal2_hcipy.jl "$sim" "$out"
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 scripts/cal2_hcipy.py "$sim" "$out"
julia --project="$optics_env" test/cal2_precision.jl "$sim" "$out" > "$out/trace.csv"
julia --startup-file=no -O1 --project="$optics_env" benchmarks/cal2_precision.jl "$sim" "$out" "$out/replay.csv"
```

To test a checkout, run `using Pkg; Pkg.develop(path=pwd())` from the
AOS root in the optics environment. To measure the baseline, run the
same benchmark with registered AOS 0.4.2 and Proper
0.4.5 in a separate environment. Use one Julia thread and keep the
measurement host idle. The benchmark records synchronized captured steps
with the GPI input resident. The two allocation columns repeat separate
warmed measurements per configuration.

The CPU trace compares ordinary Float32 execution against Float64, then
separately tests rounding field storage and translating the axial origin.
It checks that both unmodified paths reproduce the saved fields exactly.
This checks the optical handoff and scalar prescription. Live transport,
chopper exposure timing, detector noise and controller feedback are outside
the comparison. See the [measured results](../../ANALYSIS_PLAN.md#follow-up-validation-2026-12-12).

## SPIDERS coronagraph

The [SPIDERS generator](../../scripts/spiders_contrast.py) reads the
`scc` and `scc_unfringed` prescriptions and verifies the FITS input hashes
from `adaptive-optics-simulations` revision
`321af0da7231597ce1a279a67e7607f76213a5e4`. It computes
[reference curves](spiders.toml) in double precision without calling AOS
or Proper. Both implementations share the instrument prescription, masks
and sampling assumptions. This checks their numerical propagation. It
cannot determine the contrast achievable with a real instrument.

A 102-cell pupil spans 7.92 m on a 1024 × 1024 grid. The mirror is flat and
the wavelength is 1.55 μm. The reference tracks the Gaussian beam parameter
to select the reference spheres. It evaluates scaled Fresnel propagation by
a convolution and signed magnification between like planes and a chirped
Fourier transform at focus transitions. A chirp-Z transform resamples the
complex focal mask. A summed-area table integrates the intensity into
221 × 221 detector pixels of pitch 15 μm. Propagating a unit-angle ray
gives 6.55482 pixels per λ/D, independent of the measured PSF.

- **Raw contrast** divides the mean on-axis masked intensity in each annulus
  by the clear on-axis peak. Annuli span [r − 0.5, r + 0.5) for integer
  radii r from 1 to 15 λ/D.
- **Throughput** divides the total masked flux by the total clear flux in
  the same crop at the same source offset. The source moves along the
  first axis from 0 to 12 λ/D. Each branch retains its own Lyot stop.
  This finite-window ratio can slightly exceed one.

The Float32 graphs must agree within 0.1% for the clear peak and each
throughput value and 0.2% for every contrast sample. Increasing circular
aperture edge integration from 65 to 257 chords per cell changed the
reference contrast by at most 3.1 × 10⁻⁶ relative and throughput by less
than 7 × 10⁻⁸. See the [instrument replays](../../docs/backend-validation-guide.md#instrument-replays)
for measured errors and the command that exercises both CPU and CUDA.

## Reproduction

Use clean sibling checkouts at the revisions above and a Python environment
with both projects' dependencies. The recorded run used Python 3.13.5,
NumPy 2.5.5 and SciPy 1.18.1. From the AOS repository root, generate a
candidate and review any numerical differences before replacing the data.

```sh
candidate=$(mktemp)
PYTHONPATH=../hcipy:../SPECULA ITERAS_DISABLE_GPU=1 OPENBLAS_NUM_THREADS=1 \
    python3 scripts/propagation_references.py "$candidate"
diff -u test/reference_propagation/fields.toml "$candidate"
```

Generate the SPIDERS curves separately with the same Python, NumPy and
SciPy versions, plus Astropy 8.0.3 and PyYAML 6.0.4.

```sh
candidate=$(mktemp)
OPENBLAS_NUM_THREADS=1 python3 scripts/spiders_contrast.py ../adaptive-optics-simulations "$candidate"
diff -u test/reference_propagation/spiders.toml "$candidate"
```

## Complex-field response

[The generator](../../scripts/field_response_reference.py) uses the MIT-licensed
[HCIPy source at 69ec95b](https://github.com/ehpor/hcipy/tree/69ec95b372e3dc6fc16b34cde8291feeffb13cc9)
by Emiel H. Por and contributors. Regenerate with that checkout on PYTHONPATH.
The input uses x as the fast index. Divide by √(Δx Δy) on entry and multiply
by i√(Δu Δv) at the 1 m focus. Only additive field modes need the input area
conversion. The clear peak is the brightest *sample in the declared crop* at
unit cell amplitude. The throughput denominator is total power in the tilted
input. Neither measurement extrapolates beyond the 3 × 6 grid.

## Vector optics and fiber coupling

[`vector_fiber_hcipy.toml`](vector_fiber_hcipy.toml) contains independent
synthetic cases from HCIPy commit
[`69ec95b`](https://github.com/ehpor/hcipy/commit/69ec95b372e3dc6fc16b34cde8291feeffb13cc9)
under the [MIT license](https://github.com/ehpor/hcipy/blob/69ec95b372e3dc6fc16b34cde8291feeffb13cc9/LICENSE).
[`vector_fiber_references.py`](../../scripts/vector_fiber_references.py)
regenerates the data using that checkout, Python 3.13.5, NumPy 2.4.4 and
SciPy 1.17.1. The generator checks the source revision. HCIPy uses the
opposite retarder angle-phase sign for the declared retardance, so the
generator supplies minus the AOS retardance while retaining the same
principal-axis angle and Stokes convention. Its Cartesian flattened arrays
vary x fastest. The LP reference's transverse cladding rates are converted to
dimensionless w by taking the reference core radius as unity. The axial
propagation constant is checked against the weak-guidance interval in Julia.
The finite-grid vector-vortex fixture compares matched Fourier quadratures and
sampled Lyot stops. It uses separate absolute checks on the same-hand leakage
and the converted numerical residual at the matched optical null.
