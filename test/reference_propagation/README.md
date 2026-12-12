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
