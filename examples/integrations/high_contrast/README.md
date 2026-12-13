# Focal-plane control and contrast budgets

These examples use the **public AOC development branch** `science/focal-control`
at `3d1d1b8` and this AOS branch. Registered AOC 0.18.0 lacks the new
modules despite the identical project version. Develop the local checkout
before running the examples. From the AOS root on Julia 1.13 use

```sh
project=examples/integrations/high_contrast
aoc=/path/to/public/AdaptiveOpticsCalibration
julia --project="$project" -e 'using Pkg; Pkg.develop(path=ARGS[1]); Pkg.instantiate()' "$aoc"
julia --threads=1 --project="$project" "$project/dark_hole.jl"
julia --threads=1 --project="$project" "$project/contrast_budget.jl"
```

The AOC checkout must include `test/reference_high_contrast/hcipy.toml`.
The Julia tests read that data directly. Its independent generator uses
[HCIPy](https://github.com/ehpor/hcipy/tree/69ec95b372e3dc6fc16b34cde8291feeffb13cc9)
under the MIT license. The Python generator and the Julia examples agree
on array axes, lens phase, wavelength, reference power and coefficient units.
No Python environment is needed to run either example.

## Two reflecting mirrors

The periodic 12 × 12 square pupil has width 1.6 mm. Two pairs of sine and
cosine surface modes at two cycles per pupil are separated by a Fresnel
drift of D²/(16λ₀) with λ₀ = 650 nm. The second mirror multiplies the
propagated field before the optical relay conjugates back to the entrance
plane. A perfect order-two coronagraph rejects the constant field. The
second plane provides amplitude authority through phase to amplitude
conversion. Reversing a drift models a conjugate relay, without a complete
lens prescription or finite intermediate apertures.

Each column is a derivative per nm of **surface** motion. Reflection
introduces 4π/λ radians per metre. The control samples are the two signed
speckles along the first axis. AOC solves for real increments with ridge
β = (0.01 σₘₐₓ)² on the weighted real system and a gain of 0.85 applied by
the application. The ±2 nm constraints bound each modal coefficient.
The example reports bounded candidate counts and realized saturation
separately, plus RMS and maximum motion across both sampled faces.
Physical actuators would require the calibrated influence basis and
actuator limits. RMS includes the inactive face in the single-mirror control.

Each probe pair observes one frozen scene and a constant incoherent
background of 0.0002 per sample. The negative offset is −0.86 times the
positive one. Command adoption returns the realized absolute settings.
Use these settings and the operating point to form the signed complex
offsets. The returned restoration command lets the caller check settling.
The noisy variant uses a CCD with 0.5 s exposure, 0.8 quantum efficiency,
2 electron RMS read noise and Poisson sampling. An unocculted peak would
give 10¹⁰ expected electrons in these normalized units. No full-well or
quantization model is applied. Seed 42 resets the detector stream.

The noiseless 650 nm truth-field case follows HCIPy's EFC example and
checks its nonlinear complex fields and commands. The estimated-field
case uses only calibrated probe intensities for control. Its contrast is
the mean *true stellar power* in the two samples divided by the clear
peak. Throughput here is the off-axis **peak** at three focal samples from
center, relative to the clear peak. The 620/650/680 nm cases give equal
weight to resolved channels sharing a command. One follows ±2λ/D and
the other holds ±2λ₀/D fixed on the sky. These controls do not estimate
separate spectral fields from an unresolved broadband exposure.

## Four-segment contrast budget

Each quarter of the square pupil has piston, local tip and local tilt
in that order. The two slopes reach unit magnitude at the segment edge.
Use metres of OPD per coefficient. The two channels at 625 and 675 nm
have weights 0.45 and 0.55. Spatial weights cover six declared angular
samples per channel. The budget uses the clear peak of each channel.
The AOC PASTIS matrix allocates a total 10⁻⁶ mean contrast increment in
equal shares to independent coordinates. The correlated covariance
experiment uses a different error model.

The Julia nonlinear Monte Carlo run draws 32,768 independent modal vectors
with seed 516722, retaining each vector across wavelengths and amplitudes.
A second ensemble in the reference uses NumPy and direct Fourier sums.
The acceptance band is five standard errors plus 1% of the measured mean
up to 0.03 rad pupil RMS at 625 nm. The larger perturbations deliberately
probe the breakdown of the first-order field approximation.

The finite time-series example projects 128 frames of a two-layer
spatially filtered AO simulation onto the same segment basis after pupil
demagnification. It rescales the projected OPD to 0.003 rad RMS to test the
linear regime. It uses the actual series mean and population covariance,
including correlations. The frames are time-correlated. No independent
sample count or commissioning tolerance follows from this replay.
