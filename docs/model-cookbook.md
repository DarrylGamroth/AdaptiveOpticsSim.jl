# Model Cookbook

Status: active

This cookbook is the shortest path from “I want to model X” to a working
AdaptiveOpticsSim.jl script. Start with one recipe, then move to the
[`user-guide.md`](user-guide.md) or
[`api-reference.md`](api-reference.md) when the model needs more detail.

## Recipe 1: Direct Image From A Telescope And Source

```julia
using AdaptiveOpticsSim
using AdaptiveOpticsSim.Optics

tel = Telescope(resolution=32, diameter=8.0, central_obstruction=0.1)
src = Source(band=:I, magnitude=8.0)
pupil = PupilFunction(tel)
imaging = prepare_direct_imaging(pupil, src; zero_padding=2)

form_direct_image!(imaging)
photon_rate_image = direct_imaging_output(imaging)
```

The output is a source-scaled, cell-integrated photon-arrival-rate
`IntensityMap` on focal-plane angular coordinates before detector exposure. It
is not an implicitly normalized PSF. Keep `pupil`, the prepared output, and
workspace owned by the path that writes them.

Native Fraunhofer propagation evaluates the complex Fourier sum on the declared
angular grid with unitary normalization. Use the physical pupil field from
`prepare_pupil_field` with its default settings. The propagator applies the
input and output Fourier phases for the two grid origins. For a focal-plane
mask, sample the transmission at `origin + (index - 1) * sampling` on each
axis. Zero angle is on the middle sample of an odd grid and halfway between
the two middle samples on each axis of an even grid.

Zero padding preserves the metric coordinates of the original pupil samples.
When an odd pupil is padded to an even size, the extra row and column go on
the high-index side. The pupil axis stays on the lower of the two middle
samples. Fresnel propagation carries that origin forward, and Fraunhofer
propagation uses it as the phase reference at every focal-plane sample.
For a centered Shack–Hartmann lenslet layout, supply the pupil on its native
grid. The asymmetrically padded field has a different registration.

Update the path-owned pupil with `apply_opd!`, `render_atmosphere!`, or
`apply_surface!` before the next `form_direct_image!`.

### Synthesize calibrated spectral channels

When calibrated path fields are already available at wavelength anchors on the
same physical detector grid, prepare spectral synthesis directly:

```julia
using AdaptiveOpticsSim.Optics: prepare_spectral_synthesis, synthesize_spectrum!

synthesis = prepare_spectral_synthesis(
    envelopes,
    interpolation_basis,
    path_coefficients,
    channel_coherence,
    channels;
    response=channel_response,
)
synthesize_spectrum!(synthesis)
intensity = synthesis.products.output
```

Envelopes are ordered by path, then anchor. The caller supplies the interpolation
basis, complex path coefficients, per-channel coherence, and normalized
photon-number weights. This combines calibrated fields and intensities; it does
not propagate, resample, or infer photometry.

### Calculate a plate round trip

For a 2 mm substrate with an entrance film and a bare rear face, the first
internal echo crosses the substrate three times. Compute its amplitude
relative to the direct beam and its excess optical length separately.

```julia
using AdaptiveOpticsSim

λ = 550e-9
plate = Optics.OpticalLayer(1.5, 0.002)
films = (Optics.OpticalLayer(1.38, λ / (4 * 1.38)),)
front = Optics.coating_coefficients(1, plate.medium, films, λ; reverse=true)
rear = Optics.coating_coefficients(plate.medium, 1, (), λ)
delay = Optics.optical_path_delays((plate,), λ; passes=(3,), reference_passes=(1,))
@assert delay.phase_m ≈ 0.006
echo_ratio = rear.r * front.r * cispi(2 * delay.phase_m / λ)
```

When supplying envelopes to a spectral cube, omit the `cispi` factor and
pass the corresponding phase and group lengths in the delay matrices.

### Trace internal reflections

With a source checkout, propagate a monochromatic field through a 2 mm
glass plate. Split the substrate at an ideal phase screen to count repeated
visits. The first echo sees that screen three times. Use the same technique
for an unfolded mirror with a calibrated OPD map.

```julia
using AdaptiveOpticsSim
using AdaptiveOpticsSim.Optics

λ = 1.55e-6
u = ones(ComplexF64, 64, 64)
meta = OpticalPlaneMetadata(PupilPlane(), u; coordinate_domain=MetricCoordinates(),
    sampling=(25e-6, 25e-6), spectral=MonochromaticChannel(λ))
opd = zeros(size(u))
faces = (Optics.OpticalInterface(), Optics.OpticalInterface(ideal=true, opd_m=opd),
    Optics.OpticalInterface())
half_plate = Optics.OpticalLayer(1.5, 1e-3)
model = Optics.prepare_ghost_paths(ElectricField(meta, u), faces,
    (half_plate, half_plate); max_bounces=4)
opd[30:35, 30:35] .= 1e-8
image = Optics.propagate_ghost_paths!(model)

paths = model.plan.ledger
@assert paths[2].bounces == [3, 1]
@assert paths[2].phase_m ≈ 0.006
@assert paths[2].passes == [3, 3]
delay = reshape([path.phase_m for path in paths], 1, :)
cube = Optics.prepare_spectral_cube(model.envelopes, [λ], [λ], delay)
@assert Optics.synthesize_spectral_cube!(cube)[:, :, 1] ≈ image
```

Change `u` or `opd` in place and propagate again. Copy any product you need
to keep. To model a wedge, set `tilt_rad=(α, 0)` on one face. For a tilted
parallel plate give both faces the same slope and place the screen at its
physical location. Add a gap and a final ideal surface for a detector at
finite distance. Check the [sampling and search limits](api-reference.md#internal-reflections)
before drawing conclusions about contrast.

### Screen a plate for ghosts

Start with [the active branch inventory](proper-integration-guide.md#sequential-zemax-preparation).
Supply an incident `ElectricField` at the plate, catalog records keyed by
glass name and a temperature in °C. This example deliberately asks what
would happen with bare parallel faces at normal incidence. Review any named
coatings separately. A missing coating record leaves the real response unknown.

```julia
using AdaptiveOpticsSim
using AdaptiveOpticsSim.Optics

function bare_plate_report(input, row, glasses, temperature_c)
    row.status == :plate || throw(ArgumentError("review this geometry first"))
    all(isempty, row.coatings) || throw(ArgumentError("review the named coatings"))
    medium = Optics.SellmeierGlass(glasses[row.glass]; temperature_c)
    gap = Optics.OpticalLayer(medium, row.thickness_m)
    faces = (Optics.OpticalInterface(), Optics.OpticalInterface())
    model = Optics.prepare_ghost_paths(input, faces, (gap,); max_bounces=2)
    return Optics.ghost_path_metrics!(model)
end
```

With unit exterior index and no stops, the first round trip has
`relative_power` equal to R², where R = ((n − 1)/(n + 1))² is the power
reflectance of one face. For n = 1.5 this gives 0.16% of the direct power.
The coherent cross term can reach ±8% for perfectly overlapping fields.
Read `report.paths` for each return and `report.fractional_change` for the
total at the specified wavelength. Repeat with increasing bounce order.
To estimate detector contamination, supply the actual coatings, beam,
apertures, downstream optics and passband. A separate local calculation
for each plate misses reflections between elements.

For a bulk delay that dominates the coating phase, estimate the local
wavelength interval between fringes as `λ^2 / abs(path.group_m)` for
each nonzero excess group length. Use wavelengths and lengths in metres.
Check the shortest fringe period, including path pairs with different
delays. Resolve it with several samples per cycle and repeat with finer
sampling until the band-integrated intensity converges. A grid that resolves
a smooth filter curve can still miss interference fringes.

### Differentiate a plate model

The first coefficient below varies glass thickness in steps of 100 nm. The
second changes the entrance surface slope in steps of 0.1 mrad. The two
derivatives have different physical units. Use the adjoint to accumulate
the gradient of a scalar measurement with respect to both coefficients.

```julia
using AdaptiveOpticsSim
using AdaptiveOpticsSim.Optics
using LinearAlgebra

u = ones(ComplexF64, 32, 32)
meta = OpticalPlaneMetadata(PupilPlane(), u; coordinate_domain=MetricCoordinates(),
    sampling=(25e-6, 25e-6), spectral=MonochromaticChannel(1.55e-6))
faces = (Optics.OpticalInterface(), Optics.OpticalInterface())
gaps = (Optics.OpticalLayer(1.5, 0.002),)
modes = (Optics.GhostPerturbation(gap=1, thickness_m=100e-9),
    Optics.GhostPerturbation(face=1, tilt_rad=(1e-4, 0)))
J = Optics.prepare_ghost_response(ElectricField(meta, u), faces, gaps, modes)
step = [0.01, -0.03]
change = J * step
weights = cos.(1:length(change))
gradient = J' * weights
@assert dot(change, weights) ≈ dot(step, gradient)
```

Use `mul!` with independent output storage in repeated calculations.
To limit memory on deep trees, pass `max_checkpoint_bytes=8 * 1024^2` to
`prepare_ghost_response` for an 8 MiB budget on saved intermediate fields.
Use zero to recompute each column. The same `J' * weights` call works for both.
[Response conventions](api-reference.md#ghost-response) describe the
supported perturbations and when to recompute the linearization.

### Prepare threaded optical adjoints

For repeated CPU derivatives on native FFTW, set affinity before startup.
In a dedicated Julia process, select the optional native worker pool before
creating any FFT plans. This is a process-wide choice for all FFTW clients.
See [CPU FFTW workers](extension-guide.md#cpu-fftw-workers) for restrictions.

```julia
using AdaptiveOpticsSim
Backends.configure_fftw_threading!(:native)
```

Using the inputs from [the plate model](#differentiate-a-plate-model),
prepare both operators with the same FFT thread budget. Four is an example.
Use a count within the available CPU budget and avoid nested parallelism.

```julia
J, model = Backends.with_measured_ffts() do
    input = ElectricField(meta, u)
    response = Optics.prepare_ghost_response(input, faces, gaps, modes; fft_threads=4)
    paths = Optics.prepare_ghost_paths(input, faces, gaps; fft_threads=4)
    response, paths
end
mul!(gradient, J', weights)
```

Measured planning costs more at startup. Supply a trusted `wisdom_path`
to `Backends.with_measured_ffts` to reuse plans' tuning information across
runs. Compare complete warmed actions at several counts, including one.
Small transforms can slow down when extra workers synchronize. For a local
sweep, run `benchmarks/ghost_threading.jl` with this checkout and ChainRulesCore
in the project, passing the maximum thread count as its argument.

### Differentiate live optical screens

Add `ChainRulesCore` to your Julia application environment. The following CPU
example computes a scalar intensity loss and its gradient on a thin phase screen
inside a plate. Multiple reflections pass through the same screen. The
pullback returns the sum of all those sensitivities in one matrix.

```julia
using AdaptiveOpticsSim
using AdaptiveOpticsSim.Optics
using ChainRulesCore: rrule
using LinearAlgebra

u = ones(ComplexF64, 16, 16)
meta = OpticalPlaneMetadata(PupilPlane(), u; coordinate_domain=MetricCoordinates(),
    sampling=(25e-6, 25e-6), spectral=MonochromaticChannel(1.55e-6))
opd = [50e-9cospi((i + 2j) / 8) for i in 1:16, j in 1:16]
face = Optics.OpticalInterface()
faces = (face, Optics.OpticalInterface(ideal=true, opd_m=opd), face)
gap = Optics.OpticalLayer(1.5, 0.001)
model = Optics.prepare_ghost_paths(ElectricField(meta, u), faces, (gap, gap))

E, back = rrule(Optics.ghost_field, model, u, (nothing, opd, nothing))
weights = [i <= 8 ? 1.0 : 0.0 for i in 1:16, j in 1:16]
loss = dot(weights, abs2.(E))
_, _, entrance_gradient, screen_gradients = back(2 .* weights .* E)
opd_gradient = screen_gradients[2]
```

With Zygote installed, the same rule works inside a differentiable loss.
Use the variables from the preceding example.

```julia
using Zygote
function weighted_power(s)
    field = Optics.ghost_field(model, u, (nothing, s, nothing))
    return sum(weights .* abs2.(field))
end
g = only(Zygote.gradient(weighted_power, opd))
@assert g ≈ opd_gradient
```

The geometry and path list stay fixed. For thickness, tilt or gain directions
use [the prepared response](#differentiate-a-plate-model). See the
[API guide](api-reference.md#differentiable-optical-fields) for storage costs.

### Resolve interference by wavelength

Run this example with the source checkout. The second path carries half
the field amplitude and an extra 1 µm of nondispersive optical path. Its
phase changes from a full turn to a half turn across the two channels.
A single anchor models constant envelopes.

```julia
using AdaptiveOpticsSim

fields = [ones(ComplexF64, 3, 4), fill(0.5 + 0im, 3, 4)]
anchors = [1.5e-6]
wavelengths = [1e-6, 2e-6]
delay = [0.0 1e-6; 0.0 1e-6]
coherent = Optics.prepare_spectral_cube(fields, anchors, wavelengths, delay)
cube = Optics.synthesize_spectral_cube!(coherent)
@assert cube[1, 1, :] ≈ [2.25, 0.25]

scan = Optics.prepare_spectral_cube(fields, anchors, wavelengths, delay;
    group_opd_m=delay, line_shape=Optics.FiniteOPDScan(0.75e-6))
@assert all(==(1.25), Optics.synthesize_spectral_cube!(scan))
```

The finite scan excludes the cross term because the delay exceeds the scan
limit. With multiple paths a truncated interferogram can yield negative
spectral estimates. Preserve these for analysis. For a photon-counting
detector, supply a physical channel coherence matrix to
[`prepare_spectral_synthesis`](api-reference.md#spectral-synthesis) and
apply the appropriate radiometric calibration.

### Measure delays in a spectral cube

A cosine with phase π/3 and 0.2 amplitude has a positive-delay coefficient
of 0.1 exp(iπ/3). This example puts it exactly in bin 5.

```julia
using AdaptiveOpticsSim

σ = 640010.0 .+ 125 .* (0:63)
d = 5 / (64 * 125)
cube = reshape(1 .+ 0.2 .* cospi.(2 .* σ .* d .+ 1/3), 1, 1, :)
cal = Optics.prepare_opd_transform(σ; bins=[0, 5])
planes = zeros(ComplexF64, 1, 1, 2)
Optics.transform_opd!(planes, cal, cube)
@assert cal.plan.opd_m[2] ≈ d
@assert planes[1, 1, 2] ≈ 0.1cispi(1/3)
signed = Optics.reconstruct_spectrum!(similar(cube), cal, planes)
@assert signed ≈ cube
```

For a large optical model prepare `Optics.prepare_spectral_cube` at
`inv.(σ)` with `output=:channel`. Read one channel at a time with
`Optics.synthesize_spectral_channel!(model, index)`, or pass `model`
directly to `Optics.transform_opd!(planes, cal, model)`. Copy a returned
plane before reusing its storage. See [sampling limits](api-reference.md#opd-transform).

## Recipe 2: Atmosphere Plus Shack–Hartmann Sensing

```julia
using AdaptiveOpticsSim
using AdaptiveOpticsSim.Atmospheres
using AdaptiveOpticsSim.Optics
using AdaptiveOpticsSim.WavefrontSensors

tel = Telescope(resolution=32, diameter=8.0, central_obstruction=0.1)
src = Source(band=:I, magnitude=8.0)
atm = MultiLayerAtmosphere(
    tel;
    r0=0.15,
    reference_wavelength_m=500e-9,
    L0=25.0,
    fractional_cn2=[0.6, 0.4],
    wind_speed=[8.0, 12.0],
    wind_direction_deg=[0.0, 90.0],
    altitude=[0.0, 5000.0],
)
wfs = ShackHartmannWFS(
    tel;
    n_lenslets=4,
    pixel_scale_arcsec=0.1,
    n_pix_subap=6,
)

rng = runtime_rng(0)
renderer = prepare_atmosphere_renderer(atm, tel, src)
pupil = PupilFunction(tel)
epoch = advance_by!(atm, 1e-3; rng)
render_atmosphere!(pupil, renderer, atm, epoch)
photon_rate = photon_rate_map(wfs, pupil, src)
optics = shack_hartmann_optics(wfs, src)
prepared_optics = prepare_wfs_optics(optics, pupil, photon_rate)
form_wfs_optical_products!(photon_rate, pupil, prepared_optics)
```

Use `PyramidWFS`, `BiOEdgeWFS`, `CurvatureWFS`, or `ZernikeWFS` when the
sensing physics changes. A `ShackHartmannWFS` composes a `MicrolensArray`.
The AOS Shack–Hartmann and Pyramid surfaces end at physical optical products
and complete detector observations. FilterGraphAlgorithms owns their maintained
operational estimation. Bi-O-edge, Zernike, and Curvature use AOS optical
formation and acquisition, then FilterGraphAlgorithms for
operational estimation. AOS supplies LiFT physical forward prediction and the
analytic Jacobian callback. Use the registered
`AdaptiveOpticsCalibration.PhaseRetrieval` direct API for inverse policies,
solves, products, and diagnostics.

## Recipe 3: Detector-Backed Sensing

```julia
using AdaptiveOpticsSim
using AdaptiveOpticsSim.Detectors
using AdaptiveOpticsSim.WavefrontSensors

detector = Detector(
    noise=NoiseReadout(1.0),
    exposure_duration=1.0,
    qe=1.0,
    binning=1,
)

observation = WFSObservation(
    similar(intensity_values(photon_rate));
    units=:electron_count,
    layout=:lenslet_mosaic,
)
acquisition = prepare_wfs_acquisition(
    detector,
    photon_rate,
    observation;
    source=src,
)
acquire_wfs_observation!(observation, photon_rate, acquisition, rng)
frame = observation_storage(observation)
```

Use the generic frame detector for CCD, EMCCD, CMOS, sCMOS, configured
quantitative low-noise CMOS, HgCdTe avalanche-array, and Skipper-CCD models.
Choose the sensor and sampling/readout model independently of the optical
front end. `detector_mtf` reports the realized discrete presampling response's
normalized interior MTF.

For a fast deterministic RTC throughput load, retain the same prepared
frame-detector boundary but omit optional physical effects:

```julia
load_detector = Detector(
    exposure_duration=1e-3,
    qe=1.0,
    noise=NoiseNone(),
    response_model=NullFrameResponse(),
)
load_acquisition = prepare_detector_acquisition(load_detector, detector_rate)
frame = capture!(load_acquisition, rng)
```

Preparation returns the exact detector/input/plan/state/workspace/product
owner. Reuse that value while the input storage is updated in place; prepare a
new owner after replacing any bound storage. The run-immutable plan and
ownership accessors are qualified-public under `Detectors`, not root exports.

This path still applies declared radiometry and exposure. It is not a
camera-specific profile and does not imply reduced optical fidelity upstream.

An explicitly calibrated spatial-frequency response can be applied before the
detector acquisition:

```julia
mtf = prepare_pixel_mtf(irradiance, calibrated_transfer; padding=16)
apply_pixel_mtf!(mtf)
filtered_irradiance = mtf.products.output
```

The supplied transfer must match the padded grid and pixel-coordinate
convention. Reuse the owner while the input values change in place. Accelerator
execution enqueues on the prepared device and stream; the caller owns completion
before reading output. This operation applies to any area sensor, including
InGaAs, and does not supply sensor defaults or detector-noise covariance.

Counting and channel detectors remain explicit:

```julia
counting_wfs = CurvatureWFS(
    tel;
    pupil_samples=8,
    readout_model=CurvatureChannelReadout(),
)
front_end = CurvatureOpticalFrontEnd(counting_wfs, src)
rates = photon_rate_maps(front_end, pupil)
optics = prepare_wfs_optics(front_end, pupil, rates)
form_wfs_optical_products!(rates, pupil, optics)
```

Prepare a paired-channel acquisition with an explicit observation product.
The resulting complete observation is the AOS/FGA estimation boundary.

Use `LinearAPDDetector` for analog single-element or fixed-bank APD channels,
`SPADArrayDetector` for Geiger-mode accumulated-count images, and
`MKIDArrayDetector` for accumulated-count images. Optional
`MKIDArrayCharacteristics` describe physical resolving power,
photon-arrival-time resolution, and a wavelength passband; they do not add
per-photon energy or timestamp products.

For detailed detector timing, compose the appropriate global-shutter,
rolling-shutter, or frame-transfer acquisition explicitly. Nondestructive reads
and up-the-ramp sampling are detector lifecycle state; frame transfer changes
acquisition timing, not optical performance or MTF.

## Recipe 4: Closed-Loop Composition Across The Plant/RTC Boundary

AOS owns atmospheric and optical propagation, WFS products, detector
acquisition, and application of a complete PDM command. It does not own the
in-process RTC. For the maintained Shack–Hartmann closed-loop composition and
Pyramid plant-to-command composition, start from the
[AOS plant/FGA RTC fixture](../examples/integrations/filter_graph_algorithms/).
FilterGraphAlgorithms and FilterGraphs own reconstruction, controller state,
frame delay, and VDM/PDM routing; AdaptiveOpticsCalibration owns reusable
inverse products.

To close the loop on another sensor, calibrate the estimator and validate
feedback on the assembled system. FilterGraphAlgorithms provides estimators
for Bi-O-edge, Zernike and paired-image or paired-channel Curvature data.

## Recipe 5: Independent Controllable Optics

Represent a woofer/tweeter pair as independent optics, even when both are
conjugated to the same altitude:

```julia
woofer = DeformableMirror(tel; n_act=4, influence_width=0.5)
tweeter = DeformableMirror(tel; n_act=8, influence_width=0.2)

set_command!(woofer, woofer_command)
set_command!(tweeter, tweeter_command)

update_surface!(woofer)
update_surface!(tweeter)
apply_surface!(pupil, woofer, DMAdditive())
apply_surface!(pupil, tweeter, DMAdditive())
```

Each optic retains its own command basis, state, response, and cadence. Optical
addition does not imply synchronized command application. Apply the same rule
to low-order steering stages, focus stages, several MCAO DMs, or path-specific
MOAO DMs.

## Recipe 6: External RTC Lockstep

With YAML.jl installed, prepare the reference sensor and simulate one
external response with a zero command. In an application send the complete
frame to the RTC and copy its reply into the command buffer before adoption.

~~~julia
using AdaptiveOpticsSim, AdaptiveOpticsSim.AlgorithmGraphs
using YAML

include(pkgdir(AdaptiveOpticsSim, "examples", "support", "hil_reference_systems.jl"))
definition = load_algorithm_graph(
    HILReferenceSystems.graph_path(:shack_hartmann);
    bindings=(;
        dm_command=zeros(Float32, 25),
        uncompensated_opd=zeros(Float32, 64, 64),
        dm_actuator_coordinates=HILReferenceSystems.actuator_coordinates(Float32),
    ),
)
graph = prepare_algorithm_graph(definition)
boundary = prepare_graph_hil_boundary(
    graph;
    command_input=:dm_command,
    frame_output=:wfs_frame,
)

sequence = step_hil_frame!(boundary)
frame = hil_frame_buffer(boundary)
@assert size(frame) == (64, 64)
fill!(hil_command_buffer(boundary), 0f0)
adopt_hil_command!(boundary, sequence)
~~~

The boundary validates finite complete commands, enforces sequence matching, and
keeps host exchange buffers distinct from graph-owned arrays. An external
application owns transport and pacing.

A graph with several DMs may expose one structured or packed command input if
that is the declared RTC contract. Preserve the semantic command map and units;
flat-buffer adjacency does not imply that the physical optics are one device.

## Recipe 7: Mixed Fidelity And Rates

Use direct Julia composition when optical paths or acquisitions run at different
rates. The application can combine:

- NGS and LGS paths in different directions
- WFS and science-camera cadences
- native and Proper-backed optical paths
- full optical and explicitly named reduced-order providers
- row-time rolling-shutter samples

Keep one writer for each path, detector, controller, and RNG state. Publish only
complete products. Fidelity and buffer shape should be fixed for a prepared run;
re-prepare to change them.

A version 1 `AlgorithmGraphs` graph is single-rate. Several separately prepared
graphs may be stepped by application code at explicit model times, but the
application then owns their synchronization and shared-state rules.

## Recipe 8: GPU-Resident Work

Choose a backend and exact device when constructing the scientific storage:

~~~julia
import CUDA
using AdaptiveOpticsSim.Backends
using AdaptiveOpticsSim.Optics

gpu_backend = CUDABackend()
telescope_gpu = Telescope(
    resolution=128,
    diameter=8.0f0,
    central_obstruction=0.1f0,
    T=Float32,
    backend=gpu_backend,
)
pupil_gpu = PupilFunction(telescope_gpu; T=Float32, backend=gpu_backend)
target = compute_device(opd_map(pupil_gpu))
~~~

Prepare covered graph nodes with `prepare_algorithm_graph(definition; target)`.
Every graph input and parameter must already use native storage on that exact
target. There is no implicit CPU fallback or mixed-device copy.

For a CPU RTC, `PreparedGraphHILBoundary` performs explicit complete-frame and
complete-command copies between the device graph and host exchange arrays.

## Recipe 9: Coronagraph Propagation

### Sampled optical elements and an ideal null

Use a `SampledTransmissionPlan` to apply an apodizer, binary shaped pupil,
or apodizing phase plate on the declared field grid. Supply the amplitude
or complex transmission in array axis order. An amplitude plus an OPD map
models a phase plate at each wavelength.

```julia
using AdaptiveOpticsSim.Optics

# pupil_field, reference and design_opd_m share one sampled pupil grid.
apodizer = Optics.SampledTransmissionPlan(pupil_field, design_amplitude;
    opd_m=design_opd_m)
camera = prepare_optical_train(pupil_field, apodizer, FraunhoferPropagation)
image = IntensityMap(pupil_field, camera)
propagate!(image, pupil_field, camera)

# Ideal on-axis rejection for a declared complex reference pupil.
ideal = Optics.PerfectCoronagraphPlan(pupil_field, reference)
ideal_camera = prepare_optical_train(pupil_field, ideal, FraunhoferPropagation)
ideal_image = IntensityMap(pupil_field, ideal_camera)
propagate!(ideal_image, pupil_field, ideal_camera)
```

The ideal model subtracts the projection onto the reference pupil, including
its complex amplitude and phase. This is a validation model for coherent
fields. An extended source uses independent tilted pupil fields with their
intensities combined by source weight.

### Lyot relay with an occulting disk

Prepare a compact focal quadrature for a mask with a known uniform exterior.
Here `diameter_m` is the entrance pupil diameter and `wavelength_m` is the
field's monochromatic wavelength, both in metres. The occulting disk is
2 λ/D in radius at this wavelength.

```julia
angle = wavelength_m / diameter_m
mask_grid = Optics.MatrixFourierPlan(pupil_field; dimensions=(81, 81),
    sampling=(angle / 16, angle / 16))
occulter = CircularOcculter(2angle)
lyot = Optics.LyotCoronagraphPlan(mask_grid, occulter;
    apodizer=design_amplitude, lyot_stop=sampled_stop, supersampling=5)
camera = prepare_optical_train(pupil_field, lyot, FraunhoferPropagation)
image = IntensityMap(pupil_field, camera)
propagate!(image, pupil_field, camera)
```

The post-stop Lyot field uses the input pupil coordinates. Sample the
stop on that grid with any pupil shear or rotation already applied. For
broadband studies, hold physical mask angles fixed and prepare one relay
per wavelength. Change a phase step by supplying its OPD in metres, or a
scalar vortex relief by supplying its design wavelength. Combine detected
intensity by spectral and source weights. Propagate an off-axis source
with its physical pupil tilt.

A sampled focal mask accepts real amplitude or complex transmission and
an explicit exterior transmission. Unity exterior propagates only the
mask's departure from unity and adds the original apodized field. An
opaque exterior, such as a shaped-pupil coronagraph's focal aperture, uses
zero. Each ray and pupil reference surface in a detailed instrument
prescription still belongs to that prescription.

Extended phase masks require a focal grid wide enough to capture the
scattered field. To refine a vortex center, supply a tuple of relay plans
and one pair of angular transition radii per refinement. Check accuracy
by increasing the focal extent, decreasing the pupil pitch and decreasing
the finest angular pitch independently. Four-quadrant masks also need
sufficient sampling along the full quadrant boundaries. Do not infer a
physical contrast floor from leakage on one numerical grid.

### Detailed prescriptions with Proper.jl

Detailed coronagraph propagation belongs at an optional prepared external-
optics seam. A typical composition:

1. form the corrected, path-specific pupil field in AdaptiveOpticsSim.jl
2. pass a typed caller-owned field and immutable prescription parameters to a
   prepared Proper.jl context
3. return a declared photon-arrival-rate `IntensityMap`
4. apply the ordinary detector acquisition path

See
[`examples/support/proper_hil_coronagraph_common.jl`](../examples/support/proper_hil_coronagraph_common.jl)
and [`proper-integration-guide.md`](proper-integration-guide.md). NCPA and
path-specific static surfaces are applied on the branch where they physically
occur.

## Polarized imaging and fiber coupling

Use a `JonesField` when a coherent field has separate transverse x/y
amplitudes. Allocate it from a scalar `ElectricField` prototype, then set the
illumination with `polarize!(vector, scalar, JonesVector(ex, ey))`. Use
`JonesEnsemble(scalar)` and a `StokesVector` or `CoherencyMatrix` for
partially polarized illumination with a shared spatial field. Their two
coherent modes can propagate through the same prepared train. Detector
intensity and the measured Stokes components add across modes in power.

Near either polarization axis, rounding I and Q can obscure the weaker
component in (I − |Q|)/2. For nonzero cross coherence the conversion uses
U and V to recover the coherent power, retaining any incoherent excess
resolved beyond the rounding uncertainty of I and Q. Supply a coherency
matrix directly to specify a smaller incoherent component.

`prepare_vector_propagation(input, stages...)` accepts scalar propagation
stages, constant Jones matrices and sampled `JonesMap` stages. A function of
the preceding scalar prototype can build a sampled stage on its correct
plane. Use `vector_vortex` on a focal grid and
`vector_apodizing_phase_plate` on a pupil grid. The latter takes the desired
geometric phase in radians and assigns opposite phase signs to the two
converted circular components. Rebuild the wavelength-specific maps using
the actual retardance for each wavelength before taking a weighted sum of
detected intensities. A supplied `JonesMap` can also describe measured pupil
transmission. See the published [vector vortex](https://arxiv.org/abs/0912.0311)
and [vector apodizing phase plate](https://arxiv.org/abs/2104.11211)
formulations.

```julia
input = polarize!(JonesEnsemble(pupil_field), pupil_field, StokesVector(1, 0, 0, 0))
plate = x -> vector_apodizing_phase_plate(x, phase_rad; retardance_rad=pi)
train = prepare_vector_propagation(input, plate, focal_propagation)
result = propagate!(train)
image = Optics.intensity!(IntensityMap(result), result)
```

For a fiber face, prepare the overlap from a monochromatic focal-plane field
with `prepare_fiber_coupling`. `GaussianFiberMode` specifies the 1/e
amplitude radius and a center in metres. Supply `focal_length_m` when the
focal coordinates are angular. `StepIndexFiber` builds a weak-guidance LP
basis from a circular core radius and the refractive indices at the modeled
wavelength. The radial LP solutions are in ascending azimuthal and radial
order. Cosine then sine are the channels for each positive azimuthal order.

```julia
receiver = GaussianFiberMode(4.2e-6; center_m=(0.0, 0.0))
injection = prepare_fiber_coupling(result, receiver; focal_length_m=0.4)
coherent_modes = couple!(injection)
port_power = modal_power!(zeros(Float64, 1), coherent_modes)
```

`couple!` retains complex amplitudes by port and Cartesian polarization.
An incoherent field ensemble returns separate complex products for
each mode. `modal_power!` adds their powers. Use per-port results for a
`FiberArray` whose face modes overlap. A `PhotonicLantern` takes an
orthogonal entrance basis and a passive complex port transfer. Supply
wavelength-specific measured transfers where available.

Mode normalization uses the represented quadrature. Increase the grid
extent and resolution to capture the cladding field and confirm orthogonality
before interpreting absolute throughput. Supply fiber modes as point values
in every case. For the incident field, point samples require explicit
weights and cell amplitudes already include their square roots. At high numerical aperture, longitudinal fields and coupling
between guided vector modes require a different physical model. See the
[weak-guidance LP eigenproblem](https://doi.org/10.1364/AO.10.002252),
[lantern mode conversion](https://arxiv.org/abs/1503.02837), and
[vortex fiber nulling](https://arxiv.org/abs/1809.06483).

The [vector vortex and fiber example](../examples/integrations/vector_vortex_and_fiber.jl)
runs a three-wavelength charge-2 Lyot experiment and a two-layer seeded AO
residual replay feeding a scalar Lyot camera, a Gaussian receiver and two
vortex-nulling receivers. The scalar camera reports 3–5 λ/D mean contrast
relative to the quiet on-axis PSF through the same stop. Its vector
coronagraph uses finite focal Fourier quadrature with a sampled Lyot stop.
The `vector-optics` CPU selector compares complex samples and power with
matched HCIPy fields and independently checks Malus's law, retardance
leakage, Gaussian overlaps and LP core boundary matching. The example
reports optical throughputs in dimensionless units.

## Choosing The Entry Surface

Use:

- subsystem functions for optical, detector, calibration, or controller studies
- an explicit Julia loop for independent sweeps or generated, multi-rate,
  conditional, or sub-frame models
- `AlgorithmGraphs` for a static single-rate complete-frame graph
- `PreparedGraphHILBoundary` for external-RTC frame/command lockstep

See [`runtime-dataflow.md`](runtime-dataflow.md) for graph ownership and
execution order.

## Complex-field derivatives at a selected plane

Start with a monochromatic `ElectricField` whose incident samples include
the operating aberration. For a disturbance after a relay, propagate the
prefix first. Use the resulting field and the remaining complex-linear
train. Keep coefficient units and column order unchanged across wavelengths.

```julia
using AdaptiveOpticsSim.Optics
plan = Optics.MatrixFourierPlan(field; dimensions=(41, 37),
    sampling=(1e-7, 1e-7), center=(2e-6, 0.0))
suffix = Optics.MatrixFourierPropagation(field, plan)
owner = Optics.prepare_field_response(field, suffix, Optics.OPDPerturbation)
direction = ElectricField(owner)
Optics.field_response!(direction, owner, opd_change_m)
result = Optics.linearize(owner, modes; max_bytes=64 * 1024^2)
J = similar(result.response, real(eltype(result.response)))
Optics.intensity_jacobian!(J, result)
```

Each column in `modes` is one vectorized sampled shape in the incident
grid. Use one owner for each wavelength and re-prepare after changing the
operating point. For real coefficients c, E ≈ E₀ + Gc and the intensity
derivative is 2 Re(conj(E₀)G). At a null retain |Gc|². This is the
quadratic part of a *linearized field* model. Away from a null, the field's
second derivative can contribute at the same order. Never differentiate a
power renormalization or detector by treating it as a linear field operator.

Use `PhasePerturbation` for radians, `FractionalAmplitude` for ΔA/A and
`AdditiveField` for a complex perturbation including its support. A mirror
displacement at normal incidence gives twice the optical path change per
metre compared with an OPD coefficient. `Optics.linearize(owner, dm)` uses
the calibrated OPD per applied command directly. Include clipping and
actuator health when calculating those applied commands. The pupil grid,
orientation and physical origin must match the calibrated mirror. Each
dense product owns its reference. The `max_bytes` limit applies to G only.
Retain a single prepared owner and use `field_response!` on individual
directions if a dense response would exceed the available memory.

Use the native FFT for its full dual grid. Matrix quadrature supports arbitrary
uniform angular crops, including subpixel offsets, with an axis factor
√(Δx Δθ/λ) exp(−2πixθ/λ). It integrates cell amplitudes by midpoint
quadrature, with no lens or carrier phase. `suffix'` is the weighted adjoint.
Its scratch is shared with `suffix`. Only a complete orthonormal grid gives a
unitary pair. With Proper loaded, `Optics.prepare_field_response(field, ctx,
Optics.PhasePerturbation; distance_m=z)` uses the same field contract for
Proper's fixed-sampling plane-to-plane drift with a compatible run context.

## Contrast and aperture throughput

For calibrated angular intensity maps on matching grids, retain absolute cell
power and the clear on-axis PSF. Select a fixed angular unit, even when
combining wavelengths. The host analysis accepts integrated pixels.
Explicitly export accelerator results first.

```julia
star = Optics.ContrastImage(stellar_image, clear_psf;
    incident_power=incident, diameter_m=D, wavelength_m=λ0)
curve = Optics.contrast_profile(star, 0.5:1:15.5)
hole = Optics.photometry(star; inner=3, outer=8, mask=dark_hole)
planet = Optics.ContrastImage(companion_image, clear_psf;
    incident_power=incident, diameter_m=D, wavelength_m=λ0)
core = Optics.photometry(planet; center=(5,0), outer=0.7, subsamples=16)
```

The examples assume equal illumination for the stellar, companion and clear
images. `hole.energy` is the sum over retained cells, `hole.contrast` is the
area-weighted mean divided by the sampled clear peak, and `core.throughput`
is the encircled power divided by incident power. A threshold on that last
quantity defines working angles via `Optics.working_angles`. Report the
aperture and threshold. A missing end means the sampling did not bracket it.
For a band, pass tuples of registered image maps, reference maps, incident
powers and spectral weights. Their weighted sums precede the peak and ratio.
Use the single-channel operation per wavelength for resolved results.
The SPIDERS experiment additionally reports masked to clear *crop* power at
the same pointing. Neither ratio accounts for noise or post-processing.

## Pairwise acquisition, control and error budgets

Use [the two-mirror and covariance examples](../examples/integrations/high_contrast/README.md)
with registered AOC 0.18.9 or later in the 0.18 series. AOS propagates the optics,
adopts each physical probe through the application callback and records
calibrated detector samples. AOC estimates the field and computes a
correction. The application applies the loop gain, enforces operational
constraints and owns the iteration schedule.

```julia
using AdaptiveOpticsSim.Calibration
observations = Calibration.pairwise_observations(expose!, apply!, operating,
    plus, minus; samples=size(G, 1))
pplus = G * (observations.positive_command .- observations.baseline)
pminus = G * (observations.negative_command .- observations.baseline)
```

Here each column of `plus` and `minus` is a requested signed increment.
The callback `apply!` takes an absolute command and returns the realized
setting. Allow the mirror to settle as needed. The function `expose!`
fills the selected sample vector after integration. Match G's units to
the commands and its row order to the measured spectral and spatial
samples. Use the actual settings even if a probe clipped. Check
`observations.restored_command` before resuming the experiment.

For a contrast budget, preserve the coefficient basis when giving G and
the residual covariance to AOC. A field with a nonzero mean needs both
the coherent term and the variance. A first-order field model can miss
a second-order contribution to intensity from a nonzero reference.
Compare with independent nonlinear draws before applying a tolerance
budget to a new pupil, spectral band or magnitude of disturbance.
