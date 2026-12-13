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
formation and acquisition, then registered FilterGraphAlgorithms for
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
FilterGraphAlgorithms/JuliaFilterGraph owns reconstruction, controller state,
frame delay, and VDM/PDM routing; AdaptiveOpticsCalibration owns reusable
inverse products.

The legacy AOS closed-loop examples are retired. A complete Pyramid feedback
loop, and Bi-O-edge, Zernike, and Curvature RTC composition, must be defined and
accepted by the downstream package that owns the assembled system. Bi-O-edge
and Zernike use registered FGA estimators; Curvature uses the registered FGA
paired-image or paired-channel estimator. AOS is not the RTC owner. The
combined Subaru AO188/AO3k plant/RTC
model is likewise retired from AOS pending its downstream instrument-package
home.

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

Prepare a static sensor graph and bind its complete command input and detector
frame output:

~~~julia
using AdaptiveOpticsSim.AlgorithmGraphs
using YAML

definition = load_algorithm_graph(
    "examples/graphs/shack_hartmann_hil_reference.yaml";
    bindings=(;
        dm_command=zeros(Float32, 25),
        uncompensated_opd=zeros(Float32, 64, 64),
        dm_actuator_coordinates,
        valid_subapertures,
        reference_signal,
        lenslet_order,
    ),
)
graph = prepare_algorithm_graph(definition)
boundary = prepare_graph_hil_boundary(
    graph;
    command_input=:dm_command,
    frame_output=:wfs_frame,
)

sequence = step_hil_frame!(boundary)
send_frame(sequence, hil_frame_buffer(boundary))
receive_command!(hil_command_buffer(boundary), sequence)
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

backend = CUDABackend()
telescope_gpu = Telescope(
    resolution=128,
    diameter=8.0f0,
    central_obstruction=0.1f0,
    T=Float32,
    backend=backend,
)
pupil_gpu = PupilFunction(telescope_gpu; T=Float32, backend=backend)
target = compute_device(opd_map(pupil_gpu))
~~~

Prepare covered graph nodes with `prepare_algorithm_graph(definition; target)`.
Every graph input and parameter must already use native storage on that exact
target. There is no implicit CPU fallback or mixed-device copy.

For a CPU RTC, `PreparedGraphHILBoundary` performs explicit complete-frame and
complete-command copies between the device graph and host exchange arrays.

## Recipe 9: External Coronagraph Model With Proper.jl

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
before interpreting absolute throughput. Point samples require explicit
weights. Cell amplitudes must already include the square root of the same
weights. At high numerical aperture, longitudinal fields and coupling
between guided vector modes require a different physical model. See the
[weak-guidance LP eigenproblem](https://doi.org/10.1364/AO.10.002252),
[lantern mode conversion](https://arxiv.org/abs/1503.02837), and
[vortex fiber nulling](https://arxiv.org/abs/1809.06483).

The [vector vortex and fiber example](../examples/integrations/vector_vortex_and_fiber.jl)
runs a three-wavelength charge-2 Lyot experiment and a two-layer seeded AO
residual replay feeding Gaussian and vortex-nulling receivers. Its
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
