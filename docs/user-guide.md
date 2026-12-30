# User Guide

Status: active

AdaptiveOpticsSim.jl provides adaptive-optics physics, prepared numerical
operations, and a small complete-frame graph runtime. It supports direct Julia
workflows on CPU and covered CUDA/AMDGPU paths.

Follow the [installation instructions](../README.md#installation) to add General
and the project registry before resolving a released package or checkout.

## Choose A Composition Surface

Use direct Julia when the model has generated topology, multiple rates,
conditional execution, row-time optical sampling, or research-specific control
flow.

Use `AlgorithmGraphs` when the model is a static, single-rate sequence that
publishes complete frames. Graphs can be declared in Julia or in a versioned
YAML file.

Use `PreparedGraphHILBoundary` when an external RTC consumes each completed
simulated frame and returns one complete command for the next frame. An external
application owns transport and wall-clock pacing.

## Performance And Scientific Results

Execution optimizations preserve the authored optics, spectra, detector response,
coordinates, precision and calibration. Scientists use the same model inputs and
output quantities. Faster execution changes wall-clock cost, not the declared
simulation timestep or exposure duration. Compare fixed inputs, seeds and model
timestamps when checking results across implementations.

YAML remains the static authoring surface for graph topology, optical paths,
physical parameters and array bindings. Preparation reads those definitions and
selects reusable execution steps; it does not substitute a fixed instrument
pipeline. Changing topology, geometry or fixed bindings requires preparation
and graph capture again. Bound live DM and pupil inputs can change on replay.
An operation sequence that does not match an optimization continues through
the ordinary supported execution path.

The shared improvements have different scopes:

| Mechanism | Simulations that use it |
| --- | --- |
| Reuse of identical optical prefixes and continuations | Compiled optical-path programs on their supported CPU or accelerator backend. Reuse requires the same entrance binding, wavelength anchor and exact operation ancestry. |
| Prepared quadratic-phase factors | Callers of PROPER's fixed-geometry prepared PTP/WTS/STW transforms. The factors and kernels contain no instrument identity. |
| Recomputed spatial phases | Qualified CUDA device, shape and precision combinations. Other combinations retain cached factors. |

Shack–Hartmann, Pyramid and ordinary direct-image workflows have their own
executors. They continue to work and do not automatically receive a compiled-path
speedup. CPU execution does not require CUDA. A result on one GPU is not a
throughput guarantee for another system or simulation.

On CPU, choose [FFTW workers](extension-guide.md#cpu-fftw-workers)
before constructing any plans. For Pyramid sensors with several modulation
points, start with [parallel modulation](extension-guide.md#parallel-cpu-pyramid-modulation)
and one FFT thread. If memory limits the number of workers, include
threaded FFTs in the [joint search](extension-guide.md#joint-tuning-of-cpu-ffts-and-modulation).
The [tiled CPU path](extension-guide.md#choosing-the-final-inverse-block-width)
also selects a final inverse block width. It uses SIMD for the return
transpose on eligible ComplexF32 grids. Benchmark the complete simulation
with the intended CPU placement.

Compatible prepared paths can keep fields in raw FFT order across sampled
masks. A PTP immediately followed by Fourier resampling can also omit the
cancelling inverse/forward FFT pair. Phases, gains, centering and normalization
retain their mathematical positions. FFT cancellation changes floating-point
roundoff, so complex-field and intensity comparisons remain qualification gates.

Phase storage trades memory traffic against computation. Preparation selects the
qualified implementation; scientific model files contain no GPU tuning settings.
For the fitted SPIDERS comparison, the numerical acceptance gate checks changing
inputs and reset/replay against the retained arithmetic. Roundoff equivalence
within that gate does not imply identical bits for every model or backend.
Preserve package/model identities and validate the quantities used in a study.

Preparation and compilation are separate from warmed execution. A higher camera
rate also changes the wall-clock schedule seen by an external controller, so
camera-to-command latency, drops and closed-loop behavior need their own
validation. Faster optical propagation alone does not establish those results.

## Direct Optical Model

~~~julia
using AdaptiveOpticsSim
using AdaptiveOpticsSim.Optics
using AdaptiveOpticsSim.Atmospheres
using AdaptiveOpticsSim.WavefrontSensors

telescope = Telescope(
    resolution=32,
    diameter=8.0,
    central_obstruction=0.1,
)
source = Source(band=:I, magnitude=8.0)
pupil = PupilFunction(telescope)

atmosphere = MultiLayerAtmosphere(
    telescope;
    r0=0.15,
    reference_wavelength_m=500e-9,
    L0=25.0,
    fractional_cn2=[0.6, 0.4],
    wind_speed=[8.0, 12.0],
    wind_direction_deg=[0.0, 90.0],
    altitude=[0.0, 5000.0],
)

renderer = prepare_atmosphere_renderer(
    atmosphere,
    telescope,
    source,
)
rng = runtime_rng(1)
epoch = advance_by!(atmosphere, 1e-3; rng)
render_atmosphere!(pupil, renderer, atmosphere, epoch)

wfs = ShackHartmannWFS(
    telescope;
    n_lenslets=4,
    pixel_scale_arcsec=0.1,
    n_pix_subap=6,
)
photon_rate = photon_rate_map(wfs, pupil, source)
optics = shack_hartmann_optics(wfs, source)
prepared_optics = prepare_wfs_optics(optics, pupil, photon_rate)
form_wfs_optical_products!(photon_rate, pupil, prepared_optics)
~~~

The atmosphere owns evolving turbulence state. The renderer owns a prepared
direction mapping and writes the caller's pupil product. Rendering does not
advance time or consume RNG. `r0` is defined at `reference_wavelength_m`;
rendering converts the generated phase to wavelength-independent OPD in metres.

The Optics analysis quantities also work directly from the physical pupil and
its prepared single-monochromatic direct image:

~~~julia
science = prepare_direct_imaging(pupil, source; zero_padding=2)
science_rate = form_direct_image!(science) # physical photon-arrival rate
strehl = on_axis_strehl(pupil, wavelength(source))
reference_peak = diffraction_limited_peak(science)
science_values = intensity_values(science_rate)
normalized_psf = similar(science_values)
@. normalized_psf = science_values / reference_peak
~~~

The exact nominal-axis Strehl includes residual tip and tilt and uses the same
pupil amplitude as its zero-OPD reference. The diffraction-limited reference
peak is unsampled; an even-grid focal-plane pixel can miss the optical axis.
The separate dimensionless PSF does not change the physical photon-rate map.
These pure reductions do not advance the model. Select their analysis cadence
explicitly: GPU scalar-return reductions can synchronize and allocate scratch
storage and are outside allocation-bounded transport steps. Warmed dense CPU
calls require no heap allocation; this is not a GPU allocation claim.

## Closed-Loop AO And RTC Composition

AOS is the plant owner, not the in-process RTC owner. For the maintained
Shack–Hartmann closed-loop composition or Pyramid plant-to-command composition,
use the [AOS plant/FGA RTC fixture](../examples/integrations/filter_graph_algorithms/).
It keeps physical response and complete PDM-command application in AOS, while
FilterGraphAlgorithms and FilterGraphs own reconstruction, controller state,
frame delay, and VDM/PDM routing. The Pyramid S4 fixture qualifies the
complete-frame estimator and command boundary; it does not feed that command
back into the plant.

Bi-O-edge, Zernike, and Curvature physical optics and complete acquisition are
maintained in AOS, while FilterGraphAlgorithms and FilterGraphs
provide their calibrated estimation and RTC processing.
AOS supplies LiFT physical forward prediction and its analytic Jacobian
callback. Use the registered `AdaptiveOpticsCalibration.PhaseRetrieval` direct
API for inverse policies, solves, products, and diagnostics.

## Detector Acquisition

~~~julia
using AdaptiveOpticsSim.Detectors

detector = Detector(
    noise=NoisePhotonReadout(2.0),
    full_well=30_000.0,
    bits=12,
    output_type=UInt16,
)

detector_rng = runtime_rng(2)
observation = WFSObservation(
    similar(intensity_values(photon_rate), UInt16);
    units=:adu,
    layout=:lenslet_mosaic,
)
acquisition = prepare_wfs_acquisition(
    detector,
    photon_rate,
    observation;
    source,
)
acquire_wfs_observation!(
    observation,
    photon_rate,
    acquisition,
    detector_rng,
)
frame = observation_storage(observation)
~~~

Set `bits` and `full_well` to digitize a frame. With the default
`output_type=nothing`, `capture!` rounds to nearest with ties to even and
returns the smallest unsigned integer type that holds codes from 0 through
`2^bits - 1`. A 14-bit frame uses `UInt16` and saturates at 16383. Omit `bits`
for an unscaled floating frame, or request an explicit floating
`output_type` to keep fractional samples on the ADC scale.

The detector computes in its working precision. Wide integer readouts retain
the exact upper rail, but adjacent codes can be indistinguishable. Floating
stacks carrying integer codes must represent the full range. Use an integer
destination for wider `capture_stack!` results.

For staged WFS models, keep optical formation, detector acquisition, and any
external measurement estimation separate:

1. `form_wfs_optical_products!`
2. `acquire_wfs_observation!`
3. pass the complete observation to its maintained estimator owner

For Shack–Hartmann and Pyramid operation, step 3 belongs to
FilterGraphAlgorithms. AOS retains no detector-frame-to-slope convenience
path for either family. For Bi-O-edge, Zernike, and Curvature, step 3 belongs to
FilterGraphAlgorithms. LiFT uses its physical forward model and
analytic Jacobian callback with the `AdaptiveOpticsCalibration.PhaseRetrieval`
direct inverse API; it is not a detector-slope convention.

Pyramid pupil-image registration can include fractional optical displacements:

```julia
using AdaptiveOpticsSim.Optics, AdaptiveOpticsSim.WavefrontSensors
telescope = Telescope(resolution=480, diameter=1.22)
sensor = PyramidWFS(telescope; pupil_samples=30,
    pupil_shift_x_pixels=(0.25, -0.15, 0.10, -0.20),
    pupil_shift_y_pixels=(0.10, 0.20, -0.25, -0.05))
```

The four entries follow the existing q1–q4 face order. A scalar applies to all
four faces. Values are in native detector pixels before binning and change the
focal-plane phase mask before diffraction and detector integration. The
`pyramid_rate_node` constructor and `pyramid_rate_f32` YAML configuration accept
the same two parameters; YAML accepts scalars or four-element arrays. Zero is
the default. These are fixed construction values: prepare a new sensor or graph
when changing them, and acquire calibration responses with that optical model.

Arbitrary four-face errors use the same physical pupil-tilt propagation as
paired shifts. AOC accepts the resulting complex mask, complete camera images
and measured responses through its existing interfaces.

Lardière et al., *Specifications, Procurement and Testing of the TMT-NFIRAOS
Double-Pyramid Prisms*, §§5.3–5.4, motivates subpixel pupil-placement tolerance
studies. Its Zemax sensitivities and prism prescription apply to NFIRAOS;
instrument-specific measured displacements should set the values for Copper.
These effective phase-mask offsets do not specify glass dispersion or finite
prism-tip geometry.

## Complete-Frame Algorithm Graphs

A graph definition contains a concrete tuple of nodes, graph inputs/outputs,
same-frame links, explicit delayed links, and startup ndarray parameters.
Preparation validates every port and binds exact storage.

The maintained AOS graph surface composes optical and detector plant nodes.
The complete in-process RTC graph is maintained by FGA and FilterGraphs; see the
[AOS plant/FGA RTC fixture](../examples/integrations/filter_graph_algorithms/)
for calibration, reconstruction, control, controller-to-VDM, VDM-to-PDM, and
PDM conditioning.

Use a delayed link when a plant graph needs an explicit previous-frame value.
Preparation orders nodes by their direct dependencies, choosing the earliest
declared ready node at each step. Direct links cannot form a cycle. RTC feedback
composition is maintained by FGA and FilterGraphs in the linked integration fixture.

For a GPU-resident application that has independent CPU work before it needs
the frame, split submission from completion. Here `graph` is already
prepared and the application supplies `do_independent_cpu_work`.

~~~julia
ticket = step_graph_async!(graph)
do_independent_cpu_work()
wait_graph_step!(ticket)
frame = graph_output(graph, :wfs_frame)  # for the sensor graph below
~~~

One graph permits only one pending frame. Its inputs, outputs, node state,
workspaces, delayed values, and RNG state remain owned by that frame until
`wait_graph_step!` returns. Use separate prepared graphs for genuinely
independent concurrent work. The lockstep HIL API already waits at its required
host-visible frame boundary.

## YAML Graphs

Add YAML.jl to your application environment with `Pkg.add("YAML")` and
load it to activate file parsing. This example uses a noiseless reference
plant shipped with the package. Its mirror has 25 actuators on a 5 × 5
grid in normalized pupil coordinates, with x varying fastest.

~~~julia
using AdaptiveOpticsSim, AdaptiveOpticsSim.AlgorithmGraphs
using YAML

include(pkgdir(AdaptiveOpticsSim, "examples", "support", "hil_reference_systems.jl"))
sensor_kind = :shack_hartmann
bindings = (
    dm_command=zeros(Float32, 25),
    uncompensated_opd=zeros(Float32, 64, 64),
    dm_actuator_coordinates=HILReferenceSystems.actuator_coordinates(Float32),
)
definition = load_algorithm_graph(
    HILReferenceSystems.graph_path(sensor_kind);
    bindings,
)
graph = prepare_algorithm_graph(definition)
step_graph!(graph)
frame = graph_output(graph, :wfs_frame)
expected_size = sensor_kind == :pyramid ? (36, 36) : (64, 64)
@assert size(frame) == expected_size
reset_graph!(graph)
~~~

Set `sensor_kind = :pyramid` for the 36 × 36 Pyramid frame. The
Shack–Hartmann frame is 64 × 64. Both fixtures use the same input and
actuator bindings. Lenslet masks,
reference signals and estimator order belong to the RTC integration.

Graph files embed scalar configuration but not large calibration arrays or
arbitrary filenames. `bindings` supplies caller-owned inputs, delayed initial
values, and large ndarray parameters by stable name.

Maintained package-level reference examples include:

- `examples/graphs/shack_hartmann_hil_reference.yaml`
- `examples/graphs/pyramid_hil_reference.yaml`

Instrument definitions, calibration inputs, and operational acceptance tests
belong with the instrument definitions. REVOLT Classic and Copper are
maintained in
`adaptive-optics-simulations`.

## External RTC Lockstep

Use the prepared graph above. The application supplies the loop condition
`running` and the transport callbacks `send_frame` and `receive_command!`.
For a self-contained single exchange, see the [cookbook](model-cookbook.md#recipe-6-external-rtc-lockstep).

~~~julia
boundary = prepare_graph_hil_boundary(
    graph;
    command_input=:dm_command,
    frame_output=:wfs_frame,
)

while running
    sequence = step_hil_frame!(boundary)
    send_frame(sequence, hil_frame_buffer(boundary))

    receive_command!(
        hil_command_buffer(boundary),
        sequence,
    )
    adopt_hil_command!(boundary, sequence)
end
~~~

The first frame uses the command present at preparation. Before the next frame,
adopt a finite same-sequence command or call `discard_hil_command!(boundary, sequence)`
to keep the active command for the next frame. Transport code owns the decision
to discard a response.

For GPU graphs, graph arrays remain device-resident and the HIL boundary makes
the completed frame/device-command copies explicit through ordinary host
`Array` buffers.

## Use AOS With pyRTC

The maintained pyRTC integration is a Linux, CPU-shared-memory validation path.
AdaptiveOpticsSim runs the optical plant in Julia. A separate Python process
runs pyRTC's actual `SlopesProcess` and `Loop`, consumes complete detector
frames, and returns complete deformable-mirror commands. No camera or
deformable-mirror hardware is required for the reference systems.

The short validated references are controlled, noiseless, 25-command systems:

- a 64-by-64 Shack–Hartmann detector frame with 104 pyRTC signals
- a 36-by-36 Pyramid detector frame with 344 pyRTC signals

These reference systems establish transport, calibration, and closed-loop
behavior without depending on unavailable instrument calibration. They are not
instrument models. The REVOLT packages apply the same generic graph and SHM
interfaces to their own detector, WFS, command geometry, calibration, viewer,
and pyRTC validation surfaces.

### Obtain And Install The Software

Install Git, Python, and [Julia 1.13 or newer](https://julialang.org/downloads/).
pyRTC currently supports Python 3.9 through 3.13; use a dedicated virtual
environment. Clone AOS into one working directory:

~~~sh
mkdir aos-pyrtc-work
cd aos-pyrtc-work
export AO_HIL_ROOT="$PWD"

git clone https://github.com/DarrylGamroth/AdaptiveOpticsSim.jl.git

python3 -m venv "$AO_HIL_ROOT/.venv"
"$AO_HIL_ROOT/.venv/bin/python" -m pip install --upgrade pip
"$AO_HIL_ROOT/.venv/bin/python" -m pip install -r \
  "$AO_HIL_ROOT/AdaptiveOpticsSim.jl/examples/integrations/pyrtc/requirements.txt"
~~~

The pyRTC
[`requirements.txt`](../examples/integrations/pyrtc/requirements.txt) file
installs the tested revision directly from the official
[pyRTC GitHub repository](https://github.com/jacotay7/pyRTC). A separate local
pyRTC checkout is not required.

Enter the AOS checkout and select the same Python interpreter for the native
worker and the optional PythonCall oracle:

~~~sh
cd "$AO_HIL_ROOT/AdaptiveOpticsSim.jl"
export PYRTC_PYTHON="$AO_HIL_ROOT/.venv/bin/python"
export JULIA_PYTHONCALL_EXE="$PYRTC_PYTHON"

julia --startup-file=no -e 'using Pkg; Pkg.Registry.add("General"); Pkg.Registry.add(Pkg.RegistrySpec(url="https://github.com/DarrylGamroth/PackageRegistry.git"))'
julia --project=. --startup-file=no \
  -e 'using Pkg; Pkg.instantiate(); using AdaptiveOpticsSim'
julia --project=examples/integrations/pyrtc --startup-file=no \
  -e 'using Pkg; Pkg.instantiate()'
~~~

Re-export `PYRTC_PYTHON` and `JULIA_PYTHONCALL_EXE` after opening a new shell.

### Verify Shared-Memory Compatibility

Run the short interoperability suite first:

~~~sh
julia --project=examples/integrations/pyrtc --startup-file=no \
  examples/integrations/pyrtc/runtests.jl
~~~

This checks Julia-to-pyRTC and pyRTC-to-Julia vectors and matrices, NumPy C
order, metadata admission, segment ownership, cleanup, and zero warmed Julia
heap allocation for immediate publication and reads. A passing command exits
with status zero and prints passing test summaries.

The integration uses pyRTC's conventional `wfs`, `signal`, `signal2D`, and
`wfc` shared-memory names. Stop another pyRTC session before running it. The
launcher refuses to reuse an occupied name.

### Run The Closed-Loop Systems

Run the Shack–Hartmann and Pyramid systems against a separate pyRTC process:

~~~sh
julia --project=examples/integrations/pyrtc --startup-file=no \
  examples/integrations/pyrtc/run_process_reference_matrix.jl
~~~

Each run performs push-pull calibration, verifies that the interaction matrix
has rank 25, installs the matrix in pyRTC, injects a known static disturbance,
and requires the returned command to close the AOS optical loop. It then uses
the same measured matrix with a deterministic, evolving four-layer atmosphere
and requires the corrected 750 nm on-axis Strehl ratio to exceed both the
open-loop result and an absolute acceptance floor. The command prints the
interaction condition, static-disturbance convergence and command error, and
the mean open-loop and corrected atmospheric Strehl ratios for both sensors.

Run the same systems as assertions in the optional integration-test matrix:

~~~sh
AOS_PYRTC_PROCESS_TESTS=1 \
  julia --project=examples/integrations/pyrtc --startup-file=no \
  examples/integrations/pyrtc/runtests.jl
~~~

For debugging, `run_reference_matrix.jl` provides an in-process PythonCall
oracle. The separate-process runner above is the representative native Julia
shared-memory path.

The downstream REVOLT packages contain their own pinned pyRTC environments,
opt-in process tests, calibration policies, and scientist-facing run
instructions. AOS does not duplicate those instrument acceptance gates.

### View The Live Optical Loop

The integration environment installs pyRTC's optional Qt viewer. From a local
graphical session or an X11/Wayland-forwarded shell, run a paced Pyramid
demonstration and open a live eight-panel mosaic with:

~~~sh
julia --project=examples/integrations/pyrtc --startup-file=no \
  examples/integrations/pyrtc/run_process_viewer_demo.jl pyramid 60 10
~~~

Use `shack_hartmann` in place of `pyramid` for the Shack–Hartmann reference
system. The final two arguments are the run duration in seconds and requested
frame rate. The demo opens the official `pyrtc-view` application and displays:

- the complete AOS detector frame in `wfs`
- pyRTC's `signal2D` slope product
- the current pyRTC command in `wfc2D` as a 5-by-5 reference-system grid
- AOS uncompensated, deformable-mirror, and residual pupil OPD maps
- diffraction-limited-normalized open-loop and corrected 750 nm science PSFs

The console reports pupil-supported, piston-removed open-loop and residual OPD
RMS, the open-loop and corrected on-axis Strehl ratios, and command RMS. The
PSF normalization uses the exact unsampled diffraction-limited peak; the
Strehl calculation uses the coherent on-axis pupil sum and therefore includes
image motion from residual tip and tilt.

The viewer polls at half the requested wall-clock demonstration rate, so each
normal refresh interval spans two graph periods. This avoids pyRTC's transient
`PAUSED` label between frames without altering graph ordering or RTC command
adoption. The compact reference graphs advance atmosphere model time by 1 ms
per frame. The lower wall-clock rate intentionally slows the modeled loop for
inspection.

The reference graphs evolve the maintained four-layer reference atmosphere;
they do not substitute a deformable-mirror-shaped synthetic disturbance. Close
the viewer window to stop the demonstration before its requested duration.

### Adapt A Scientific Graph

A graph used with pyRTC needs one complete detector-frame output and one
complete command input bound through `PreparedGraphHILBoundary`. Keep the
scientific algorithms and graph independent of pyRTC. The application adapter
then performs one ordered exchange:

1. Step the graph and obtain its frame sequence.
2. Publish the complete host frame to `wfs`.
3. Let pyRTC publish `signal` and the next command to `wfc`.
4. Read the complete command into `hil_command_buffer(boundary)`.
5. Adopt it with the same AOS frame sequence before stepping again.

Use
[`pyrtc_process_hil.jl`](../examples/integrations/pyrtc/pyrtc_process_hil.jl)
as the executable reference for stream creation, process lifecycle,
interaction-matrix calibration, and command adoption. Use
[`pyrtc_shared_memory.jl`](../examples/integrations/pyrtc/pyrtc_shared_memory.jl)
directly only when implementing another application adapter.

The current shared-memory layout has one overwriteable slot. It is valid for
the demonstrated one-producer, one-outstanding-frame lockstep exchange. It is
not a free-running asynchronous transport, a deadline guarantee, or a dropped-
frame policy. AOS GPU graphs can copy their completed frames through the host
HIL boundary, but the GPU-to-CPU pyRTC composition has not yet been qualified.
See [`runtime-dataflow.md`](runtime-dataflow.md) for the protocol and ownership
details.

## Model Time

`ModelTimestamp` and `ModelDuration` use exact integer nanoseconds.
`PeriodicSchedule` and the model-time drivers provide deterministic frame
coordinates:

~~~julia
driver = FixedStepModelTimeDriver(
    PeriodicSchedule(ModelDuration(1_000_000)),
)
timestamp = step_graph_at!(graph, driver)
~~~

Model time is not host execution time. An application may pace these steps
against a clock without changing the graph's scientific timestamps.

## Rolling Shutters And Sub-Frame Optics

Use `prepare_rolling_exposure` in direct Julia on the CPU when the scene
changes during a CMOS exposure. This example sweeps an interference pattern
across the detector by changing the relative phase of two pupil samples.

~~~julia
using AdaptiveOpticsSim.Optics, AdaptiveOpticsSim.Detectors

pupil = zeros(ComplexF64, 32, 32)
metadata = OpticalPlaneMetadata(PupilPlane(), pupil;
    coordinate_domain=MetricCoordinates(), sampling=(0.01, 0.01),
    spectral=MonochromaticChannel(650e-9), normalization=PhotonRateNormalization(),
    spatial_measure=CellIntegratedMeasure(), coherence=CoherentFieldCombination())
field = ElectricField(metadata, pupil)
camera = FraunhoferPropagation(field)
image = IntensityMap(field, camera)
shutter = RollingShutter(0.001; row_group_size=4)
qe = Detectors.SampledQuantumEfficiency([600e-9, 700e-9], [0.9, 0.7])
detector = Detector(; sensor=CMOSSensor(timing_model=shutter),
    exposure_duration=0.004, qe, noise=NoiseNone(),
    response_model=NullFrameResponse())
acquisition = prepare_detector_acquisition(detector, image)
exposure = prepare_rolling_exposure(acquisition; samples_per_interval=2)

frame_start_s = 0.0
pupil[16, 16] = 1000
frame = capture!(exposure) do rate, offset_s
    t = frame_start_s + offset_s
    pupil[18, 19] = 1000 * cispi(2 * 80 * t)
    propagate!(rate, field, camera)
end
~~~

The illustrative efficiency curve gives 0.8 at 650 nm by linear
interpolation. Supply wavelengths in metres. Beyond the sampled range
the efficiency defaults to zero. For light already integrated over a
band, supply a scalar efficiency weighted for that spectrum instead.

Group zero exposes over [0, 4) ms, group one over [1, 5) ms and the last
over [7, 11) ms. With `exposure_mode=GlobalResetExposure()` all groups open
at zero and keep those same closing times. Groups refer to rows after
spatial sampling and binning, before any readout window.

Each change in the exposed rows starts a new interval. The example evaluates
the optical path twice per active interval at its subinterval midpoints.
This takes 22 propagations for the frame. All open groups share each sample.
Increase `samples_per_interval` until the measured signal converges. Short
pulses or abrupt command changes can fall between midpoints. If the exact
interval averages are known, supply them with `InPlaceExposureFrameSource`.
The existing `InPlaceFrameSource` samples each group at its start.

Write the complete instantaneous rate into the supplied matrix on each
call. AOS applies spatial response before selecting rows, integrates with
the prepared radiometry and draws noise once per frame. Offsets are seconds
relative to the start of each capture. Advance a stateful optical model by
the elapsed time between samples, including idle gaps, and supply the next
frame's start time yourself. The returned frame is borrowed. Copy it before
reusing the detector if you need to keep it. A failed optical callback leaves
the previous frame intact, but the application must restore its own optics
before retrying. Static YAML graphs continue to exchange complete frames.

## GPU Execution

Prepare the graph for one exact target:

~~~julia
using AdaptiveOpticsSim.Backends

target = compute_device(device_array)
graph = prepare_algorithm_graph(definition; target)
~~~

Every bound graph array must already use native storage on that target. There is
no hidden transfer or CPU fallback. Only nodes whose algorithms support the
selected backend can be prepared.

## Proper.jl

Proper.jl remains optional. Use it directly between explicit optical products or
wrap one prepared prescription in an application-specific graph node. See
[`proper-integration-guide.md`](proper-integration-guide.md).

## Next Reading

- [`model-cookbook.md`](model-cookbook.md) for task-oriented recipes
- [`runtime-dataflow.md`](runtime-dataflow.md) for graph and ownership details
- [`api-reference.md`](api-reference.md) for module navigation
- [`supported-production-surfaces.md`](supported-production-surfaces.md) for
  qualified scope
- `examples/tutorials/` for runnable examples
