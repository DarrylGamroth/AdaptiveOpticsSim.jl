# AdaptiveOpticsSim.jl

[![CPU Validation](https://github.com/DarrylGamroth/AdaptiveOpticsSim.jl/actions/workflows/cpu-validation.yml/badge.svg)](https://github.com/DarrylGamroth/AdaptiveOpticsSim.jl/actions/workflows/cpu-validation.yml)
[![Coverage](https://codecov.io/gh/DarrylGamroth/AdaptiveOpticsSim.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/DarrylGamroth/AdaptiveOpticsSim.jl)

AdaptiveOpticsSim.jl (AOS) simulates the optical plant in an adaptive optics
system. Propagate light through an atmosphere and telescope, apply mirror
commands, and form science images or wavefront sensor measurements. Run models
directly in Julia or prepare a static graph for repeated CPU or GPU execution.
An external real-time controller (RTC) can exchange complete commands and
detector frames with the simulator.

## Upgrading to 0.7

The calls below assume the same imports as the first example.

Use `prepare_wfs_optics(front_end, input, output)` to build a wavefront
sensor optical stage. Version 0.7 removes field-by-field construction of
the built-in optics plans and prepared stages, including bundles. Keep
the returned stage for execution. Use `WavefrontSensors.wfs_optics_plan(stage)`
to inspect its plan and `WavefrontSensors.wfs_optical_products(stage)` for
the bound outputs. The [API reference](docs/api-reference.md) describes
the affected sensor families.

Three other preparation paths now reject direct assembly from fields.

| Operation | Supported construction |
| --- | --- |
| Pupil field | `prepare_pupil_field(pupil, source, field)` |
| LiFT | `forward = prepare_lift_forward_model(tel, source, basis, input; diversity_opd)`, then `LiFTForwardModel(forward)` |
| Second-order response | `plan = Optics.SecondOrderResponsePlan(; natural_frequency_hz, damping_ratio, sample_period_s)`, then `prepare_second_order_response(input, plan)` |

Set `AdaptiveOpticsSim = "0.7"` under `[compat]` in application projects.
For applications that use PipeWireAORTC or AdaptiveOpticsSimPipeWireHIL,
the corresponding candidate versions are 0.10.4 and 0.6.6.

### Migrating from 0.5 or earlier

Version 0.6 removes the optional FilterGraphs optical adapters. Use
[`AlgorithmGraphs` for cameras and optical paths](docs/extension-guide.md#calibration-rtc-composition-and-tomography).
The [RTC integration](examples/integrations/filter_graph_algorithms/) still
uses FilterGraphs and FilterGraphAlgorithms directly. It exchanges completed
frames and commands with AOS.

## Simulation and CPU execution

[`AdaptiveOpticsSim.Simulations`](docs/runtime-dataflow.md#serial-multi-rate-simulations)
coordinates graphs and callbacks on a common simulation clock. The
[multi-rate example](examples/integrations/multirate/) runs a 4 kHz atmosphere,
a 2 kHz control loop and a 100 Hz camera. Event dispatch stays serial. Inside
a graph, independent CPU branches can run concurrently when explicitly enabled.
The default graph executor stays serial.

For [compiled optical paths](docs/proper-integration-guide.md#compiled-multi-path-models),
use ranked profiling to inspect CPU costs. Omit the candidate tuple in
`tune_graph_cpu` or `replay_graph_cpu!` to measure
[FFTW and BLAS thread counts](docs/proper-integration-guide.md#tuning-cpu-propagation)
within a core limit using one graph worker. Validated replay can reuse the
choice across runs.

## Installation

Use Julia 1.13 in an application environment. Add General and the project
registry once per depot. The project registry supplies both AOS and
AdaptiveOpticsCalibration (AOC). AOS requires AOC 0.18.9 or later in the
0.18 series.

```julia
using Pkg
Pkg.Registry.add("General")
Pkg.Registry.add(Pkg.RegistrySpec(url="https://github.com/DarrylGamroth/PackageRegistry.git"))
Pkg.add("AdaptiveOpticsSim")
```

For development from a checkout, add the same registries once, then instantiate
the checkout environment:

```bash
julia --project=. --startup-file=no -e 'using Pkg; Pkg.instantiate()'
```

Static simulation graphs can be defined in Julia or YAML. Add YAML.jl to the application environment
and run `using YAML` before `load_algorithm_graph(path; bindings=...)` to
activate the optional parser. Direct Julia graphs and parsed dictionaries need
no file parser. See the [YAML graph guide](docs/user-guide.md#yaml-graphs).

## Start Here

- Follow the [user guide](docs/user-guide.md) for Julia and YAML workflows.
- Choose a [model recipe](docs/model-cookbook.md) or explore the
  [tutorials](examples/tutorials/).
- [Differentiate complex fields and OPD maps with ChainRulesCore](docs/model-cookbook.md#differentiate-live-optical-screens)
- [Differentiate a multipath field](docs/model-cookbook.md#differentiate-a-plate-model)
- [Trace internal reflections through an optical train](docs/model-cookbook.md#trace-internal-reflections)
- [Measure optical delays in a signed spectral cube](docs/model-cookbook.md#measure-delays-in-a-spectral-cube)
- [Resolve interference by wavelength](docs/model-cookbook.md#resolve-interference-by-wavelength)
  for optical paths with different delays using the CPU API in this checkout.
- Look up an operation in the [API reference](docs/api-reference.md) or
  type `?` followed by its name at the Julia prompt.
- Connect to an external controller with the [pyRTC example](docs/user-guide.md#use-aos-with-pyrtc).

## First Model

### 1. Optics-only direct image

```julia
using AdaptiveOpticsSim
using AdaptiveOpticsSim.Optics
using AdaptiveOpticsSim.WavefrontSensors

tel = Telescope(resolution=32, diameter=8.0, central_obstruction=0.1)
src = Source(band=:I, magnitude=8.0)
pupil = PupilFunction(tel)
imaging = prepare_direct_imaging(pupil, src; zero_padding=2)
form_direct_image!(imaging)
photon_rate_image = intensity_values(direct_imaging_output(imaging))
```

Each element of `photon_rate_image` gives photons per second in one focal-plane
cell before detector exposure. The sum depends on the source brightness and
optical throughput. Copy the array to keep a snapshot before the next call.

### 2. Add atmosphere and a wavefront sensor

```julia
using AdaptiveOpticsSim.Atmospheres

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
epoch = advance_by!(atm, 1e-3; rng=rng)
render_atmosphere!(pupil, renderer, atm, epoch)
photon_rate = photon_rate_map(wfs, pupil, src)
optics = shack_hartmann_optics(wfs, src)
prepared_optics = prepare_wfs_optics(optics, pupil, photon_rate)
plan = WavefrontSensors.wfs_optics_plan(prepared_optics)
form_wfs_optical_products!(photon_rate, pupil, prepared_optics)
```

The resulting mosaic is the physical detector-plane photon rate. A detector
acquisition produces the complete frame consumed by an external RTC. AOS does
not convert Shack–Hartmann frames to operational slopes; the maintained FGA
composition below owns that estimation contract.

### 3. Compose an AO plant with an RTC

AOS owns the physical plant: atmosphere, optics, WFS products, detector
acquisition, and application of complete PDM commands. The maintained
in-process RTC reference is
[`examples/integrations/filter_graph_algorithms/`](examples/integrations/filter_graph_algorithms/):
FilterGraphs runs the FilterGraphAlgorithms reconstruction, controller,
frame delay and VDM/PDM routing stages. See the fixture README for the
current AOC compatibility requirement. The fixture exercises closed-loop
Shack–Hartmann control and complete-frame Pyramid, Bi-O-edge, Zernike and
Curvature interfaces. The latter check the detector-to-estimator boundary
without claiming closed-loop performance.

For LiFT, AOS supplies the physical forward prediction and analytic Jacobian.
`AdaptiveOpticsCalibration.PhaseRetrieval` provides the inverse solver and
diagnostics.

### 4. Calibrate a mirror with signed probes

For this CPU example, make AOC a direct dependency of the application with
`Pkg.add("AdaptiveOpticsCalibration")`. The AOS checkout already lists it.
The example measures the pupil OPD directly in metres. For sensor calibration,
replace the callback with one that fills the supplied measurement buffer
from the acquired observation. The two probe coordinates below are modal.

```julia
import AdaptiveOpticsSim as AOS
import AdaptiveOpticsCalibration as AOC
using AdaptiveOpticsSim.Optics
using AdaptiveOpticsSim.WavefrontSensors

cal_tel = Telescope(; resolution=8, diameter=8.0)
dm = DeformableMirror(cal_tel; n_act=2, influence_width=0.4)
cal_pupil = PupilFunction(cal_tel)
basis = AOS.Calibration.modal_basis(dm, cal_tel; n_modes=2)
measurement = WFSMeasurement(zeros(64); units=:metre, kind=:phase)
measure! = (m, p) -> copyto!(measurement_storage(m), vec(opd_map(p)))
probe = AOC.ProbeBases.ZonalPushPull([0.25, 0.125])
observations = AOS.Calibration.push_pull_observations(
    measure!, dm, measurement, cal_pupil, probe, basis)
product = AOS.Calibration.interaction_matrix(observations)
product.status == AOC.InteractionMatrices.StructuredValid || error(product.status)
D = AOC.InteractionMatrices.interaction_matrix(product)
```

The rows of `D` are measurements and its columns are derivatives per modal
command unit. To probe mirror coefficients directly, omit `basis` and
provide one amplitude per actuator. The
callback-based `interaction_matrix(measure!, ...)` still records raw columns
at the requested amplitude. A raw column is not a normalized derivative.

The main modeling objects are:

- `Telescope` and `Source` for optical geometry and illumination
- `MultiLayerAtmosphere` or `KolmogorovAtmosphere` for turbulence
- `ShackHartmannWFS`, `PyramidWFS`, `BiOEdgeWFS`, `CurvatureWFS`, `ZernikeWFS` for sensing
- `DeformableMirror` for the physical response to a complete PDM command
- `AdaptiveOpticsSim.AlgorithmGraphs` for static, single-rate, complete-frame
  composition on CPU, CUDA, or AMDGPU arrays
- [`AdaptiveOpticsSim.Simulations`](docs/runtime-dataflow.md#serial-multi-rate-simulations)
  for bounded schedules, captured clock replay and threaded batches of independent CPU runs
- direct Julia composition for generated topology, multiple rates, conditional
  execution, or sub-frame optical sampling

For a lockstep external RTC, `prepare_graph_hil_boundary` binds one graph input
as the complete DM command and one graph output as the complete detector frame.
Transport and wall-clock pacing remain outside the simulation graph.

Applications can inspect declared boundary schemas before preparation with
qualified `AlgorithmGraphs.graph_input_contract(definition, name)` and
`graph_output_contract(definition, name)`. These return immutable port descriptions
from the node adapters without allocating or stepping numerical owners. Transport
adapters can check scientific schemas without depending on graph storage layouts.

For advanced controllable-optic and DM modeling, see:

- `ModalControllableOptic(...)` with basis specs such as
  `CartesianTiltBasis(...)` and `ZernikeOpticBasis(...)`
- `DeformableMirror(...; mechanical_coupling=...)`
- [Temporal mirror response](docs/api-reference.md#temporal-deformable-mirrors)
  for CPU command shaping, nonlinear stroke, [spatial settling modes](docs/api-reference.md#spatial-settling-modes),
  [molecular gas damping](docs/api-reference.md#molecular-gas-damping),
  [Reynolds film damping](docs/api-reference.md#reynolds-film-damping) with optional
  edge resistance, [continuum estimates](docs/api-reference.md#one-continuum-operating-point-from-a-slip-flow-measurement),
  creep and heating
  with [optional graph configuration](docs/api-reference.md#temporal-mirror-graph-configuration)
- `Optics.prepare_empirical_influences` for a registered CPU template with
  sparse mixing in physical command order
- `DeformableMirror(...; influence_model=...)` for explicit DM influence models

The user-facing details for those surfaces live in:

- [docs/model-cookbook.md](docs/model-cookbook.md)
- [docs/user-guide.md](docs/user-guide.md)
- [docs/api-reference.md](docs/api-reference.md)

## CPU FFT execution

In a dedicated CPU simulation process, select FFTW's native workers at
startup to avoid Julia task allocations during threaded transforms.
This affects every FFTW client in the process, including Proper. The
default leaves FFTW.jl in control. Use a fresh process to change policy.

```julia
using AdaptiveOpticsSim
Backends.configure_fftw_threading!(:native)  # before constructing any plans
```

For [compiled optical propagation](docs/proper-integration-guide.md#tuning-cpu-propagation),
`AlgorithmGraphs.tune_graph_cpu` can select FFTW and BLAS thread counts
jointly by timing complete steps under a core limit.

For the [shared YAML simulation tools](https://github.com/DarrylGamroth/adaptive-optics-simulations#configuring-a-cpu-simulation-host),
the corresponding host settings below also request four FFTW threads.
Launch Julia with at least four default-pool threads.

```yaml
simulation:
  backend: cpu
  cpu:
    fftw_threading: native
    fftw_threads: 4
```

Native threading requires a non-Apple FFTW host. For a Pyramid
WFS, start with one FFTW thread and let the tuner choose modulation
workers and the final inverse FFT block width for each tiled stage.
Start Julia with `julia --threads=8`. Follow the [YAML graph example](docs/user-guide.md#yaml-graphs)
through the `load_algorithm_graph` call with `sensor_kind = :pyramid`.
Replace the preparation line with this block.

```julia
using AdaptiveOpticsSim

graph = WavefrontSensors.with_pyramid_tuning(; max_workers=8,
        cache_dir=joinpath(homedir(), ".cache", "aos", "pyramid")) do
    AlgorithmGraphs.prepare_algorithm_graph(definition)
end
```

The shared YAML workflow enables the same search with its existing
host settings. The cache saves the worker count, FFT thread count and
final block width. When a CPU, software version or workload
changes the tuning key, preparation measures new choices automatically.
FFTW wisdom is separate and can still be reused.

```yaml
simulation:
  backend: cpu
  cpu:
    fftw_threading: native
    fftw_threads: 1
    pyramid_tuning:
      max_workers: 8
      cache: true
```

See the [CPU FFT guide](docs/extension-guide.md#choosing-the-final-inverse-block-width)
for the p95 selection rule, memory limits and joint FFTW thread tuning.

## Tutorials

Runnable tutorials live in `examples/tutorials/`. Start with:

```bash
julia --project=. examples/tutorials/image_formation.jl
julia --project=. examples/tutorials/detector.jl
```

The [RTC examples](examples/integrations/filter_graph_algorithms/README.md)
use a separate environment. Run the core examples from a source checkout
with the following command.

```bash
./scripts/run_core_examples.sh
```

## Detector ADU Output

The detector uses `bits` and `full_well` for quantization. The `output_type`
keyword selects the Julia element type for the output frame. Continue from
the Shack–Hartmann example in section 2 with `photon_rate` and `src`.

```julia
using AdaptiveOpticsSim.Detectors

det = Detector(
    noise=NoiseNone(),
    full_well=30_000.0,
    bits=12,
    output_type=UInt16,
)

rng = runtime_rng(0)
observation = WFSObservation(
    similar(intensity_values(photon_rate), UInt16);
    units=:adu,
    layout=:lenslet_mosaic,
)
acquisition = prepare_wfs_acquisition(
    det,
    photon_rate,
    observation;
    source=src,
)
acquire_wfs_observation!(observation, photon_rate, acquisition, rng)
adu = observation_storage(observation)
```

In this example, `adu` is a `UInt16` detector image with 12-bit quantized
values. Use `output_type=Float32` or `Float64` for floating-point readout.
The default `nothing` selects unsigned integers for 8, 16, 32 and 64 bits.
Integer readout saturates at the destination limits. Frame precision still
determines which intermediate ADC codes are distinguishable.

For a moving scene on a CPU CMOS camera, use
[`prepare_rolling_exposure`](docs/user-guide.md#rolling-shutters-and-sub-frame-optics).
It samples the optics in time order and integrates overlapping row groups
before a single readout.

For stored references and regression fixtures, prefer
`deterministic_reference_rng(seed)` to preserve the historical
`MersenneTwister` stream. For new RTC/HIL runtime simulations and benchmarks,
prefer `runtime_rng(seed)`, which returns a `SplitMix64RNG`. Keep one
stream per independent writer. See the [RNG policy](docs/deterministic-simulation.md).

## Documentation

- [Supported models and validation limits](docs/model-validity-matrix.md)
- [CPU and accelerator support](docs/supported-production-surfaces.md)
- [Backend tests](docs/backend-validation-guide.md) and [release checks](docs/release-validation-runbook.md)
- [Extending the simulator](docs/extension-guide.md)
- [Documentation map](docs/documentation-map.md)

For visualization, run these commands from the separate
[AdaptiveOpticsSimPlots.jl](https://github.com/DarrylGamroth/AdaptiveOpticsSimPlots.jl)
checkout.

```bash
GKSwstype=100 julia --project=. examples/image_formation_visual.jl
GKSwstype=100 julia --project=. examples/wfs_detector_comparison_visual.jl
```
