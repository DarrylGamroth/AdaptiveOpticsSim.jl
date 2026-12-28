# API Reference

Status: active

For the current package use Julia 1.13 or newer and AOC 0.18.9 or later
in the 0.18 series. See [installation](../README.md#installation). Routine
cross-domain vocabulary is exported by `AdaptiveOpticsSim`. Dense APIs are
exported from their canonical modules. Stable advanced seams are marked
`public` and should be imported explicitly from the owner module.

For documentation use Julia help mode at the REPL. For available methods
in a script, use `methods(prepare_direct_imaging)`. Consult the function
definitions for exact keyword defaults.

~~~julia
using AdaptiveOpticsSim
using AdaptiveOpticsSim.Optics

display(@doc(prepare_direct_imaging))
display(@doc(AdaptiveOpticsSim.AlgorithmGraphs.prepare_graph_node))
~~~

## Root Package

~~~julia
using AdaptiveOpticsSim
~~~

The root exports:

- canonical modules: `Backends`, `Optics`, `Atmospheres`, `Detectors`,
  `WavefrontSensors`, `Calibration`, `Tomography`,
  `AlgorithmGraphs`, and `Simulations`
- shared structured errors
- `ScientificProfile`, `FastProfile`, and `default_fidelity_profile`
- `SplitMix64RNG`, `runtime_rng`, and `deterministic_reference_rng`

Import `AdaptiveOpticsSim.AlgorithmGraphs` with `using` for graph definitions,
execution, model time and lockstep HIL. Use
[`AdaptiveOpticsSim.Simulations`](runtime-dataflow.md#serial-multi-rate-simulations)
to coordinate graphs and other synchronous operations at different rates.

The root does not forward each dense domain API.
`runtime_timing` is an internal benchmark helper, not a supported package
entry point.

## Backends

~~~julia
using AdaptiveOpticsSim.Backends
~~~

Routine entry points include `CPUBackend`, `CUDABackend`,
`AMDGPUBackend`, `MetalBackend`, `backend`, and `compute_device`. Advanced
public seams describe exact devices, availability, backend identity, and
device-array allocation.

Backend selection identifies array and execution mechanics. It does not select
AO physics, graph topology, or an implicit host/device transfer.

For [CPU FFT execution](extension-guide.md#cpu-fftw-workers),
`Backends.configure_fftw_threading!(:native)` selects FFTW's workers for
the entire Julia process at startup. `:default` leaves FFTW.jl in control.
`Backends.fftw_threading()` reports the AOS policy. Use
`Backends.with_measured_ffts(f; wisdom_path=nothing)` to measure new plans
during preparation. Use `WavefrontSensors.with_pyramid_tuning` to choose
modulation and FFT thread counts for each eligible Pyramid stage. Tiled
stages also tune the [final inverse block width](extension-guide.md#choosing-the-final-inverse-block-width).
Set `cache_dir` to reuse all three choices across preparations.

## Optics

~~~julia
using AdaptiveOpticsSim.Optics
~~~

Major families:

- `Telescope`, `Source`, `LGSSource`, `Asterism`, and spectral/extended sources
- explicit products: `PupilFunction`, `ElectricField`, `IntensityMap`
- plane, coordinate, spectral, normalization, and spatial-measure metadata
- aperture masks, NCPA, OPD maps, spatial filters, and Zernike bases
- Fraunhofer/Fresnel propagation and direct imaging
- `DeformableMirror` and `ModalControllableOptic`, including the
  `tip_tilt_mirror` and `focus_stage` factories
- reusable WFS optics such as microlens arrays and focal-plane masks

Use `prepare_spatial_filter` and `apply_spatial_filter!` for focal-plane filtering.
`direct_imaging_output` returns the bound result for both single and batched imaging.

Prepared paths use names such as `prepare_direct_imaging`,
`form_direct_image!`, `prepare_pupil_field`, `fill_electric_field!`,
`Optics.propagate!`, `set_command!`, `update_surface!`, and `apply_surface!`.
Prepared owners and immutable plan accessors are supported advanced seams;
replaceable propagation/direct-imaging scratch and batch compatibility
signatures are implementation details.

Use `prepare_pupil_field(pupil, source, field)` to obtain a
`PupilFieldFormationPlan`. Version 0.7 removes its field-wise constructor.
Preparation checks the amplitude scale, wavelength, grid and device before
computing the embedding offsets and any centering phases.

`PupilFunction(telescope, opd; amplitude)` binds both supplied matrices by
reference. Later writes to either matrix are visible to prepared sensors.
Omitting `amplitude` derives the field amplitude from telescope reflectivity.

`ElectricField(field, model)` allocates a zeroed complex destination with the
model’s declared output dimensions and precision on the input backend.
`Optics.propagate!(out, field, model)` writes a complex `ElectricField` for
either Fraunhofer or Fresnel propagation. A Fraunhofer model can also write
directly to a focal-plane `IntensityMap`. Complex and real matrix destinations
are supported for the corresponding outputs. To measure an already propagated
field in its current plane, call `Optics.intensity!(values, field)`.

`Optics.prepare_optical_train(input, stages...)` combines one or more stages
into a model for `Optics.propagate!`. Pass a plan, a prepared model, another train, or
a function that prepares a model from the preceding stage's output field.
Preparation checks the plane metadata at every junction and retains the
intermediate fields on their device.

```julia
relay = Optics.prepare_optical_train(input,
    f -> FresnelPropagation(f; distance_m=17.0),
    f -> FresnelPropagation(f; distance_m=3.0))
camera = Optics.prepare_optical_train(input, relay, FraunhoferPropagation)
image = IntensityMap(input, camera)
Optics.propagate!(image, input, camera)
```

Here the final Fraunhofer stage writes the image directly. Use
`ElectricField(input, camera)` for a complex focal field. The train and
its supplied stages share FFT resources and intermediate storage. Run them
serially, or prepare independent stages for concurrent execution.
To reuse coefficients with independent workspaces, pass
`Optics.propagation_plan(model)` as a stage.

Use `Optics.OpticalTrainPlan(input, stages...)` to describe a train before
binding it to storage. Supply an `ElectricField` or its plane metadata.
Each stage can be a plan, a nested train plan, or a function that receives
the preceding plane's **metadata** and returns a plan. The Fresnel transfer
tables and Fraunhofer centering phases live on the input device. Intermediate
fields, FFT handles and scratch are allocated only when you call
`Optics.prepare_optical_train(input, plan)` or prepare the graph.
For standalone GPU calls, make the plan's device current before invoking
`Optics.propagate!`. A prepared graph activates its own device and stream.

### Temporal deformable mirrors

Use `Optics.prepare_dm_response` for a single-writer CPU mirror. Give it an
explicit drive period in seconds. Use the returned optic for `set_command!`,
`advance_response!`, `surface_opd`, `update_surface!` and `apply_surface!`.
Each step holds the requested command for one drive tick. For example, a
500 Hz command stream and a 4 kHz drive allow eight ticks per command.
These coefficients are illustrative.

```julia
import AdaptiveOpticsSim.Optics as O

tel = O.Telescope(; resolution=64, diameter=2.0)
dm = O.DeformableMirror(tel; n_act=5, actuator_model=O.ClippedActuators(-1.0, 1.0))
# Dimensionless drive to metres OPD for unit-peak influence functions.
stroke = (commands=[-1.0, 0.0, 1.0], coefficients=[-1.9e-6; 0.0; 2e-6;;])
response = O.prepare_dm_response(dm; sample_period_s=1/4000,
    shaping=(2, 3, 4, 3, 2, 1), stroke, natural_frequency_hz=900, damping_ratio=0.05)
O.set_command!(response, fill(0.1, 25))
first_tick = copy(O.advance_response!(response))
end_of_frame = copy(O.advance_response!(response, 7))
O.reset_response!(response; equilibrate=true)
```

The mirror applies its existing static actuator stages to the requested
command. A causal finite impulse response filter combines these drives
with nonnegative weights normalized to sum to one, newest sample first.
The optional piecewise linear stroke curve saturates at its endpoints.
Give one response column per actuator for spatial gain variation, or one
shared column. Its output must match the input units of the influence
functions. Omit the curve for identity conversion. Choose actuator limits
in drive units before shaping. A curve's saturated output bounds its
static target. Mechanical overshoot can exceed that target.

The shared `natural_frequency_hz` and `damping_ratio` select the exact
held-input dynamics of `SecondOrderResponsePlan`. Omit both for instantaneous
motion. Selected spatial directions can override the shared response.
A single-valued stroke curve cannot reproduce hysteresis.

Preparation and `reset_response!(response)` start at rest with zero drive
history. Both preserve the requested command. Equilibration starts with
that command held indefinitely. Each advance returns a borrowed OPD in
metres at the **end** of the last tick. Copy samples to retain them.
Repeated surface reads and renders do not consume commands or clock time.
The response shares the original mirror's buffers. Directly updating the
underlying static mirror bypasses the response. A static graph node or
calibration probe does not advance this clock.

#### Spatial settling modes

Use measured mode shapes in the same order as the static influence
coefficients. In the example above, a common stroke and a linear gradient
along the first grid axis may settle at different rates. These illustrative
parameters apply to a 5 × 5 grid.

```julia
common = (shape=ones(25), natural_frequency_hz=400, damping_ratio=0.7)
gradient = (shape=repeat(-2:2, 5), natural_frequency_hz=900, damping_ratio=0.15)
response = O.prepare_dm_response(dm; sample_period_s=1/20000, stroke,
    settling_modes=(common, gradient), natural_frequency_hz=600, damping_ratio=1)
O.set_command!(response, 0.1 .* (common.shape .+ gradient.shape))
first_surface = copy(O.advance_response!(response))
```

Each shape is normalized at preparation. Use finite, nonzero, mutually
orthogonal directions. Preparation removes small numerical overlap up to
a normalized inner product of 10⁻⁶ and rejects larger overlaps. Arbitrary
pupil Zernike images generally need conversion to actuator coordinates and
a new fit. Supply a named tuple for one mode or a tuple for several.

For a static stroke target u and normalized columns Q, the mode inputs
are Qᵀu. Each scalar follows its own second-order dynamics. The remainder
u − Q(Qᵀu) follows the shared dynamics. Add the resulting remainder to the
reconstructed modal strokes before applying creep and spatial influences.
Heating still uses shaped drive. Mode projection and state use Float64.
Storage and work scale with the actuator count times the number of modes.
There is no dense actuator transition matrix.

Fit the response at the intended bias, temperature, gas and pressure. Lower
gas damping may increase ringing. A single damped resonance per orthogonal direction
cannot represent arbitrary cross-mode coupling or several resonances
along one direction. Check held-out patterns and refine the tick interval
until integrated sensor signals converge.

#### Molecular gas damping

Choose the model according to the geometry and available data. The Knudsen
number Kn compares the molecular mean free path with the flow length.

| Choice | Use when | Input damping ratio |
|---|---|---|
| Omit `gas` and `gas_geometry` | A measured response covers the operating point, including ambient air | Total measured loss |
| `model=:kinetic` | Kn > 10 and molecules can escape freely from exposed surfaces | Vacuum loss |
| `model=:squeeze_film` | Kn > 10 and molecules also spend time in vented gaps | Vacuum loss |
| [`model=:reynolds`](#reynolds-film-damping) | Kn ≤ 10 in a thin rectangular gap with ambient pressure at the perimeter | Vacuum loss |
| [`model=:reynolds_edge`](#finite-edge-resistance) | Same geometry with finite exit resistance, particularly at 0.1 ≤ Kn ≤ 10 | Vacuum loss |

The following numbers illustrate helium and an equivalent moving patch.
Replace them with properties of the gas and the mechanical mode. The
pressure is absolute. Set it to zero for the vacuum limit.

```julia
helium = (mole_fraction=1.0, molar_mass_kg_mol=0.004003, collision_diameter_m=2.6e-10)
gas = (model=:squeeze_film, pressure_pa=10, temperature_k=300, components=helium)
gap = (area_m2=1e-6, gap_m=8e-6, escape_length_m=140e-6)
geometry = (effective_mass_kg=1e-9, normal_area_m2=2e-6,
    characteristic_length_m=8e-6, gaps=gap)
load = O.gas_damping(gas, geometry; natural_frequency_hz=250)
ratio = 0.02 + load.damping_ratio
response = O.prepare_dm_response(dm; sample_period_s=50e-6,
    natural_frequency_hz=250, damping_ratio=0.02, gas, gas_geometry=geometry)
```

The simulator adds the gas term once during preparation. Pass the original
vacuum loss to `prepare_dm_response`. For a mixture set `components` to a
tuple of species records whose positive mole fractions sum to one within
10⁻⁸. Use a tuple of gap records for several vented regions. For a spatial
response, put `gas_geometry` on each settling mode and on the shared
resonance if one is present. All share the same `gas`. Changing model or
pressure requires a fresh response. File-based graph configuration uses the
same fields under `temporal_response`, with a string model name and lists
for multiple components or gaps.

For a rigid translating patch count both moving faces in `normal_area_m2`
and all sliding sides in the optional `tangential_area_m2`. A gap counts only
its moving face, already included in the normal area. Use the flow length
for the exposed drag in `characteristic_length_m`. For an isolated plate
this may be its full lateral extent. For a mode, use effective areas and mass
weighted by squared local velocity relative to the same generalized speed.
An actuator count or optical pupil diameter alone cannot determine these
quantities. A gap region must be small enough to move approximately as one
piston. Use a separate gas transport calculation or measurement to estimate
its escape time τ. The effective escape length is τ times the mean molecular
speed at that calibration point. Recalculate it when venting or gap
geometry changes.

Following [Boom et al., equations 4 and 8–11](https://doi.org/10.3390/s21072566),
for each species with partial pressure p and molar mass M, the mean speed
is v = √(8RT/(πM)). For total normal and tangential areas Aₙ and Aₜ, the
kinetic coefficient is 4p((1 + π/4)Aₙ + Aₜ/2)/(πv). Each gap of moving area A
and width d adds pAτ/d in the squeeze model, where τ = escape_length_m/v.
Sum the coefficients over gases to get c in kg/s. The extra damping ratio
is c/(4πfm) for modal mass m and natural frequency f in Hz.

This small-signal model assumes diffuse thermal accommodation, small gap
motion, slow surfaces relative to molecular speeds and independent modes.
Preparation screens for free molecular flow (Kn > 10) using hard-sphere
collision diameters. For each species the mean free path is the mean speed
divided by its mixture collision frequency. The screen uses the largest
declared gap or characteristic length. The reported `min_knudsen` is the
minimum over species. Validate the length choice for the device.

The squeeze approximation requires 2πfτ ≤ 0.1 at resonance, limiting the
viscous coefficient approximation error there to 1%. Check the same limit
across the excitation bandwidth. The model omits gas spring forces, added
mass, mode coupling, continuum flow and pressure-dependent heat transfer.
Use measured total damping outside these limits. The published transducer
comparison checks the gas equations. Each mirror still needs its own
calibration and independent optical tests.

#### Reynolds film damping

For transitional, slip and continuum flow, including atmospheric air, use
`:reynolds` when squeeze-film drag dominates. This option describes a thin,
uniform rectangular gap open to ambient pressure on all four edges. The
example uses a piston at one atmosphere and room-temperature gas properties.
Supply measured properties of your gas, mirror and operating point.

```julia
air = (mole_fraction=1.0, molar_mass_kg_mol=0.02897,
    collision_diameter_m=3.8e-10, dynamic_viscosity_pa_s=1.81e-5)
gas = (model=:reynolds, components=air, pressure_pa=101325, temperature_k=293.15)
gap = (length_m=500e-6, width_m=500e-6, gap_m=13e-6)
geometry = (motion=:piston, effective_mass_kg=1e-7, gaps=gap)
load = O.gas_damping(gas, geometry; natural_frequency_hz=250)
response = O.prepare_dm_response(dm; sample_period_s=50e-6,
    natural_frequency_hz=250, damping_ratio=0.02, gas, gas_geometry=geometry)
```

Use `motion=:piston` for uniform displacement. For `:tilt`, displacement
varies linearly along `length_m` from −1 to +1 times the displacement at
the positive edge. A rigid plate of rotational inertia I about its central
axis parallel to the width needs `effective_mass_kg` equal to I/(length_m/2)².
The motion specifies the gas load. The mirror influence functions and
settling vectors still determine the optical shape. Supply separate
geometry for each resonance. A tuple of gaps adds independent film losses
with the same generalized displacement. Splitting a continuous gap would
introduce artificial vents.

Use absolute pressure in Pa and pure component **dynamic viscosity at the
specified temperature** in Pa s. Recompute viscosity when changing
temperature. The `:reynolds` solver applies [Wilke mixing](https://doi.org/10.1063/1.1747673)
and divides each component's viscosity contribution by
1 + 6.8636 Kn^0.9906 using that species' hard-sphere mean free path in
the mixture and the local gap height. This extends the single-gas
Li–Hughes correction in [Minikes et al., Eq. 23](https://doi.org/10.1088/0960-1317/15/9/019)
to mixtures as an approximation. Check mixed gases against measurements.

For dimensionless motion s and gap height h the low-frequency pressure
solution satisfies −Δu = s with u = 0 on the perimeter. Each film contributes
12μₑff ∫s u dA / h³ to `squeeze_kg_s`. AOS evaluates a sine expansion along
the shorter side and integrates across the other side analytically.
`kinetic_kg_s` is zero because the model omits exposed drag. The result
enters the existing oscillator during preparation, preserving static gain
and the physical tick rate.

##### Finite edge resistance

Open edges can impede outflow. To allow a pressure drop beyond the
perimeter, choose `:reynolds_edge`. For the same air and geometry as
above, 300 Pa gives Kn ≈ 1.62 in the transition range.

```julia
transition = merge(gas, (; model=:reynolds_edge, pressure_pa=300))
edge_load = O.gas_damping(transition, geometry; natural_frequency_hz=250)
response = O.prepare_dm_response(dm; sample_period_s=50e-6,
    natural_frequency_hz=250, damping_ratio=0.02, gas=transition, gas_geometry=geometry)
```

The model uses [Veijola's channel flow and end corrections](https://briefs.techconnect.org/wp-content/volumes/MSM2002/pdf/121.pdf)
(Eqs. 4–5 and 17–18) together. It divides each Wilke share by
1 + 9.638 Kn^1.159. For each side length a, use the dimensionless channel
length a/h and inverse Knudsen parameter √π/(2 Kn). Half the predicted
channel elongation gives the extrapolation length ℓ at each end.
AOS solves the pressure equation on the actual footprint with the Robin
boundary condition u + ℓ ∂ₙu = 0, using the outward normal. This changes
both drag and the slowest pressure relaxation time. The tilt coordinate,
optical influence functions and mechanical inertia stay fixed.

For mixtures AOS averages each extrapolation length using the corrected
viscosity shares, approximating a common volume flux. This assumption
needs separate experimental validation. Use measured total damping if
the mirror housing restricts the exits. Neither model automatically
switches with pressure, and finite resistance can worsen accuracy in
continuum flow.

##### Limits for both Reynolds models

- Use dilute gases, small displacement relative to the gap, negligible
  gas inertia and effectively isothermal motion. Sealed, perforated,
  strongly curved and interconnected gaps need separate modeling.
- The gap must be at most one tenth of the shorter side. At positive
  pressure every species and gap must satisfy Kn ≤ 10. The reported
  `min_knudsen` is the smallest of these values. At zero pressure the
  result is zero gas drag. The solver does not switch models across Kn = 10.
- With λ₁ the smallest driven eigenvalue of −Δ, the slowest pressure time
  is τ = 12μₑff/(p h² λ₁). Preparation requires 2πfτ ≤ 0.2. This limits
  the quasi-static approximation error in the viscous term to 4% at the
  specified resonance within this pressure equation. The sum of cτ/m
  over gaps must also be ≤ 0.01 to bound the omitted gas stiffness at
  resonance. Check the entire excitation bandwidth separately.
- These numerical bounds do not cover rarefaction or geometry error.
  The measured transition-region response can deviate substantially from
  the model. Prefer a measured total damping ratio at a known operating
  point, especially when other loss mechanisms matter.

##### One continuum operating point from a slip-flow measurement

Use `Optics.continuum_damping` when you have a vacuum measurement and
one lower-pressure measurement of the same mode in the same gas at the
same temperature. Prefer a direct measurement at the operating pressure.
For a lightly damped mode the total damping ratio is approximately 1/(2Q).

The example reuses the air component and piston geometry above. The
reference ratio is illustrative. Supply absolute pressures in Pa.

```julia
estimate = O.continuum_damping(geometry; natural_frequency_hz=250,
    vacuum_damping_ratio=0.02, temperature_k=293.15, components=air,
    reference_pressure_pa=10000, reference_damping_ratio=0.55, pressure_pa=101325)
response = O.prepare_dm_response(dm; sample_period_s=50e-6,
    natural_frequency_hz=250, damping_ratio=estimate.damping_ratio)
```

Each gap and species must be in slip flow at the reference (0.01 ≤ Kn < 0.1)
and continuum flow at the target (Kn < 0.01). Both Reynolds models must
pass their usual checks. Pick the nearest eligible reference by pressure
before evaluating the target. For each pressure let A and E be total
ratios from `:reynolds` and `:reynolds_edge`, including vacuum loss once.
With measured reference ratio R, the calculation is

```text
w = clamp((R − Aref) / (Eref − Aref), 0, 1)
ζ = Atarget + w (Etarget − Atarget)
```

The estimate assumes the same `edge_weight` w at both pressures. This is
an empirical interpolation between predictions. Check that the model
separation at the reference exceeds measurement uncertainty. If `clipped`
is true, the nearest prediction was used. Inspect `reference_residual`
(prediction minus measurement) and validate on separate data.

Use the result only for that mode and operating point. Pass its **total**
ratio without `gas` or `gas_geometry`, including for YAML. For multiple
modes repeat the calculation for each affected resonance. Keep the
reference measurements with the calibration. For transitional or
molecular flow, use the corresponding gas model or a measured total.

#### Creep and heating

Configure `creep` or `thermal` independently. Each option accepts a named
tuple for one time constant, or a tuple of named tuples for independent
contributions with different time constants and spatial weights. All arrays
are copied during preparation. The following example adds two signed
creep components and a power-dependent focus term to the mirror above.
The focus pattern is illustrative. Supply measured OPD on the actual
mirror grid, including any required mask.

```julia
# With drive proportional to current, equal weights yield mean square drive.
weights = fill(1 / 25, 25)
pupil_axis = range(-1.0, 1.0; length=64)
focus = [x^2 + y^2 - 1 for x in pupil_axis, y in pupil_axis]
thermal = (time_constant_s=30.0, power_weights=weights, opd_per_power=2e-6 .* focus)
creep = ((time_constant_s=60.0, fraction=0.05),
         (time_constant_s=600.0, fraction=0.10))
response = O.prepare_dm_response(dm; sample_period_s=1/4000, stroke,
    shaping=(2, 3, 4, 3, 2, 1), natural_frequency_hz=900, damping_ratio=0.05,
    creep, thermal)
O.set_command!(response, fill(0.1, 25))
O.reset_response!(response; equilibrate=true)
warm = copy(O.surface_opd(response))
O.set_command!(response, zeros(25))
after_release = copy(O.advance_response!(response, 4000))
```

For each interval Δt in seconds, both effects use the exact first-order
held-input update `x ← x + (1 − exp(−Δt/τ))(target − x)`. The time constant τ
is positive. The state and rates use Float64 even for Float32 mirrors.

- Each creep target is the signed static stroke multiplied by `fraction`,
  a scalar or one value per actuator. Add these delayed contributions to
  the mechanical position before applying the spatial influence model.
  For a constant command, the settled stroke is the static stroke times
  one plus the sum of fractions. Calibrate the immediate stroke separately
  to avoid counting creep twice.
- Each thermal target is `sum(power_weights .* drive.^2)`, using the
  shaped drive **before** stroke conversion. The weights include any
  conversion to electrical power. They are nonnegative and are used as
  supplied. For drive proportional to current, a weight can include coil
  resistance and the squared current scale. Each filtered power multiplies
  its `opd_per_power` map in metres OPD per unit power after the mechanical
  surface is formed. Provide absolute drives including bias when modeling
  heating. A signed offset around an unknown operating current is insufficient.

The two effects use parallel histories. Equal and opposite drives produce
the same heating. Creep follows the sign of the static stroke. Cold reset
sets both memories to zero. Equilibrium reset includes all steady terms.
The model represents a calibrated response at the chosen clock. It does
not infer mirror constants or the thermal pattern from actuator geometry.

#### Temporal mirror graph configuration

The Float32 measured, Gaussian and grid Gaussian mirror file nodes accept
an optional `temporal_response` under `config` on CPU. For example, add
these fields to an existing node, retaining its spatial configuration,
command input and surface output. These numbers illustrate the syntax.

```yaml
config:
  temporal_response:
    frame_period_s: 0.001
    ticks_per_frame: 4
    shaping: [1, 2, 1]
    natural_frequency_hz: 900
    damping_ratio: 0.3
    settling_modes:
      - {shape: focus, natural_frequency_hz: 400, damping_ratio: 0.7}
    stroke:
      commands: [-1, 0, 1]
      coefficients: [-0.9, 0, 1]
    creep: {time_constant_s: 60, fraction: 0.02}
    thermal:
      time_constant_s: 30
      power_weights: 1.0
      opd_per_power: heating
bindings:
  heating: focus_map
  focus: focus_coefficients
```

Supply `focus_coefficients` as a physical actuator vector and
`focus_map` as a real CPU matrix with the surface dimensions in
the graph's construction bindings. A string names a node binding role.
Use a role instead of inline stroke coefficients for a knots × actuators
matrix, or instead of a scalar fraction or power weight for a vector.
Arrays follow physical command order, excluding unused grid positions.
Creep and thermal terms can also be lists. Omit any unmeasured effect.
Use both resonance fields together.

Each `step_graph!` samples the current command once, advances
`ticks_per_frame` equal intervals (default one) spanning `frame_period_s`,
and publishes the end-of-frame surface. Read that output for repeated
optical samples. A second step would advance time. `reset_graph!` clears
the history and surface. The resolved node carries an
`AlgorithmGraphs.TemporalMirrorConfig` so schedulers can check the period.

For exposure scheduling, `AlgorithmGraphs.mirror_tick_node(node)` returns
a new definition for a single drive interval. Prepare that definition in
a separate graph. Latch the demand at each model frame boundary and step
once **at the end** of each completed tick. Between ticks hold the latest
surface. At a shared boundary finish the old tick before latching the new
demand. Integrate the resulting photon rates over the exposure. The
ordinary frame graph keeps its original steps.

### Spectral synthesis

`prepare_spectral_synthesis(envelopes, basis, coefficients, visibility,
channels; response, output, summation)` prepares channel synthesis from
calibrated path-envelope matrices already sampled on one common physical
detector grid. Envelopes are ordered path-major, then anchor-minor. The real
interpolation basis, complex path coefficients, and one unit-diagonal Hermitian
positive-semidefinite coherence matrix per channel are explicit inputs;
`channels` supplies normalized photon-number weights. Optional `response`
multiplies those weights without renormalization. `:coherent_modes` is the
default nonnegative summation; `:path_pairs` is the reference arithmetic and
can produce small negative values from finite-precision cancellation. This
operation performs no propagation, resampling, or inferred photometry.

The qualified advanced API includes `SpectralSynthesisPlan`,
`SpectralSynthesisWorkspace`, `SpectralSynthesisProducts`, and
`PreparedSpectralSynthesis`. `synthesize_spectrum!` executes on the caller's
current stream; the caller owns completion before reading output or changing
bound inputs. Accelerator preparation retains resident calibration and packed
scratch; each call packs the live envelopes, interpolates all channels, then
accumulates intensity without changing anchor, path, mode, or channel order.
The additional packed scratch contains `length(output) * n_path *
(n_anchor + length(channels))` complex elements. CPU execution retains its
independent per-path arithmetic and zero-allocation warmed execution.

### Optical materials and path lengths

Use `Optics.SellmeierGlass(record; temperature_c)` with a formula 2 catalog
record or supply a positive constant index. `Optics.material_indices(medium, λ)`
returns phase and group indices. Use vacuum wavelengths and physical lengths
in metres throughout the API. The catalog retains its original micrometre
units. The caller chooses a consistent air or vacuum index convention and
accounts for thermal expansion in the supplied lengths.

`Optics.optical_path_delays(layers, λ; passes, reference_passes)` returns
bulk phase length ΣnL, group length Σ(n − λ dn/dλ)L and reduced distance
ΣL/n for the difference in traversals. Use `Optics.OpticalLayer` for gaps
and films. Pass films separately to `Optics.coating_coefficients` and multiply
the appropriate complex amplitude into each envelope once. Keep film phase
out of the bulk lengths. The bulk group length alone approximates channel
visibility only when the coating response varies slowly within a channel.
Resolve narrow film features with direct wavelength samples.

The [coated plate example](model-cookbook.md#calculate-a-plate-round-trip)
assumes normal incidence and transparent isotropic media. Polarization,
absorption, oblique incidence and surface scatter require other models.

### Internal reflections

`Optics.prepare_ghost_paths(input, faces, gaps; max_bounces=2, min_power=0,
max_visits=100_000, max_paths=4096, output_size, fft_threads=nothing)` binds a monochromatic CPU
`ElectricField` and live OPD matrices. `Optics.propagate_ghost_paths!(model)`
overwrites `model.envelopes` and returns `model.image`, the coherent intensity
at the final interface. See [the plate example](model-cookbook.md#trace-internal-reflections).

- Omit `fft_threads` to inherit the provider thread count. On non-Apple
  native FFTW, a positive integer scopes the thread count to the model's FFT
  plans. The previous planner setting is restored after preparation, even
  on failure. The same plans serve `ghost_field` and its pullback. For a
  response operator, supply `fft_threads` to `prepare_ghost_response`.
  Worker policy, measured planning and BLAS threads are separate controls.
  See [CPU FFTW workers](extension-guide.md#cpu-fftw-workers).
- Supply one `Optics.OpticalLayer` between successive `Optics.OpticalInterface`
  entries. Exterior indices are unity. A cemented glass pair shares one
  interface. Include a separate cement layer when its thickness matters.
- List films in physical entrance-to-exit order. Supply `aperture` and
  `pattern` as amplitude maps in [0,1]. A fraction p of a patterned sample
  sees the coating and the rest sees `blocked_reflection`. The amplitudes
  add coherently. The aperture multiplies both ports on every visit.
  Preparation freezes geometry, materials, coatings and these maps.
  A live `opd_m` supplies the realized OPD once per encounter in either
  direction, with the same real precision as the field.
- Positive surface height points downstream. With height h, transmission
  adds (n_left − n_right)h in either direction and reflection adds ±2n_in h
  for forward and reverse incidence respectively. The surface model uses
  paraxial sag and small tilts with normal-incidence coating coefficients.
- Use a centered square metric grid with equal pitches. Every traversal uses
  positive reduced distance in unfolded coordinates. Pad for propagation
  and displacement, resolve phase gradients and check convergence against
  a wider and finer grid. The periodic kernel permits wraparound. Larger
  `output_size` uses Fourier interpolation, conserves summed cell power and
  keeps the physical width. `model.plan.output_pitch_m` gives the final pitch.
- `model.plan.ledger` contains bounce indices, per-gap passes, power bounds
  and excess phase and group lengths in metres. The envelopes include complex
  coating gains. Supply their bulk delays separately to spectral synthesis.
  Match paths by bounce list across wavelengths and check identical sampling.
  Pruning or exact reflection zeros can change the set of retained paths.
- `model.plan.search` reports visited candidates and discarded prefixes.
  The direct beam is always present. The power test uses products of peak
  squared amplitudes relative to incident power. The limits on visits and
  retained paths stop preparation with an error. Increase the even bounce
  order and lower the power cutoff until the observable converges. A small
  path power can produce a much larger coherent intensity change.
  Each path retains one output field. Shared prefixes reuse both FFTs and
  storage, with one working field per active reflection depth.
- `report = Optics.ghost_path_metrics!(model)` refreshes the envelopes and
  image and allocates a snapshot with double-precision sums. `direct_power`
  is the sum of squared direct amplitudes. Zero or nonfinite direct power
  raises an error. Each row of `report.paths` has a ledger `index`, `phase_m`
  and `group_m`. Divide the latter by the vacuum speed of light for the
  excess bulk group delay in seconds. For direct field D and secondary G
  including the bulk carrier, `relative_power` is ‖G‖²/‖D‖² and
  `direct_interference` is 2 Re⟨D,G⟩/‖D‖². `max_direct_interference` replaces
  the real part by the magnitude to allow an arbitrary constant phase.
  `fractional_change` gives (‖D + ΣG‖² − ‖D‖²)/‖D‖² for the retained
  monochromatic paths, including interference between secondaries. It can
  be negative. Spectral or spatial averaging requires its own physical model.

[Screen a resolved prescription](proper-integration-guide.md#sequential-zemax-preparation)
for local plate candidates before building a physical model.
This diagnostic uses the Julia API. It needs an explicit sequential model
and does not infer coatings, stops, folds or reflections from a Zemax file
or change compiled model execution.

### Ghost response

`Optics.prepare_ghost_response(input, faces, gaps, modes; intensity=true,
max_checkpoint_bytes=64 * 1024^2, kwargs...)` prepares a real linear operator at a frozen operating point.
It accepts the same search, sampling and `fft_threads` options as `prepare_ghost_paths`.
`J.plan.reference` gives the complex field relative to the direct carrier.
`mul!(y, J, x)` predicts the change for real coefficient increments x.
`mul!(x, J', y)` computes its real adjoint. The intensity derivative is
2 Re(conj(E) δE) plus the per-pixel detector gain term. For `intensity=false`
stack the real field samples before the imaginary samples, each in Julia
column-major order.

Each `Optics.GhostPerturbation` defines one coefficient. Combine terms to
describe a shared motion. Use `face` for uniform or sampled `opd_m`,
`tilt_rad`, `mask_shift_m` and fractional complex `reflection_gain` at every
visit. Changing reflection gain alone is a local empirical correction and
does not imply a lossless coating change. `gap` selects the physical layer
for `thickness_m`. This changes diffraction on all traversals and bulk phase
on excess traversals. Use `input_shift_m` for entrance registration and
`detector_gain` for scalar or sampled intensity gain at unit response.

Translations differentiate periodic Fourier interpolation in physical (x,y)
coordinates. Resolve mask edges and pad the grid. A hard pixel crossing,
a change in path selection, or a change in sampling requires a new model.
After updating parameters, prepare a fresh response. Evaluate each wavelength
at the same physical parameters and check retained path IDs. Recompute
derivatives of any parameter-dependent spectral visibility separately.

By default the operator saves the native fields needed at active surface
visits, the spectrum after each varied gap and the exit field on paths with
variable excess delay. One tangent or reverse traversal then serves all
coefficients. Both traversals skip fixed initial transmissions up to the first
requested optical derivative or branch. An entrance shift requires the entire
path. With checkpoints, more modes at the same locations cost no extra FFTs.
For each input vector, the tangent can reuse the weighted sum of surface
derivatives across visits with identical direction maps. Each visit still uses
its own incident field. Projection onto sampled direction maps scales with the
number of modes.

When every surface perturbation is an OPD change, the checkpointed response
stores one real phase map per surface direction. A change of `d` metres gives
a phase change `2πd / λ` in radians. The corresponding field derivative is
`im * E * (2πd / λ)`, where `E` includes that visit's reflection or transmission
and live phase. Entrance shifts, gap thickness and detector gain can accompany
these directions. Tilt, mask shifts and reflection gains use complex maps for
the whole response.

`max_checkpoint_bytes` limits the combined payload of these saved planes
(default 64 MiB per response). It excludes direction maps, the reference,
metadata, plans and workspace. If the planes exceed the limit, the operator
recomputes one response column at a time with one field and tangent per
active reflection depth. Set the limit to zero to force recomputation.
Both strategies use the same fixed path selection and real inner product.
Vectorized sums over pixels can change rounding. Compare gradients with a
tolerance appropriate to their scale.
Use one operator per concurrent caller. Pass it to
`Calibration.prepare_projected_reconstruction` with a trial basis and
`block_size=1` for fitting with AdaptiveOpticsCalibration. Supply variances,
valid samples and nuisance templates from the experiment. Inspect observable
rank before interpreting an estimate. See [the plate example](model-cookbook.md#differentiate-a-plate-model).

### Differentiable optical fields

`Optics.ghost_field(model, input, screens)` evaluates the nonlinear coherent
field at one wavelength relative to the direct carrier. Use the model from
`Optics.prepare_ghost_paths` for geometry, sampling, path selection and FFT
plans. Supply a new complex host matrix on the entrance grid and a tuple with
one entry per face. Use a real OPD matrix in metres wherever the original
face had a live screen and `nothing` elsewhere. Match Float32 or Float64
precision across inputs. The function reads the explicit inputs and returns an
owned complex matrix. It leaves the bound model inputs and products untouched.

Load `ChainRulesCore` in the application environment to activate two reverse
rules. The core package has no required dependency on ChainRulesCore.

- `rrule(*, J, x)` treats the prepared `GhostResponse` as fixed and maps
  a real output seed to `J' * seed` for real coefficients `x`. This includes
  the detector response when `J` was prepared in intensity mode.
- `rrule(Optics.ghost_field, model, input, screens)` treats `model` as
  fixed. Its pullback returns a complex entrance gradient and a tuple tangent
  with one real gradient per live OPD map. Repeated encounters accumulate at
  the same face. The seed for a weighted intensity sum is `2 .* weights .* E`.
  Complex gradients use `real(dot(gradient, perturbation))`. Each OPD gradient
  is per metre. Combine contributions from different slots when one physical
  parameter controls multiple faces.

Each nonlinear pullback saves a native complex plane per active screen visit,
plus screen phasors and propagation scratch. The coefficient checkpoint budget
applies only to `prepare_ghost_response`. Each pullback call returns independent
gradient arrays, even if caller inputs or the returned field have since changed.
Reuse a pullback serially. For preallocated coefficient gradients use
`mul!(g, J', seed)`. See [the live screen example](model-cookbook.md#differentiate-live-optical-screens).

### Wavelength-resolved spectra

Use `Optics.prepare_spectral_cube(envelopes, anchors_m, wavelengths_m,
phase_opd_m; line_shape, group_opd_m, output)` to prepare a CPU diagnostic.
`Optics.synthesize_spectral_cube!(prepared)` overwrites and returns the same
real array on each call. The last dimension follows the supplied wavelength
order. The first two dimensions match the common detector grid.

For each path supply one complex envelope per anchor, in anchor order.
The envelopes remain live. Preparation copies the calibration and builds
a polynomial interpolant in inverse wavelength. Choose enough anchors to
resolve changes in field amplitude and phase across the band. Check the
interpolated fields against direct propagation, especially near the band edges.

Phase OPD sets the piston relative to the first path. Group OPD sets the
fringe visibility. Both matrices are indexed by channel then path, in metres.
Use the same matrix for both only for nondispersive delays.

| Line shape | Effect on a pair of paths separated by group OPD Δ |
| --- | --- |
| `nothing` (default) | Coherent field sum. Omit `group_opd_m`. |
| `Optics.RectangularWavenumberChannel(width)` | Multiply the interference term by `sinc(width * Δ)` for full width in inverse metres. |
| `Optics.HannOPDScan(limit)` | Multiply by cos²(πΔ/(2 limit)) inside the scan and zero outside. |
| `Optics.FiniteOPDScan(limit)` | Include the term only when `abs(Δ) < limit`, with limit in metres. |

Use `output=:channel` and `Optics.synthesize_spectral_channel!(prepared, index)`
for a single reusable plane. Direct OPD synthesis also accepts this owner.

The [spectral cube example](model-cookbook.md#resolve-interference-by-wavelength)
illustrates the distinction between reconstructed spectra and integrated intensity.

### OPD transform

`Optics.prepare_opd_transform(σ; bins, window, gain, mask, normalization,
tile_pixels)` accepts N uniformly spaced positive wavenumbers in m⁻¹ in
either order. Use Float64 for the axis. `Optics.transform_opd!(planes,
transform, cube)` fills the last dimension with selected zero-based Fourier
bins in the requested order, defaulting to 0 through floor(N/2).
`transform.plan.opd_m` contains the delays d = k/(N |Δσ|) in metres.

The coefficient is Σ wⱼ gⱼ Iⱼ exp(−2πi σⱼ d) divided by Σ wⱼ for
`normalization=:mean` or by 1 for `:sum`. The mask sets excluded weights
to zero. Gains multiply signed intensities. The band window w controls
spectral leakage and broadens OPD peaks. A full-band sinusoid places half
its amplitude in each conjugate bin away from DC and Nyquist. A transform
referenced to the lowest channel needs the additional factor
exp(−2πi min(σ) d) for this convention. Delays alias with period 1/|Δσ|.
Only even lengths sample Nyquist, where quadrature is ambiguous.

`Optics.reconstruct_spectrum!(output, transform, planes; scan=nothing)`
returns signed calibrated channels in input order. Missing bins are zero.
Apply a rectangular or Hann scan here to model the sampled instrument
line shape, or during field synthesis for a locally linear phase model.
Applying both weights twice changes the response. The inverse preserves
gain and the band window and cannot recover masked information.
Use a calibrated reader for the original measurement units and quality flags.
No magnitude, square root, photon conversion or positivity clipping is implicit.

FFT buffers scale with channel count times `tile_pixels` (default 32).
For selected bins, retained planes scale with pixel count times selected
bin count. Direct evaluation from a prepared spectral cube avoids storing
the full detector cube. [Example](model-cookbook.md#measure-delays-in-a-spectral-cube).

## Atmospheres

~~~julia
using AdaptiveOpticsSim.Atmospheres
~~~

Use `KolmogorovAtmosphere`, `MultiLayerAtmosphere`, or
`InfiniteMultiLayerAtmosphere` for model construction. The explicit time flow
is:

~~~julia
renderer = prepare_atmosphere_renderer(atmosphere, telescope, source)
epoch = advance_by!(atmosphere, 1e-3; rng=rng)
render_atmosphere!(pupil, renderer, atmosphere, epoch)
~~~

Direction batches are prepared with `prepare_atmosphere_direction_batch` and
executed with `render_atmosphere_directions!`.
The prepared batch and its count, capacity, metadata, and output accessors are
supported; its built-in extraction capability and scratch owners are internal.

## Detectors

~~~julia
using AdaptiveOpticsSim.Detectors
~~~

The module owns conventional frame sensors and counting/channel detectors.
Major sensor families include `CCDSensor`, `EMCCDSensor`, `CMOSSensor`,
`HgCdTeSensor`, `HgCdTeAvalancheArraySensor`, `InGaAsSensor`, SPAD, MKID, and
linear APD models.

Use `Detector` for the configured acquisition owner, `capture!` for direct
capture, and `prepare_detector_acquisition` for a prepared acquisition path.
Shutter, sampling, response, defects, persistence, thermal, and readout models
are explicit values.

`emccd_mean(signal_electrons, sensor; dark_electrons=0,
cic_electrons=sensor.clock_induced_charge_per_frame, gain=1,
poisson_cutoff=64)` returns `mean_electrons` and
`truncation_bound_electrons` for independent Poisson charge and the configured
linear EMCCD multiplication model. It includes the clipped-Gaussian model's
positive clipping bias; Gamma and conventional output means are exact. This
scalar statistic excludes saturation, read noise and ADC. Its Poisson
truncation bound is separate from floating-point and RNG approximation error.

`pixel_mtf_transfer(shape; box_width_pixels, diffusion_variance_pixels2,
ipc_per_neighbor, T)` builds an explicit corner-origin, unit-DC frequency
response. `prepare_pixel_mtf(input, transfer; padding, output)` binds that
calibration and exact input/output storage; `apply_pixel_mtf!` applies it with
prepared FFT workspace. Apply the deterministic response before acquisition and
avoid repeating response effects already represented by the calibration. It
does not change any sensor default or define detector noise covariance. The
qualified advanced owner types are `PixelMTFPlan` and `PreparedPixelMTF`.

For a prepared detector acquisition, use the qualified `Detectors` accessors
`acquisition_detector`, `acquisition_input`, `acquisition_plan`, `acquisition_state`,
`acquisition_workspace` and `acquisition_products`. They return the objects
bound at preparation.

## Wavefront Sensors

~~~julia
using AdaptiveOpticsSim.WavefrontSensors
~~~

Implemented WFS families include Shack-Hartmann, Pyramid, Bi-O-edge, Zernike,
Curvature, and LiFT paths. The optional `prepare_sensor!` hook
configures sampling or validates sensor geometry. The qualified
`WavefrontSensors.supports_sensor_preparation` trait describes this hook alone.
Shack–Hartmann optics support prepared execution without a setup hook.

Allocate a detector-plane output with `photon_rate_map(sensor, input, source)`.
Supported spectral and path collections return an ordered `OpticalProductBundle`.
Use `photon_rate_maps` for the two distinct Curvature branches. Optical
formation fills these products after preparation.

The general staged contract is:

1. `prepare_wfs_optics` / `form_wfs_optical_products!`
2. `prepare_wfs_acquisition` / `acquire_wfs_observation!`
3. `prepare_wfs_estimation` / `estimate_wfs_measurement!` when the WFS owner
   provides an estimation stage

For built-in Shack–Hartmann, Pyramid, Bi-O-edge, Zernike and Curvature
optics, use `prepare_wfs_optics` for construction. This includes spectral
and path bundles where supported. Starting with 0.7 the public types
support inspection and dispatch. Their positional constructors and field
layouts are internal. Replace direct construction with the following calls
for a Pyramid stage with an existing sensor, source and pupil.

```julia
using AdaptiveOpticsSim.WavefrontSensors

front = PyramidOpticalFrontEnd(sensor, source)
rate = photon_rate_map(front, pupil)
stage = prepare_wfs_optics(front, pupil, rate)
plan = WavefrontSensors.wfs_optics_plan(stage)
@assert plan isa WavefrontSensors.PyramidOpticsPlan
@assert WavefrontSensors.wfs_optical_products(stage) === rate
form_wfs_optical_products!(rate, pupil, stage)
```

Preparation chooses the binning strategy from the actual storage and
device. Reuse the stage as input samples change. Prepare again after
replacing a bound input or output or changing the optical configuration.
The plan accessor returns the existing plan, including the bundle plan
for a multi-product stage. Custom front ends keep their existing protocol.

For Curvature sensing, `defocus_rms_nm` is an RMS optical path difference.
The two branch phases are ±2π (OPD_rms / λ) Z₄, where Z₄ is the unit-RMS
defocus polynomial and OPD_rms and λ use the same units. For example,
500 nm RMS at 750 nm gives a defocus coefficient of ±⅔ wave.
A pupil takes its wavelength from the source. An incoming `ElectricField`
carries its wavelength in its monochromatic channel.

`WFSObservation` and `WFSMeasurement` are typed products with explicit
metadata and units.
`RelativeIlluminationValidSubapertures(peak_fraction=0.5)` selects
Shack–Hartmann layout cells relative to peak illumination.

The AOS Shack–Hartmann, Pyramid, Bi-O-edge, and Zernike surfaces implement
stages 1 and 2 only.
Their complete detector observations are package boundaries; maintained
operational estimation is provided by FilterGraphAlgorithms. Registered
FilterGraphAlgorithms provides the Zernike complete-frame normalized
pupil-signal estimator and the Curvature paired-image and paired-channel
estimators; FilterGraphs provides their graph runtime. AOS Curvature
ends at complete detector acquisition. AOS LiFT provides physical forward
prediction and an analytic Jacobian callback; registered
`AdaptiveOpticsCalibration.PhaseRetrieval` owns inverse policies, solves,
products, and diagnostics through its direct API. LiFT is a phase-retrieval
workflow, not a slope or centroid estimator. AOS has no
weighted-centroid estimator or graph surface. The explicitly named
`geometric_wavefront_slopes!` operation remains available for plant truth and
reference calculations, not as a detector-derived RTC measurement.

The AOS `LiFTObservation` retains its AOS metadata and observation contract.
`PhaseRetrieval.LiFTSpecification(forward, observation)` checks that the
observation belongs to the physical forward contract and transfers its domain
and read-noise metadata into the AOC specification. Callers provide
`PhaseRetrieval.LiFTInputs(observation.values)` to AdaptiveOpticsCalibration.
Use `prepare_lift_forward_model` to create the forward owner. In 0.7,
`LiFTForwardModel(forward)` checks this owner and its backend before
retaining the plan. Raw plan and owner constructors and direct conversion
from a plan are unavailable. Callers using the model directly still
validate observation compatibility. See
[`examples/tutorials/lift.jl`](../examples/tutorials/lift.jl) for the registered
CPU direct API workflow. Accelerator execution requires an explicit
`AdaptiveOpticsCalibration.KernelExecution` policy.

A prepared four-pupil LGS optics plan owns the sodium-profile kernel derived
during preparation. To change sodium-layer altitudes or relative weights,
construct the changed `LGSSource` and prepare a new optics plan; profile changes
are not a repeated-path cache refresh.

## Calibration And RTC Integration

~~~julia
using AdaptiveOpticsSim.Calibration
~~~

`Calibration` owns simulated interaction-response acquisition, physical
calibration observables, modal bases, fitting, plant-side runtime
materialization, and identification workflows.
Its qualified-public `ModalOPDExpansionPlan` and `combine_basis!` form the
advanced prepared plant-graph executor; routine users construct modal OPD
products through the calibration workflow instead of importing these names.
Reusable inverse methods and compact-SVD products come from
`AdaptiveOpticsCalibration.Reconstructors`. Common AOS entry points include
`interaction_matrix` and `modal_basis`. Compose modal-basis construction,
plant response acquisition, and inverse construction explicitly so the AOC
numerical products remain separate from AOS plant behavior.

Pass the measurement callback first. This example records a calibrated
projection of the pupil OPD in a caller-supplied `WFSMeasurement` vector.

```julia
using AdaptiveOpticsSim.Calibration: interaction_matrix
using AdaptiveOpticsSim.Optics: opd_map
using AdaptiveOpticsSim.WavefrontSensors: measurement_storage
using LinearAlgebra: mul!

response = interaction_matrix(dm, measurement, pupil) do product, input
    mul!(measurement_storage(product), projection, vec(opd_map(input)))
end
```

`interaction_matrix(measure!, dm, measurement, pupil, commands)` uses the
columns of `commands` as perturbations. Omitting them probes each actuator.
Both this operation and
`Calibration.compute_meta_sensitivity_matrix(measure!, tel, dm, measurement, basis)`
restore the measurement vector on success or failure. Use
`Calibration.interaction_matrix!(measure!, out, dm, measurement, pupil)`
to fill `out` and keep the final measurement. The callback owns any additional
sensor, detector or estimator state.

With `push_pull_observations`, supply a host zonal or Hadamard probe and
an optional `ModalBasis`. A spatial sinusoidal probe takes a
`SpatialSinusoidalSpecification` instead of a modal transform. Its calibrated
columns are derivatives along the normalized sine and cosine modes. Use
mirror precision for the spatial geometry and amplitudes. All three paths
stage one exposure at a time. Place the measurement, pupil, mirror and any
modal transform on the same device. AOC estimates the derivative from the
complete set of signed observations.

`Calibration.prepare_projected_reconstruction(observations, C, N; valid, rtol,
command_modes=B, folded=true)` returns a prepared AOC action. C is the host
noise covariance and N contains nuisance measurements. Supply either B or
`calibration_slopes`. Apply the result with AOC `process!` to a residual WFS
vector on the observation backend.

`KarhunenLoeveBasis` is owned by
`AdaptiveOpticsCalibration.ModalBases`. AOS supplies the physical DM map,
pupil measure and atmospheric OPD covariance. Cold eigensolves use host
geometry or measured samples. AOS returns the requested modes and command
transform on the runtime backend. Use `basis_from_m2c` when the sampled
modes themselves are required.

For NCPA, acquire a physical sampled basis in AOS, pass that basis, explicit
modal coefficients, and pupil support to
`AdaptiveOpticsCalibration.ModalBases.ModalOPDExpansion`, then construct
`Optics.NCPA` from the returned OPD matrix. The numerical product does not
choose an optical branch or normalize a stochastic coefficient profile;
the composing workflow owns those choices. See
[`examples/tutorials/ncpa.jl`](../examples/tutorials/ncpa.jl).

The maintained cross-package reference is
[`examples/integrations/filter_graph_algorithms/`](../examples/integrations/filter_graph_algorithms/),
where AOS supplies the plant and FilterGraphAlgorithms and FilterGraphs supply
the RTC chain. The composing fixture is CPU-resident and retains concrete
floating-point element types and caller-owned arrays for allocation-free
execution. AOS and FGA qualify their accelerator paths independently; the
fixture does not claim shared device storage or one captured graph across
packages.

For Pyramid complete-image modal optical gains, AOS supplies the physical
modulation-cycle image with `pyramid_modulation_frame` or
`pyramid_modulation_frame!` and exposes its matching sampled complex
transmission through `pyramid_focal_mask`. The returned mask is borrowed; pass
it, an explicitly aligned modal basis, and a reference image to
`AdaptiveOpticsCalibration.OpticalGains.GainSensingSpecification`, then
prepare `GainSensing()` and process each complete current frame through
`GainSensingInputs`. AOC copies the calibration inputs during preparation. AOS
does not provide a gain-sensing camera, calibration state, or optical-gain
estimator.

## Tomography

~~~julia
using AdaptiveOpticsSim.Tomography
~~~

Tomography owns guide-star and layer geometry, model-based or
interaction-matrix reconstruction, fitting, and cold DM command-matrix
projection. Use `build_reconstructor` and
`assemble_reconstructor_and_fitting` to prepare matrices for an external RTC.
FilterGraphAlgorithms applies these matrices to incoming
measurements and produces per-frame commands. CPU covariance reconstruction
uses AdaptiveOpticsCalibration's explicit-array numerical solve; AOS retains
the physical covariance construction, wavelength conversion, slope ordering,
sampled DM influence construction, and command-matrix composition. The cold
CPU fitting pseudoinverse also uses AdaptiveOpticsCalibration's compact-SVD
inverse; AOS retains the physical `TomographyFitting` adapter and its legacy
threshold convention. The GPU covariance build path retains its existing solve
pending separate accelerator qualification.

With the same atmosphere, asterism, WFS and optimization geometry as the
dense builder, prepare the action once.

~~~julia
import AdaptiveOpticsCalibration as AOC
import AdaptiveOpticsSim.Tomography as TM

prepared = TM.prepare_tomographic_reconstruction(TM.ModelBasedTomography(),
    atmosphere, asterism, wfs, tomography; rtol=1e-8, max_iterations=160)
fit = AOC.process(prepared.plan, slopes)
wavefront_m = fit.estimate
~~~

The example uses Float64 simulation slopes in x then y order within each
guide. Select tolerance for the working precision. For a measured response,
pass `TM.InteractionMatrixTomography(), P, grid_mask` before the physical
parameters. Use a host matrix and host mask. The result then has the same
unscaled convention as the measured dense builder. The returned host
`grid_mask` identifies the column-major fit order. An unconverged solve
throws. No command matrix, slope reordering or DM fitting is implicit.

### Calibration with bounded storage

See the [validation guide](backend-validation-guide.md#paired-calibration-validation)
to test changes across both packages. The examples use a
model-based preparation, the same WFS geometry and a matching DM.

~~~julia
prepared = TM.prepare_tomographic_reconstruction(TM.ModelBasedTomography(),
    atmosphere, asterism, wfs, tomography; rtol=1e-8, max_iterations=160,
    radial_samples=4097)
fit = AOC.Reconstructors.IterativeFit(rtol=1e-8, max_iterations=100)
action = TM.prepare_tomographic_commands(prepared, dm, wfs, fit;
    slope_order=TM.SimulationSlopes(), scaling_factor=1.65e7)
result = action(slopes)
commands = result.commands
~~~

Select slope order and scaling to match the existing command builder.
The returned command vector already includes its negative sign. The
`phase` and `fit` results report the two residuals separately.
For CUDA pass the same GPU build backend to both preparations and supply
device slopes. A single fit can also use `TM.masked_influence(dm, mask)`
directly with the AOC solver. The mask is a square host array with the
original column-major row convention. The solver requires a positive
iteration limit. Damping and iteration tolerance have different meanings
from the dense singular-value cutoff.

* For signed zonal or Hadamard acquisition, pass the probe and optional
  modal basis to `Calibration.interaction_matrix(measure!, mirror, measurement,
  pupil, probe, basis)`. The callback and failure restoration match
  `push_pull_observations`. Only the derivative is returned.
* `Calibration.partial_kl_basis(mirror, tel, atm, seed; n_modes, rtol,
  max_iterations)` takes a command-by-trial block on the mirror device.
  Apply its `synthesis` with AOC to obtain just the desired OPD. A
  representative starting span matters, particularly for clustered modes.
* `WavefrontSensors.prepare_lift_step(forward, coefficients, modes, variance;
  rtol, max_iterations)` prepares a single physical photon-rate update.
  Mode indices are a host vector. Coefficients in metres and squared
  photon-rate variances share the forward backend. Pass an image to AOC
  and add the returned `commands` at the selected mode indices.
* `Calibration.prepare_influence_correction(mirror, X, Y; rtol, max_rank,
  local_correction)` pairs actuator commands with sampled OPDs in metres.
  The optional local map supplies known defects. Apply the returned plan
  or its adjoint with AOC. Use independent probes and noise to choose rank.

### Physical operator inputs

Keep each borrowed mode map fixed for the lifetime of its prepared users.

* Pass `partial_kl_basis(...).synthesis` or a real sample-by-mode matrix
  to `WavefrontSensors.prepare_lift_forward_model`. The same map supplies
  full OPD, selected Jacobian columns, directional steps and electric
  field control. Use dimensionless modes and coefficients in metres.
* Pass an AOC `ProbeBlocks` plan to the callback form of
  `Calibration.prepare_influence_correction`. Supply the probe on the
  mirror device. Signed rows 2j−1 and 2j form one pair.
* `Optics.prepare_zernike_map(tel, ZernikeOpticBasis(ids); cached=[2,1])`
  caches column positions 2 and 1. Leave the cache empty to evaluate all
  modes from polar coordinates. Use `ModalControllableOptic(tel, map)`
  or apply the map and adjoint with `mul!`. Use the original pupil.
  The sampled convention orders azimuthal indices from −n to n by twos
  within each radial order. Normalization centers the masked column using
  the mean over the pupil and divides by its population standard deviation.
* Choose `fit_action=:fused` for direct weighted prediction, or
  `fit_action=:fft` with `fft_covariance=true` when the guide and fit
  layer scales and orientations agree. After preparing a command action,
  allocate `work = Tomography.allocate_command_workspace(action)`.
  `Tomography.tomographic_commands!(work, action, slopes)` returns
  `work.commands`, overwritten on reuse. Check `work.phase` and `work.fit`
  for solver diagnostics. `Tomography.materialize_command_matrix(action)`
  solves once per slope. Validate the resulting approximation on fresh
  slopes before using dense products.
* `Calibration.prepare_spectral_gains(mask, modes, reference; block_size,
  cached=Int[])` accepts a flattened mode matrix or partial KL synthesis.
  Use an even square grid aligned with the focal mask. Pass an AOC
  `OpticalGains.GainSensingInputs` with each complete current frame.
* `Calibration.prepare_projected_reconstruction(response, variances,
  nuisance, trial; valid, rtol, scale, folded=false, command_modes=nothing)`
  uses forward and adjoint response products. Supply device arrays in sensor
  order and a command trial basis in actuator order. For a restricted trial,
  `scale` is the largest valid whitened singular value before nuisance
  rejection. Check `plan.diagnostics` and test on independent slopes.

### Streaming and directional calibration

Use `AdaptiveOpticsCalibration.process(plan, input)` for numerical products.

* `Calibration.prepare_influence_correction(measure!, dm, commands; rtol,
  max_rank, local_correction=nothing)` uses prescribed actuator columns and
  their negatives. Write one raw full OPD in metres to `measure!(out, dm)`.
  A change in applied command invalidates the cycle. The mirror's command,
  actuator and OPD buffers are restored even on failure. The plan borrows
  the influence model and local correction. Keep both fixed.
* `Tomography.prepare_tomographic_reconstruction` accepts
  `fft_covariance=true` for guides sharing each layer's lattice. Translations
  and holes in the common mask are supported. For differently rotated grids
  leave the flag off. Choose FFT or `radial_samples`, and optionally set
  `preconditioner_block` to group consecutive slopes for block Jacobi.
  The solver checks the original system before accepting an estimate.
* `Calibration.prepare_weighted_fit(dm, W, B; rtol, max_iterations, damping=1)`
  fits a full OPD vector s. It returns `commands` a = Bz minimizing
  ‖W(Da − s)‖² + damping² ‖z‖². Positive vectors specify diagonal factors.
  Supply the whitening factor and prior square root on the mirror device.
* `WavefrontSensors.prepare_lift_step` accepts `directional=true` to
  propagate one perturbation or adjoint by FFT. Use an identity mapping
  and a point source without object blur. For electric field conjugation,
  `WavefrontSensors.prepare_field_control(forward, coefficients, modes,
  target, weights, command_weights; regularization, rtol, max_iterations)`
  uses the same optics. Supply a complex target and nonnegative intensity
  weights on the pre-binning focal grid. Process a measured complex field.
  The positive command weights penalize squared stroke. There are no box
  constraints. Use a controllable region such as a one-sided dark hole.
  With a pure phase perturbation the total intensity on a full unitary FFT
  grid is conserved. Targeting zero across that grid can yield a vanishing
  gradient and an ill-conditioned relative stopping test.
  Both return selected increments in metres. Use a fresh
  plan and workspace when relinearizing. Keep the borrowed basis fixed.
* `Calibration.estimate_registration(measure!, observed!, tel, dm, measurement,
  basis; misregistration_zero, epsilon, field_order, amplitude)` takes a
  grid-backed Gaussian mirror. Write one raw response to `amplitude * basis[:, j]`
  in `observed!(out, j)`. Use the same measurement units and ordering as
  `measure!`. The result includes `field_order`, `field_units` and a host
  `estimate` with AOC parameter offsets and rank diagnostics.
* `Calibration.prepare_mirror_representation(dm, choice, measurements;
  alternatives=(;))` accepts an AOC `Reconstructors.RepresentationChoice`.
  Key measurements by `:native`, `:dense` or names in `alternatives`.
  Each value supplies `setup`, `apply`, `bytes`, `error` and `backend`
  from `Backends.compute_device(dm.state.coefs)`. Supply zero-argument
  builders for other measured representations, including factored or hybrid
  maps. Only the selected builder runs. Compare equivalent responses for
  the same device and workload, including setup and peak live storage.

## Algorithm Graphs

~~~julia
using AdaptiveOpticsSim.AlgorithmGraphs
~~~

### Definitions

- `AlgorithmNodeDefinition`
- `AlgorithmGraphDefinition`
- `GraphInputDefinition` and `GraphOutputDefinition`
- `AlgorithmLink` and `DelayedAlgorithmLink`
- `algorithm_node`, `algorithm_graph`, `graph_input`, `graph_output`,
  `link`, and `delayed_link`

Use `load_algorithm_graph(path; bindings=...)` to compile a versioned YAML graph
(after `using YAML` activates the optional extension)
or construct the same definition directly in Julia.

### Sharing an optical relay

Use `optical_train_node` in a Julia graph to expose a coherent junction.
Plan the relay once and use its output metadata to declare both branches.
This avoids preparing temporary fields and FFTs during graph construction.

```julia
relay = Optics.OpticalTrainPlan(input,
    m -> Optics.FresnelPropagationPlan(m; distance_m=17.0),
    m -> Optics.FresnelPropagationPlan(m; distance_m=3.0))
junction = Optics.propagation_output_metadata(relay)
science = Optics.FraunhoferPropagationPlan(junction)
sensor = Optics.OpticalTrainPlan(junction,
    m -> Optics.FresnelPropagationPlan(m; distance_m=-2.0),
    Optics.FraunhoferPropagationPlan)
nodes = (
    optical_train_node(:relay, relay; input_schema="incident/1", output_schema="relay/1"),
    optical_train_node(:science, science; input_schema="relay/1", output_schema="focal/1"),
    optical_train_node(:sensor, sensor; input_schema="relay/1", output_schema="image/1",
        output=IntensityMap))
definition = algorithm_graph(nodes;
    inputs=(graph_input(:light, :relay => :input, input.values),),
    links=(link(:relay => :output, :science => :input),
           link(:relay => :output, :sensor => :input)),
    outputs=(graph_output(:field, :science => :output),
             graph_output(:image, :sensor => :output)))
graph = prepare_algorithm_graph(definition; target=Backends.compute_device(input.values))
step_graph!(graph)
```

Both consumers read the same relay buffer. Each prepared node has its own
FFT scratch and intermediate fields. Direct and delayed links between train
nodes check the full plane metadata, including wavelength, sampling, origin
and radiometry. Raw input arrays and initial delay values must already follow
the declared physical convention. Reset clears the graph outputs in place
and preserves the caller's input.

Standalone `Optics.propagate!` completes before returning. Inside a graph,
native Fresnel and Fraunhofer stages enqueue on the prepared stream and
share the graph's completion wait. With `step_graph_async!`, wait for the
ticket before reading the outputs or changing the input.

On CUDA and AMDGPU, a graph containing `optical_train_node` automatically
requires `CapturedGraphExecution()`. Preparation records the whole frame,
including both branches and any delayed links. It rejects explicit stream
policies and fails if any stage or other node cannot be captured.
Use `AlgorithmGraphs.copyto_graph_input!` to update the bound samples between
frames. CPU graphs and standalone propagation can use custom stages.

### Prepared input copies

`AlgorithmGraphs.copyto_graph_input!(graph, name::Symbol, source::AbstractArray)`
copies into an existing input under its prepared device context. Shape and
element type must match; units, schema, binding and model time remain unchanged.
The single writer must finish any pending graph ticket before copying. Failed
graphs reject copies until reset. Validation errors leave storage unchanged;
a copy/device error makes the graph fail until reset, without rolling back
partial input values. Keep source production complete and source storage stable
until the subsequent graph completion. This preserves prepared stream ordering
for ordinary and captured execution without exposing backend context internals.

### Output snapshots

Bind a completed frame output with `AlgorithmGraphs.prepare_graph_output_snapshot`.
The producer calls `AlgorithmGraphs.try_snapshot!` before the next step.
On a successful `AlgorithmGraphs.poll_snapshot!`, the consumer can read
`snapshot_values` and `snapshot_metadata` until `release_snapshot!`.
Stop both participants before calling `reset_snapshot!` or `close`.

### Native Nodes

Factory functions include:

- `multilayer_atmosphere_opd_node`
- `spatial_ao_residual_node` with `Atmospheres.SpatialAORejection`
- `deformable_mirror_surface_node`
- `gaussian_mirror_node`
- `grid_gaussian_mirror_node`
- `pupil_opd_composition_node`
- `shack_hartmann_rate_node` and `pyramid_rate_node`
- `ccd_acquisition_node`, `cmos_acquisition_node`, and
  `emccd_acquisition_node`
- `ingaas_acquisition_node` for complete-frame acquisition on an
  explicit metric pixel grid and integrated spectral channel
- `hgcdte_avalanche_acquisition_node` for linear avalanche acquisition
- `pixel_mtf_node` for a caller-calibrated response on exact image buffers
- `pixel_integration_node` for CPU rectangular overlap integration from
  cell-integrated flux to an explicitly registered detector grid. Both shapes,
  `(y,x)` metre pitches, fractional one-based center pixels and quantity schemas
  are required. YAML types are `pixel_integration_f32` and
  `pixel_integration_f64`. No cropped flux is renormalized. Its
  `optical_sampling_m` method requires square output pixels.
- `modal_opd_expansion_node`
- `second_order_response_node` for an explicit unity-static-gain mechanical
  response before modal expansion or other physical coordinate use

The built-in `detector_frame_layout_f32` graph selector places a Float32
`detector_frame` into a zero-padded `frame` at an explicit zero-based
`origin`. Configure `input_size` and `output_size` in `(rows, columns)` order,
`scale`, `bias`, `input_schema`, and `output_schema`. Optional `range` clamps
the affine result; `rounding: nearest_even` then rounds ties to even.
`output_element_type: uint16` requires nearest-even rounding and integral range
bounds within 0:65535; the default output type is Float32. Each declared shape
is bounded to 512 MiB using Float32 element width. CPU execution supports
one-based views, and CUDA/AMDGPU execution supports fixed-address capture.

`Optics.SecondOrderResponsePlan(; natural_frequency_hz, damping_ratio,
sample_period_s, T=Float32)` prepares exact zero-order-hold coefficients for
independent coordinates. In 0.7, construct the plan from these physical
parameters. Positional construction from unchecked coefficients and direct
assembly of state and storage are no longer available.
`prepare_second_order_response(input, plan; output)`
binds distinct same-precision vectors and zero-initialized persistent position
and velocity. `advance_response!` emits the end-of-hold position;
`reset_response!` restores rest without replacing storage. The graph adapter's
`:input` and `:output` use one caller-declared `schema` and `count`. Applications
must match `sample_period_s` to their graph cadence and declare whether chosen
frequency/damping parameters are provisional or measured. No instrument values,
extra pure delay, or controller filter are supplied. Host stream and CUDA
captured execution are covered by focused response tests.

`ingaas_acquisition_node` declares one complete-frame, global-shutter
InGaAs acquisition. The photon-rate input is cell-integrated photons per
second on a metric detector grid, and `spectral_channel` explicitly identifies
the already integrated passband. The node uses scalar effective-band QE; if an
upstream spectral response already includes QE, set detector QE to one. It
preserves the frame axes and applies its declared exposure, noise, gain, dark
current, glow, saturation, and optional quantization. Pixel MTF remains a
separate upstream operation. Captured execution is restricted to the admitted
full-frame null-persistence and null-nonlinearity path.

`hgcdte_avalanche_acquisition_node` uses the same metric photon-rate
and frame contracts for `HgCdTeAvalancheArraySensor`, including caller-supplied
SAPHIRA configurations. It prepares the existing numerical detector with
single-read sampling. `avalanche_gain` multiplies charge before read noise;
`gain` is the separate post-readout conversion gain. `full_well_e` bounds
multiplied charge. `excess_noise_factor` uses F = E[M²]/E[M]², with F = 1
deterministic. `multiplication_model` accepts the CPU conditional-Gamma reference
or the clipped-Gaussian approximation described in the glossary. No empirical
camera defaults are supplied. CPU stream execution is covered; accelerator
capture qualification is unchanged.

The built-in graph catalog stops at complete detector frames. For a maintained
Shack–Hartmann estimator and RTC composition, use the
[`filter_graph_algorithms` fixture](../examples/integrations/filter_graph_algorithms/),
where FilterGraphAlgorithms owns the RTC operations.

`builtin_graph_node_types()` reports the file-loader type map.

### Preparation And Execution

~~~julia
definition = load_algorithm_graph(path; bindings=bindings)
graph = prepare_algorithm_graph(definition)
step_graph!(graph)
reset_graph!(graph)
~~~

`StreamGraphExecution()` is the default unless a node requires capture.
A graph with independent branches and no capture requirement may
declare bounded coarse execution groups. On CUDA or AMDGPU, nodes in each group
use distinct retained streams; the host preserves the same schedule serially:

~~~julia
graph = prepare_algorithm_graph(
    definition;
    target,
    execution=GroupedStreamGraphExecution(
        (:guide_star_1, :guide_star_2),
        (:wfs_1, :wfs_2),
        (:tomography,),
    ),
)
~~~

Flattened group names must exactly match declaration order, and direct links
must cross group boundaries. Grouped execution uses fixed reusable device
events; it does not infer groups or create CPU tasks.

On CUDA or AMDGPU, an application may instead request native command-graph
replay when every node in the graph is explicitly qualified:

~~~julia
graph = prepare_algorithm_graph(
    definition;
    target,
    execution=CapturedGraphExecution(),
)

captured_graph_node_count(graph)
~~~

Capture is strict: preparation records the complete node sequence and
delayed-link commits as one native graph, and fails when any node is unqualified
or when the selected backend cannot capture the operation. The current built-in
qualified operations are the finite multilayer-atmosphere node, coordinate and
regular-grid Gaussian DM evaluation, pupil-OPD composition, diffractive
Shack-Hartmann rate formation, and Pyramid rate formation with either
maintained modulation strategy. On CUDA and AMDGPU, optical train nodes consisting
entirely of native Fresnel and Fraunhofer stages also qualify. Unit-binning
full-frame CCD, global-shutter CMOS, and linear sequential EMCCD acquisition
nodes qualify for their built-in simple response models. The coordinate-Gaussian node currently
qualifies only with the built-in linear-static actuator response. Preparation
rejects richer or unsupported detector and actuator models instead of mixing
stream execution into the captured graph. A downstream package must qualify its
complete instrument graph separately.

Dense and measured influence-matrix deformable-mirror nodes also admit capture
with the built-in linear-static, clipping, and actuator-health stages or their
static compositions. Preparation retains the multiplication coefficients for
replay. Stateful or custom actuator stages need separate qualification.

`step_graph!` completes the frame before returning. Advanced GPU applications
may use the bounded capacity-one split boundary:

~~~julia
ticket = step_graph_async!(graph)
wait_graph_step!(ticket)
~~~

`graph_step_pending(graph)` reports ticket ownership. The committed
`graph_step_sequence(graph)` changes only after the wait succeeds. Do not read
outputs or mutate inputs while a ticket is pending.

Use `prepared_graph_node` for qualified inspection. Node adapters implement the
public `graph_node_ports`, `prepare_graph_node`, `step_graph_node!`, and
`reset_graph_node!` protocol. An adapter may additionally specialize
`enqueue_graph_node!` to defer a proven same-context completion boundary; the
default calls `step_graph_node!`. `graph_node_capture_capability` remains
conservative unless an adapter proves fixed addresses, device-resident evolving
state, and replay without host mutation, allocation, result queries, or
synchronization.

### Model Time

`ModelTimestamp` and `ModelDuration` are exact integer-nanosecond values.
`PeriodicSchedule` maps frame sequence to time. Drivers include
`FixedStepModelTimeDriver`, `PreparedBoundaryModelTimeDriver`, and captured
timestamp drivers. Use `step_graph_at!` when a graph step must receive an
explicit model timestamp.

### Lockstep HIL

The [reference sensor graph](user-guide.md#yaml-graphs) publishes
`:wfs_frame`. Supply a complete array `rtc_command` for the returned sequence.

~~~julia
boundary = prepare_graph_hil_boundary(
    graph;
    command_input=:dm_command,
    frame_output=:wfs_frame,
)

sequence = step_hil_frame!(boundary)
frame = hil_frame_buffer(boundary)
copyto!(hil_command_buffer(boundary), rtc_command)
adopt_hil_command!(boundary, sequence)
~~~

The boundary exchanges complete host arrays. Before stepping again, use
`adopt_hil_command!` to accept the same-sequence response or
`discard_hil_command!` to keep the active command. The caller owns transport
and wall-clock pacing.

For calibration runs that hold one probe over several exposures, use
`prepare_graph_calibration_boundary`, `adopt_hil_probe!`,
`step_hil_exposure!`, and `step_hil_exposure_at!`. The probe sequence is a
positive, strictly advancing `UInt64`, separate from graph exposure sequence.
Each accepted exposure advances the graph and optional model-time driver once;
writing the host command buffer does not adopt a new probe. The caller owns
transport completion, settling, exposure duration, and response aggregation.
`PreparedGraphCalibrationBoundary` is the supported advanced owner type.

## Optional Integrations

Optional GPU packages extend `Backends` and covered scientific operations.
Proper.jl is application-owned; see
[`proper-integration-guide.md`](proper-integration-guide.md). Plotting belongs
in the companion `AdaptiveOpticsSimPlots.jl` package.

### Zernike indexing

Use `Optics.ZernikeOpticBasis(ids; indexing=:noll)` to import Noll indices.
For example, Noll 4 denotes defocus. Existing coefficient sets retain
the default sequential convention, where defocus is 5. The conversion
preserves column order and leaves normalization unchanged.

### Bounded optical workflows

Existing dense entry points retain their defaults.

* Use `WavefrontSensors.prepare_directional_lift(forward, initial, modes, variance;
  rtol, max_iterations, step_atol, outer_iterations, damping)` and
  `AOC.process(plan, photon_rate)`. The selected modes are one-based host
  indices in increment order. The returned coefficients include unselected
  initial values. Use an unmapped point source, fixed variance and physical
  rates. Each workspace owns its FFT scratch.
* Construct independent `Optics.prepare_field_response` owners in wavelength
  order. `Optics.prepare_directional_response(owners, modes; intensity=false)`
  accepts a tuple and a real mode matrix on the incident grid. Apply with
  `mul!` or its adjoint. Stack complex targets in the same channel order for
  AOC DirectionalEFC and build fresh owners for each solver workspace. Use
  `intensity=true` for real intensity changes. This supports sampled masks,
  perfect and Lyot coronagraphs and matrix Fourier propagation. The optional
  `block_size` batches mode products and reuses optical scratch per direction.
* Inside an AOC ProbeStream acquisition callback, call
  `Calibration.stream_pairwise!(consume!, expose!, apply!, base, plus, minus;
  samples)`. Convert each realized command minus its realized baseline to
  a complex offset. Submit the two offsets and intensities as one-column
  PairwiseProbeInputs before returning from the callback. The final baseline
  request cannot rewind actuator or detector dynamics.
* `Optics.prepare_measured_influences(cube, prototype; sampling...)` uses
  the host geometry of `resample_measured_influences`. It keeps scaled
  planes and interpolation weights in the prototype precision and device.
  Use one operator per concurrent caller. Wrap it in MeasuredInfluenceFunctions
  to snapshot it in a mirror. Fit residuals with
  `Calibration.prepare_influence_correction` on signed probes. Evaluate
  held-out OPD and storage before choosing the retained rank. A small
  target grid may favor the existing dense representation.
* `Optics.empirical_influence_basis(kernel, centers; support)` builds the
  sparse translated basis B for calibration. Use odd kernel dimensions,
  one-based pixel coordinates in OPD array-axis order and a square Boolean
  mask. Bilinear translation uses zero outside the kernel. Each column of
  `centers` denotes one site. Register the data before preparation.
* `Optics.prepare_empirical_influences(kernel, centers, C; support, piston, T)`
  retains the kernel and sparse mixing coefficients. For realized commands
  `u`, the result produces `B * (C * u) + vec(support) * dot(piston, u)`.
  Omit `piston` for zero offset. Use matching Float32 or Float64 CPU vectors
  for the forward and adjoint products, with one operator per concurrent
  caller. A mirror snapshots this operator and requires identity
  misregistration. Keep the physical command order in the columns of C.
  The example uses a unit-center kernel and metres OPD per input unit.

  ```julia
  import AdaptiveOpticsSim.Optics as O
  using SparseArrays
  kernel = [0.1 0.3 0.1; 0.4 1.0 0.35; 0.1 0.25 0.1]
  centers = [3.0 7.0; 5.0 5.0]
  support = trues(8, 8)
  C = sparse([1e-6 -3e-8; 2e-8 9e-7])
  M = O.prepare_empirical_influences(kernel, centers, C; support)
  tel = O.Telescope(; resolution=8, diameter=1.0)
  topology = O.SampledActuatorTopology([-0.5 0.5; 0.0 0.0])
  dm = O.DeformableMirror(tel; topology, influence_model=O.MeasuredInfluenceFunctions(M))
  O.set_command!(dm, [0.1, -0.2])
  O.update_surface!(dm)
  O.surface_opd(dm)
  ```

  To calibrate C, use `AdaptiveOpticsCalibration.InfluenceFunctions` with
  signed poke maps. Estimate a template from illuminated sites. Use the
  complete site set to build B, then fit `LocalCoupling` with a sparse
  Boolean sites × commands pattern and a training mask within `support`.
  Pass the fitted `coupling` and `piston` together. Compare on withheld
  OPD samples and mixed commands before replacing full measured maps.
  Compact storage trades additional interpolation work for memory.

* Pass `block_size` to `Calibration.partial_kl_basis` for batched padded FFTs
  or to `Calibration.prepare_projected_reconstruction` for matrix products.
  Use width one for vector-only response maps. Projected fits still retain
  the reduced trial products and KL still solves the reduced problem on CPU.
* Set `compact=true` on InfinitePhaseScreen or InfiniteMultiLayerAtmosphere
  to omit the four sets of covariance diagnostics after factorization.
  Cold factorization still needs those arrays. No stochastic approximation
  or change to random draws is involved.

See `test/bounded_optics.jl` for executable CPU and CUDA examples.
