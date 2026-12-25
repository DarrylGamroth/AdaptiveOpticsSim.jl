# Proper.jl Integration Guide

Status: active

## Purpose

This guide records the maintained boundary between `AdaptiveOpticsSim.jl` and
`Proper.jl` for HIL-style coronagraph and science-arm simulations.

Use this when:

- `AdaptiveOpticsSim.jl` owns plant state, WFS products, application of complete
  PDM commands, and DM-to-OPD modeling
- `Proper.jl` owns an external wave-optics science prescription
- both packages may run on CPU, CUDA, or AMDGPU without unnecessary host/device
  transfers

## Native declarative scalar optical trains

AOS provides the optional `AdaptiveOpticsSimProperExt` extension. Load `Proper`
and use the same `AlgorithmGraphs.load_algorithm_graph` and definition/component
tooling as other AOS instruments. YAML remains an independently optional I/O
extension; neither Proper nor YAML is a core dependency.

```julia
using AdaptiveOpticsSim.AlgorithmGraphs, Proper, YAML

definition = load_algorithm_graph("science.yaml";
    bindings=(pupil_opd=opd_m, pupil_amplitude=amplitude))
graph = prepare_algorithm_graph(definition)
step_graph!(graph)
pitch_m = optical_sampling_m(AlgorithmGraphs.prepared_graph_node(graph, :optics))
```

Use `reset_graph!(graph)` to repeat a run with the existing graph. For a
second instance, `prepare_algorithm_graph(definition; reuse=graph)` can
share the fixed masks and reference surfaces of scalar trains on the
same device. This requires an idle, healthy source graph and the same
optical plan under the same node name. A changed prescription is prepared
afresh. Each graph owns its wavefront, FFT scratch, outputs and execution
state. Input and parameter arrays still come from the definition. Supply
separate bindings if the graphs need independent inputs.

The built-in node types are `proper_optical_train_f64` and
`proper_optical_train_f32`. They use the same fixed train schema and differ in
input/output precision. An application constructing nodes directly can call
`proper_optical_train_node_factory(; T=Float64)(name, config, (;))`. Without
`using Proper`, construction raises `AlgorithmGraphError`.

The scalar train requires Proper 0.4.7 or later in the 0.4 series. Both
precisions use Float64 for wavelength, axial position, waist location,
native sampling and quadratic phase coefficients. A short distance to a
waist is a difference of two absolute positions. Rounding those positions
to Float32 can move the focus even when the field itself is well resolved.
The Float32 train retains ComplexF32 fields, FFT plans and phase factors.
On qualified CUDA grids the factors can be stored as two axes when their
product reproduces every entry of the phase table at field precision.
Supply physical parameters at their original precision. Converting a
previously rounded Float32 coordinate to Float64 cannot recover its digits.

```yaml
schema_version: 1
name: science
nodes:
- name: optics
  type: proper_optical_train_f64
  config:
    resolution: 256
    pupil_resolution: 128
    diameter_m: 0.012
    wavelength_um: 1.55
    steps:
    - {op: lens, focal_length_m: 0.2, name: focusing lens}
    - {op: propagate, distance_m: 0.2}
    - op: circular_mask
      mode: transmit
      circles:
      - {radius_m: 0.0005, x_m: 0.0, y_m: 0.0}
inputs:
- {name: opd, destination: optics.pupil_opd, binding: pupil_opd}
- {name: amplitude, destination: optics.pupil_amplitude, binding: pupil_amplitude}
outputs:
- {name: intensity, source: optics.output}
```

`resolution`, `diameter_m`, `wavelength_um` and `steps` are required.
Propagation `resolution` must be even: Proper 0.4 does not preserve the declared
central sample on odd output grids. Odd pupil sizes are supported on even grids.
`pupil_resolution` defaults to `resolution` and must fit inside it. Centered
input OPD and field amplitude are zero-padded with matching central samples,
without resampling. Input spacing is `diameter_m / pupil_resolution`; the
beam-diameter fraction is fixed to `pupil_resolution / resolution`. Output is
always the square propagation grid.

`output_quantity` defaults to `intensity`. Selecting `electric_field` changes
`:output` to a dimensionless `Complex{T}` field on that same centered grid;
`abs2` of its values equals the ordinary intensity output. The default field
schema is `org.adaptiveopticssim.electric-field/1`. Input amplitude and every
phase screen are applied exactly once. Output is copied into a distinct graph
buffer, including when Proper's internal FFT field aliases scratch storage.
No source photon scale, phase extraction or phase unwrapping is performed.
Complex output currently requires a scalar train without `channels` or
`output_sampling_m`, and cold preparation rejects a spherical-reference exit.
Proper's signed `prop_get_refradius` is meaningful for phase restoration only
when its reference surface is spherical; a nonzero value alone does not imply
a missing quadratic phase. An explicit physical conversion is required before
support for spherical-reference field output can be added.

`optical_sampling_m(node.config)` derives the native scalar output pitch from
the immutable plan on the host during cold composition. It also checks the
selected output reference before downstream grids are declared. The prepared
owner reports that same frozen pitch before and after execution.

The generic `ideal_pupil_relay_node` maps such a field to an explicitly declared
ideal receiving pupil. Its `input_size`, `output_size`, `input_sampling_m`,
`output_sampling_m`, `wavelength_m`, and scientific schemas are required. The
`axes` permutation defaults to `(2,1)`, converting Proper `(y,x)` order to
native AOS `(x,y)` order. Both grids locate zero on sample `fld(size,2)+1` on
each axis, even when a dimension is even. Cropping aligns those exact samples
and supports odd or even dimensions without shifting the physical origin by
half a sample. Input and output pitches are in their own array-axis order;
after permutation their ratios must give the same isotropic magnification.

This initial relay copies a bounded centered window one sample per sample.
It performs no interpolation, source scaling, aperture multiplication or phase
reference conversion. Retained complex amplitudes and phases remain unchanged;
light outside the window is discarded without renormalization. An output grid
that needs interpolation, anamorphic magnification or intersample-centered
coordinates requires a different explicitly supported contract. The declared
pitches and wavelength describe the ideal optical mapping; they do not infer
an as-built instrument registration or verify an upstream array's provenance.
A receiving photon-rate WFS must apply the declared source photon scale once,
including the telescope-to-relay pupil magnification when its source irradiance
is specified at a telescope entrance.

Each scalar operation optionally accepts
`name` as provenance:

| Operation | Required parameters |
| --- | --- |
| `propagate` | signed `distance_m` |
| `propagate_to_focus` | signed `offset_m` added to the instantaneous distance to focus |
| `lens` | nonzero signed `focal_length_m` |
| `circular_aperture`, `circular_obscuration` | positive `radius_m` |
| `multiply` | field `amplitude` in [0,1] |
| `circular_mask` | `mode: transmit` or `reflect`; `circles` containing positive `radius_m`, `x_m`, `y_m` |
| `sampled_mask` | Cold `amplitude` binding role, optional mutually exclusive `phase` (radians) or `opd` (metres) role, optional `resampling: bilinear` or `band_limited`, `sampling_m: [dy,dx]`, `center_pixel: [row,column]`, `outside_amplitude`, and `outside_phase_rad` |
| `add_opd` | Runtime `input` port name, `name`, `size`, `axes`, `sampling_m`, `center_pixel`, `schema`, and `outside_opd_m`; see below |

Circle coordinates are in metres in the current optical plane: x increases
with columns and y with rows; the origin is sample `fld(resolution,2)+1` on
each axis. Circle masks form a hard-edge union. Reflection uses its binary
complement, so complementary branches conserve power at mask samples.
Preparation traces scalar geometry to create masks at each plane's sampling.

Sampled masks use ordinary node construction bindings, not filenames in the
propagation node. The node's `bindings` maps each role to an application-loaded
array. The cold factory validates and snapshots real amplitude in `[0,1]` and
optional phase in radians or OPD in metres into fixed-size storage. OPD becomes
`cis(2π·OPD/λ)` at each train or spectral-channel wavelength. The caller applies
any mirror surface-to-OPD factor and sign before binding; the node adds none.
Logical axes are row=y,
column=x; `center_pixel` is the one-based optical-axis location in that array.
Preparation performs bilinear interpolation of complex transmission at the
actual plane sampling, with the explicit outside field contributing per neighbor.
It does not interpolate phase angles. Optional `resampling: band_limited`
filters the Fourier transform of the complex multiplier minus its outside field
with `exp(−(f²/fc²)²⁰)`, where `fc = 0.9/(2·output_pitch)`, then evaluates the
retained Fourier series on the output grid. Frequencies at or beyond `1.5fc` on
either axis are omitted; samples outside the source footprint use the declared
outside field. This cold phasor resampling follows spectre masks.py at commit
336ba8db23a14b75e500c95f1472f102b1257b87 (also used by SPIDERSSim physical15).
It has no wavelength-independent phase approximation. Source
arrays and files can be released after construction. Stepping performs no I/O.

Runtime sampled OPD steps add changing real OPD maps in metres at explicit
positions in a scalar train. They use graph inputs, with at most 64 distinct
roles; each role is used by one step and cannot replace an existing train port.
For example, a native AOS `[x,y]` input is declared as:

```yaml
- op: add_opd
  name: tweeter OPD
  input: tweeter_opd
  size: [240, 240]
  axes: [2, 1]
  sampling_m: [0.00007333333333333333, 0.00007333333333333333]
  center_pixel: [120.5, 120.5]
  schema: example.dm-opd-metres/1
  outside_opd_m: 0
```

`size` gives the original input dimensions. `axes` explicitly permutes them to
Proper `(y,x)` order and must be `[1,2]` or `[2,1]`. Physical sample pitches
`sampling_m: [dy,dx]` are finite and positive, and `center_pixel: [row,column]`
locates the optical axis in that permuted grid. Each input sample at `(i,j)` is
therefore at `((i-center_row)*dy,(j-center_column)*dx)` in metres. The schema is
an explicit nonempty string; input precision follows the train.

Cold preparation traces the train and freezes bilinear interpolation at each
step's actual Proper sampling. Outside neighbors contribute the declared finite
`outside_opd_m`. Execution interpolates OPD values, then applies
`cis(2π·OPD/λ)` to the retained complex wavefront with no extra reflection factor
or sign reversal. It performs no input snapshot or propagation restart. Input
values may change between completed steps; their bindings and geometry remain
fixed until preparation is repeated. Supplying a correction both at the entrance
and through `add_opd` applies it twice.

When a prepared device train has a preceding FFT, its final field write
can also apply the live screen. Each FFT sample maps to one centered OPD
pixel. The join interpolates that pixel once, retains its value in metres
and applies the phase after the outgoing propagation factors and fixed
surfaces. The CPU reference evaluates these steps separately.

Runtime OPD steps require a scalar train on CPU, CUDA or AMDGPU. Preparation
rejects configurations that combine runtime OPD steps with `channels` or
`output_sampling_m`. Trains with runtime OPD steps or `pupil_grid`
admit at most 256 total optical steps. They do not declare measured optical
registration or a wavefront-sensor handoff.

The optional `pupil_grid` configuration declares a sampled entrance pupil grid
for both entrance OPD and field amplitude. This is useful when the source arrays
use native AOS `[x,y]` axes or an optical axis between samples:

```yaml
pupil_grid:
  size: [240, 240]
  axes: [2, 1]
  sampling_m: [0.00016666666666666666, 0.00016666666666666666]
  center_pixel: [120.5, 120.5]
```

`size` must match the current square `pupil_resolution` entrance ports.
`axes`, `sampling_m` and `center_pixel` have the same explicit physical meanings
as runtime OPD steps. One cold bilinear mapping samples the real OPD and real
field amplitude separately, with zero outside support, before Proper forms the
complex entrance field. These declarations describe sampling at the existing
entrance plane. Omitting `pupil_grid` preserves the direct padding convention.
The option works with or without runtime OPD steps and has the same scalar-train
and device requirements. CUDA and AMDGPU store the interpolation coefficients
on the device and warm the complete train before capture. Input values may
change between captured replays. The maps, bindings and scratch addresses stay fixed.

The shared instrument loader supports physical `optical_masks.<name>.<port>`
responses for `transmitted` and `reflected` ports. Each response declares
`amplitude` and optional `phase` FITS references, `sampling_m`, `center_pixel`,
`outside_amplitude` and `outside_phase_rad`. Each FITS reference specifies
`path`, `sha256`, `hdu`, `axes`, `type` and logical `shape`. The binding type is
Float32 or Float64; it need not equal the source FITS BITPIX type. A response
with phase data requires a matching `wavelength_m`; no chromatic phase scaling
is inferred. Select it with `{kind: fits, mask: <name>}` for `apodizer`,
`focal_plane` or `lyot` in the shared simulation mask settings. The Lyot role
uses the physical optical path's port; measured reflection is not synthesized
as a complement. Selected mask files join the generated provenance receipt.
Every declared circle must contain at least one represented sample on that
plane; an off-grid or unresolved circle raises a preparation error. This
numerical support check does not establish convergence or incident signal.
Unknown fields, unsupported operations, nonfinite values and numerical booleans
are rejected. Configuration never evaluates Julia source.

Ports default to `org.adaptiveopticssim.pupil-opd/1`,
`org.adaptiveopticssim.pupil-amplitude/1`, and
`org.adaptiveopticssim.optical-intensity/1`; override them with
`pupil_opd_schema`, `pupil_amplitude_schema`, and `output_schema`. The fixed
operations are deterministic and have no random-state configuration.

Output is squared field amplitude without per-path normalization, photon-rate
scaling or detector integration. After a graph step, `optical_sampling_m(owner)`
returns square physical sample width in metres on both axes. For a scalar train,
query after a completed step: this reads the retained wavefront's current sampling.
CUDA preparation traces the train while cold to initialize FFT plans and stable
field addresses, so its geometry may already describe the output before replay.
Detector pixel integration, exposure timing,
noise, throughput and photometry belong to their declared AOS components.

Optional `channels` changes the node to polychromatic propagation. Each of
1–64 channel mappings requires `wavelength_um`, nonnegative `weight`, and its
complete `steps`; optional `transmission` defaults to one and lies in `[0,1]`.
Weights have a finite positive sum and are normalized as photon-number source
fractions. Transmission multiplies these fractions without renormalization.
The top-level wavelength and steps remain required and define the reference
physical detector grid by default; they add no separate intensity contribution. Resolution,
pupil sampling, diameter, port schemas and mask-role bindings remain common.
Bindings include mask roles used by the reference or any channel train.

Optional `output_sampling_m` declares a finite positive square output-cell pitch
in metres, overriding reference-train sampling. This keeps the physical detector
grid fixed when the selected central wavelength changes. With this field and no
`channels`, the node maps one channel using the top-level wavelength and steps
with unit source weight and transmission. Both CPU and CUDA execute this mapping;
without this field or channels, scalar behavior remains unchanged. The value must
remain finite and positive at the selected Float32 or Float64 precision.

Each channel propagates the same entrance OPD and amplitude through its full
scalar train, preserving coherent interference within that field. Channels are
added incoherently after conservative physical cell-overlap mapping. For each
axis, a sample at `(i-fld(resolution,2)-1)*pitch` owns a cell extending half a
pitch on either side. The two-dimensional mapping coefficient is the overlap
area divided by source cell area, treating the scalar sample's power as uniform
within that cell. Fully covered source power is conserved; power beyond the
reference support is discarded without normalization. This is a finite-volume
approximation, so sampling convergence must be checked for sharp PSFs or masks.
Identical grids use exact direct addition. Preparation traces reference and
channel geometry and freezes overlap coefficients; stepping performs no I/O.
`optical_sampling_m` for this owner returns the declared fixed pitch, or reference
output sampling when no fixed pitch is supplied, even before the first step.
CUDA resampling uses prepared sparse destination tables and two ordered gather
kernels, with one writer per destination cell and no floating-point atomics.
The existing scalar configuration and output arithmetic are unchanged.

This is a centered scalar approximation. It does not infer mask
fabrication data, global fold orientation, polarization or off-axis aberrations.
Instrument data owns those assumptions and calibration identity. CPU numerical
checks do not qualify acquisition deadlines or physical devices.

Scalar trains, including runtime OPD steps and explicit entrance grids, and
polychromatic trains support `CapturedGraphExecution` on CUDA and AMDGPU.
Shape, buffer identities, wavelength samples,
propagation steps, masks and resampling geometry remain fixed until rebuilding;
device OPD and amplitude contents may change each frame. Preparation retains
FFT plans and stable field storage. It converts fixed circular and sampled masks
from centered optical coordinates to FFT order once. Each frame multiplies the
complex field directly by those coefficients. The outer AOS graph captures the
complete pipeline.

The accelerator forms the entrance field
in one kernel. It samples each centered amplitude and OPD map, saves both
samples in the existing padded buffers and writes A exp(2πi OPD/λ) in FFT
order. A sampled entrance uses the same bilinear interpolation tables as
the CPU path. A direct entrance writes zeros outside the pupil on every
step, even when a mirror reused the OPD buffer on the previous step.

The extension uses Proper's internal `_begin_entrance!` because the public
`prop_begin!` overload does not take the prepared phase, interpolation
tables or retained buffers. Keep the CPU calculation as the comparison
path.

The AMDGPU selector `test/amdgpu_proper_capture.jl` compares CPU, streamed
AMDGPU and captured HIP replay in Float32/Float64, including changing pupil
inputs, sampled masks, signed propagation, unequal spectral sampling,
attenuation, clipped support, reset and retained FFT storage and plans.
The separate path also uses a kernel to copy the entrance arrays when the
pupil fills the optical grid. This keeps the operation inside HIP capture.
The runtime OPD selector for HIP capture is `test/amdgpu_proper_runtime_opd.jl`.

The hardware selectors `test/cuda_proper_optical_train.jl` and
`test/cuda_proper_spectrum.jl` compare CPU, streamed CUDA and captured replay on
Float32/Float64 with changing inputs, masks, signed propagation, unequal spectral
sampling, attenuation, clipped support and reset. They cover numerical
and capture behavior. RTC deadlines require separate measurements.

The scalar selector includes `test/cuda_proper_runtime_opd.jl`, which checks
real bilinear interpolation
against an independent tent-basis reference and compares CPU, streamed CUDA and
captured runtime OPD/entrance-grid trains in both precisions. It covers changing
entrance and screen values, rectangular source grids, both axis permutations,
fractional centers, sampled masks, reset and retained buffer identities. The
qualified small-grid fixtures allocate no device memory during streamed steps
or captured replay, and no Julia heap memory during warmed captured replay.

Run the optional CPU target with `julia --project=test/proper test/proper/runtests.jl`
after instantiating that environment. It checks missing-dependency rejection,
YAML loading, direct Proper agreement, physical sampling, padding, phase/flux
response and complementary mask power.

## Sequential ZEMAX preparation

`Optics.Zemax.inspect(path; configurations=[3, 5])` reads a bounded UTF-16LE,
MM sequential ZMX snapshot. Omit `configurations` to inspect the saved
configuration. It applies supported fixed multi-configuration values and linear
numeric pickups, preserving editor row order including comments. Thermal thickness
pickups are admitted only when a shared fixed environment and planar air endpoints
prove zero thermal change; other solves are rejected. System operands remain
metadata and do not turn automatic surface footprints into apertures. Inspection
does not run a ray trace. Configuration numbers belong to the authored recipe.

To inventory possible internal reflections, use the active surface IDs from
the branch recipe. Set the propagation sign immediately before the first
selected surface. Each mirror in the range reverses it.

```julia
branch = only(Optics.Zemax.inspect(path; configurations=[1])["configurations"])
rows = Optics.Zemax.ghost_candidates(branch; first_surface=1, last_surface=12,
    initial_direction=1)
plates = filter(r -> r.status == :plate, rows)
```

Each `Optics.Zemax.GhostCandidate` records the front and back IDs, glass,
direction-corrected thickness in metres and raw coating records. Only
`:plate` identifies planar standard faces bounding one isolated glass interval
in local coordinates. Check incidence, clear apertures and surface treatments
yourself. Empty coating records mean unknown response. Keep repeated passes
separate and identify shared physical components before combining fields.
Review `:coordinate_break`, `:surface_type`, `:curved`, `:compound`, `:mirror`,
`:separation`, `:placeholder` and `:truncated` rows separately. The inventory
does not trace rays or find ghosts between separate elements.

For a subsystem inside a larger simulation, use
`Optics.Zemax.prepare_component(root, recipe, branch; settings, diameter_m, frozen=false)`.
It returns native PROPER `config`, reduced-angle `diagnostics` matrices at the
selected surfaces, exact input `sources` hashes and explicit `assumptions`.
It checks the instrument's original ZMX and the recipe's AGF inputs at every cold
preparation. It writes no files and needs YAML, without requiring Proper or RTC.
With `frozen=true`, it validates generated provenance and reads the resolved ZMX
and glass snapshots. It still evaluates the original recipe for the selected
resolution, pupil resolution, wavelength, temperature and incident diameter.
Missing or stale generated data raises a regeneration error.
The caller puts the configuration into an ordinary `proper_optical_train_f32` or
`proper_optical_train_f64` node alongside its other components.

Version-2 subsystem recipes have exactly these fields:

```yaml
schema_version: 2
catalogs:
  - path: catalogs/SCHOTT.AGF
    sha256: <exact SHA-256>
conversion:
  first_surface: 48
  initial_direction: 1
  powered_mirrors: [50, 52, 66, 70]
branches:
  common_relay:
    configuration_id: 1
    last_surface: 77
assumptions:
  - Explicit design provenance and approximation choices.
```

Paths are relative to the instrument root, outside `generated/`; catalogs are
ordered, with the first matching glass name selected. `catalog_archive` is
optional for this mode. Settings contain `resolution`, `pupil_resolution`,
`wavelength_um` and `temperature_c`; `diameter_m` is the incident beam diameter.
The subsystem must start in air/vacuum. It ends before the last surface's outgoing
thickness. Every selected curved mirror requires explicit admission. Multiple
mirrors use unfolded reduced-angle power `−2dn c`, where `d` is incoming axial
direction; reflection reverses `d`. Translation is `d Δz/n`. Manual circular
apertures are retained; transverse tilts/decenters, conic aberrations and other
aperture shapes are explicitly omitted. These are centered scalar reference
models, requiring optical validation before scientific performance claims.

A graph-bearing authored `simulation/definition.yaml` can declare these
preparations inside its `components`. `Optics.Zemax.prepare(root)` then writes
`generated/optics/{resolved,glasses,provenance}.yaml`, `generated/simulation.yaml`,
and `generated/<mode>.yaml` for every authored mode. File graph paths are relative
to the instrument root; inline graph mappings are also supported. Generated mode
files contain the raw symbolic graph, including references that the runtime
resolves from selected settings, profiles, responses and components. The generated
execution definition preserves the source sections, changes graph paths to their
generated copies, identifies `../simulation/definition.yaml` through
`optical_model: {format: zemax, source: ../simulation/definition.yaml}`, and makes
its instrument reference relative to the generated definition. Source files are
never rewritten. Multiple imported components can use distinct recipes and
branches from the same physical prescription. The resolved snapshot includes the
union of selected configurations; the version-2 glass snapshot stores each
recipe's ordered catalog selection independently. Explicit catalog hashes supply
this mode's glass inputs, so `catalog_dir` is unnecessary.

The following standalone workflow remains useful when the complete authored
definition consists of optical paths rather than importing one subsystem.

With YAML loaded, `Optics.Zemax.prepare(root)` reads the authoritative
`instrument.yaml` and authored `simulation/definition.yaml`. The source definition
selects preparation instead of graphs:

```yaml
instrument: ../instrument.yaml
preparation:
  kind: zemax
  recipe: zemax.yaml
```

The recipe path is relative to the source definition and must remain inside the
instrument root, outside `generated/`. Its name is configurable. The definition
retains the ordinary shared simulation settings, defaults, schemas, profiles and
bindings. Preparation deep-copies those values into `generated/simulation.yaml`,
removes `preparation`, adds root-relative graph paths such as `generated/scc.yaml`
and `generated/llowfs.yaml`, and makes its `instrument` path relative to that
prepared definition. The ordinary shared runtime loader consumes the prepared
definition. Full source instrument validation belongs to the RTC tooling; AOS
checks the preparation contract without requiring RTC as a dependency.

Standalone definitions may select
`defaults.precision: Float32` or `Float64`.
Omitting it retains Float64 and the existing generated graph bytes. Preparation
selects `proper_optical_train_f32` or `proper_optical_train_f64`; declared
`pupil_opd` and `pupil_amplitude` bindings must explicitly use the matching
`type`. Mismatches and variants with a different precision reject before writes.
Other authored Proper components continue to select precision through their
existing node type. Precision changes require matching calibration identity and
validation of image, flux and modal-response accuracy; they do not change grid,
masks, timing, gain or physical detector geometry.

`Optics.Zemax.load_model(path)` loads the strict version-1 conversion recipe
without loading Proper. Its exact top-level fields are `schema_version`,
`catalog_order`, `conversion`, `branches`, and `assumptions`. `conversion` contains
`first_surface`, `input_lens_surface`, `input_focal_parameter` (a native parameter
key string), `focal_mask_surface`, `oap_surface`, and `apodizer_surface`. Each named
`branches` entry contains exactly `configuration_id`, `detector_surface`, and
`lyot_surface`. Branch names match physical `optical_paths` names and use
lower-case filename stems. Each physical path references a sensor by its
independent ID and selects `lyot_stop_port: transmitted` or `reflected`. Physical
routing does not select ZEMAX configurations or surfaces. Apodizer, focal-mask and
Lyot surfaces must be distinct. Surface IDs are nonnegative integers,
configuration IDs are positive integers, and all selected surfaces must be active
within each branch's first-surface-to-detector interval.

The recipe is limited to 1 MiB, 1–16 branches, 1–64 distinct catalog filenames,
256 assumptions, and 4096 bytes per string. Unknown fields, numerical booleans,
duplicate YAML mapping keys, and multiple documents are rejected. The returned
mapping has bounded concrete value types; no recipe field evaluates Julia code.

Physical `optical_prescription` paths are relative to the instrument root. The
prescription contains exactly `format: zemax`, `path`, `sha256`, and
`catalog_archive: {path, sha256}`. Keep supplied ZMX and frozen archive bytes outside
`generated/`. Preparation inspects the original ZMX using the recipe's selected
configuration IDs and writes `generated/optics/resolved.yaml` automatically. With
`catalog_dir` pointing to caller-supplied extracted AGF catalogs, one call builds
all generated outputs from a fresh source tree. The catalog snapshot is always
`generated/optics/glasses.yaml`; without `catalog_dir`, preparation reuses this
frozen snapshot and fails with extraction guidance if it is absent or its catalog
order differs from the recipe. Catalog
metadata binds the declared archive hash and individual AGF hashes; it does not
prove that the supplied directory was extracted from that archive. Archive
extraction is external to AOS.

Preparation checks root containment, matching branch names, required active
surfaces, train conversion, output collisions and symlink aliases before writing
any output. All derived assets stay within a real `generated/` root. Authored
sources cannot declare both `graphs` and `preparation`, select unknown preparation
fields or kinds, or identify a different instrument.

`Optics.Zemax.train` consumes the caller's explicit branch selection and required
`lyot_mode` keyword (`transmit` or `reflect`); `prepare` maps the physical Lyot stop
port to that backend mode. The generated `generated/optics/provenance.yaml`
receipt hashes the exact authored and frozen snapshot source set, selected graphs,
and a distinct `execution: {path, sha256}` entry for `generated/simulation.yaml`.
`Optics.Zemax.validate_provenance(root)` reads frozen artifacts and checks those
hashes and compares parsed generated graph and execution content with their
deterministic source-derived documents. Updating a receipt hash alone cannot
admit changed generated topology or execution settings. Validation never
regenerates files or invokes a formatter.

Run the instrument's `tools/prepare-proper.jl <instrument>` wrapper; supply
`--catalog-dir <extracted-catalogs>` when regenerating glass data. Standalone
`yamlfmt` formats generated documents; programmatic callers can use
`yamlfmt=nothing` to write ordered YAML without an external formatter. Do not edit
generated documents directly. `inspect` and `write_inspection` remain available
for standalone inspection.

Conversion is centered and paraxial: STANDARD refraction, flat TILTSURF surfaces,
signed axial coordinate breaks, and explicitly selected input-lens and OAP
idealizations. Transverse tilts/decenters are omitted. Unsupported surface types
and unmodeled curved mirrors are rejected. The authored conversion rules and
idealized masks require instrument-specific optical validation.

## External pupil observations

`AlgorithmGraphs.prepare_external_pupil` binds a named tuple of ordinary prepared
optical graphs on one compute device to independent `IntensityExposure` products.
Ordinary observation delivery uses the same `step_graph!` and `reset_graph!`
methods as other AOS callers.
`step_external_pupil!` accepts coherent host OPD/amplitude arrays, `ModelTimestamp`
and `ModelDuration`, with an explicit source domain, generation and sequence.
Adapters own packet formats and convert their receipts to these values.

Each sample declares piecewise-constant coverage. Propagation precedes intensity
integration; a complete exposure mean is the duration-weighted sum over its
covered model interval. Missing coverage, sample loss or a newer generation
invalidates partial exposures; duplicates and overlaps are rejected. Exposure
origins currently share model time zero. Optical graph input buffers are
uniformly Float32 or Float64 across every optical branch and chopping variant.
Mixed pupil precisions reject during preparation. Retained host staging uses the
selected type and rejects nonfinite conversions before changing exposure or
sequence state. Blocked OPD remains sanitized to zero. Propagation, Float64
exposure accumulation (including duration weighting) and optional
detector response use the selected device; emitted images are borrowed arrays
on that device. Graph stepping and completed exposure publication synchronize
before a consumer can use another stream or copy to the host. No physical
photometry or detector response is inferred.
Cross-quantity and input/output aliasing are rejected before execution.

`AlgorithmGraphs.compose_proper_camera_graph` returns an application-serializable
graph with terminal `pixel_integration_f32` after one scalar Float32 Proper
intensity node. Supply construction mask arrays through `bindings`; frame input
entries are copied without loading their arrays. Native optical pitch comes from
the factory plan rather than an instrument-specific sampling formula:

```julia
camera = AlgorithmGraphs.compose_proper_camera_graph(optical_graph;
    bindings=(; apodizer, lyot_stop), name="science_camera",
    output_shape=(221, 221), output_sampling_m=(15e-6, 15e-6),
    array_center_m=(0.0, 0.0), output_schema="example.relative-pixel-flux/1")
```

ROI shape, physical pitches and array center use logical `(row, column)` order.
The explicit `array_center_m` is the geometric ROI center relative to the optical
axis. Zero aligns those centers; even pixel counts then place the optical axis
at a half-integer pixel coordinate. A nonzero center shifts that coordinate by
`-array_center_m/output_sampling_m`. This composition assigns no measured ROI
origin, flux normalization, detector response or exposure. It preserves the
source graph, its bindings, and the `intensity` output name, and rejects existing
links or additional nodes and outputs.

Compatible scalar Proper paths can share an exactly equal optical prefix,
including a path followed by ordinary terminal pixel integration. Preparation
compares entrance geometry, wavelength, precision, ordered operations and mask
contents. One ordinary graph propagates the prefix and every private suffix;
branch products, exposures, chopping and detector cadence remain independent.
Unsupported topologies or aliases that would change staging order retain their
original execution. Unequal runtime prefix inputs also select the retained
independent graphs for that sample; suffix-only inputs stay branch-specific.
Both execution choices retain the requested stream or captured policy.

On CPU the shared train compares dense input arrays directly, stopping
at the first unequal value. It propagates the common field once, then
restores the fork geometry into each branch's private workspace in order.
The warmed comparison and branch traversal require no temporary Julia
arrays, even when the suffixes have different steps. Allocating user
callbacks and threaded FFT providers can still contribute to the full
step. See [CPU FFTW workers](extension-guide.md#cpu-fftw-workers).

On a GPU, each branch keeps its input planes, optical workspace and products on
the device. After staging the same host pupil into every branch for a sample,
the coordinated submission compares only the other shared inputs, such as DM
OPD. Direct submission of the shared graph also compares the pupil planes.
Each captured comparison returns one status byte per block to the host.

`AlgorithmGraphs.optical_execution_graph(prepared, name; unfringed=false)`
identifies the selected propagation graph. Before input processing and after
reset it returns the prepared shared graph when available. Metadata collected
then describes prepared coverage; a query after an admitted sample describes
its selected execution. Original branch graph sequences describe standalone
execution. Failed or pending steps in either retained execution choice block
further propagation until completion or reset, and product copies finish before
the shared graph publishes its sequence.

### Capturing a complete exposure on CUDA

`prepare_external_pupil` automatically composes a CUDA graph for each chopping
phase on eligible plants. A sample covering one aligned exposure for every
observation uses a single graph launch.

```julia
plant = prepare_external_pupil(graphs; exposure_durations, observations)
step_external_pupil!(emit, plant, opd, amplitude, timestamp, duration;
    domain, generation, sequence)
```

This mode requires equal exposure periods, coordinated scalar optics with
read-only sampling, captured CUDA graphs, a CUDA 12.3 or newer compiler and
a driver supporting CUDA 12.8 or newer. Each optional response must be a
single captured whole-frame detector. Each replay checks live prefix inputs on the GPU,
selects coordinated or independent propagation, then validates all active
intensities and photon rates before any exposure or detector can advance.
Only the three decision bytes return to the host for bookkeeping. Image arrays
remain on the device.

Callbacks borrow read-only images on their original branch streams in
observation order. The frame has already committed when the first callback
runs. An exception stops subsequent callbacks and leaves the frame committed.
Pass `interleave_callbacks=true` to `step_external_pupil!` when an earlier
callback must run before a later observation is integrated. Partial and
unaligned samples automatically use this order. Single-launch replay resumes
on the next complete aligned exposure.

Independent CUDA paths can also compose samples within a common exposure.
Every source interval still stages its own pupil and live mirror inputs.
Each sample strictly inside the exposure takes one graph launch. It checks
all selected paths before adding their intensities, weighted by the actual
interval in nanoseconds, to the Float64 accumulators. At the boundary the
first launch also finishes the first observation. The following observations
recheck their intensities after each callback. Each accumulator clears only
after its callback returns. The timing and order of delivery stay the same
as for ordinary per-observation integration.

This requires independent captured optical paths with read-only sampling,
device-visible validation and the same CUDA and response capabilities as
above. The overlap integrator still handles samples spanning two exposures,
coverage that starts mid-exposure, unequal periods, repeated use of one
graph, unsafe buffer sharing and custom nodes without these guarantees.
Set `interleave_callbacks=true`
to force ordinary per-observation integration.

### Detector responses

An observation can additionally bind a prepared response graph, with explicit
input/output names, `normalized_to_photon_rate`, metric `pixel_sampling_m`,
`exposure_duration_s` and `frame_schema`. The scale maps each mean relative
intensity sample to cell-integrated photons/s and includes the caller's spatial
and flux calibration. It is independent of the current image sum. Input shape,
pixel sampling and exposure duration must agree; no resampling is inferred.
Preparation probes and resets the optical graph to establish its final sampling.
The ordinary response graph can contain a calibrated `pixel_mtf` and detector
acquisition node. It executes once after each complete optical exposure, so
detector noise is not sampled at the pupil-input cadence. Missing coverage
produces no response, and input discontinuities reset response state. Emitted
detector frames carry their declared schema and quantity metadata.

Instrument tooling selects authored response graphs under optional
`observations.<path>` entries, references existing detector components, and uses
the same graph loader and FITS construction bindings. ZEMAX preparation retains
the authored response file and calibration identities in its receipt and adds
their graph keys to the execution definition. Response graph files remain
authored inputs outside `generated/`.

`IntensityExposure` also supports direct contiguous integration. Reset it at a
gap before adding more data; overlaps and gaps never count as complete coverage.
Input intensity must be real, finite, nonnegative, representable as Float64, and
independent of the exposure's accumulation and output storage.
Use `IntensityExposure(shape, duration; target=...)` for device accumulation;
input intensity must use that same device. CPU remains the default.
Its emitted image is borrowed until the next exposure update, so asynchronous
consumers must copy it.

The optional `test/amdgpu_external_pupil.jl` selector compares CPU and AMDGPU
scalar/spectral propagation, independent exposure timing, gaps/resets and
post-exposure detector response with scalar indexing disabled. This streamed
external-pupil path does not require native graph capture or qualify acquisition
deadlines. Keep AMDGPU/KA 0.10 validation separate from the existing CUDA/KA 0.9
pins; see [backend validation](backend-validation-guide.md).

## Recommended Ownership

Keep the packages loosely coupled.

- `AdaptiveOpticsSim.jl` should accept a complete PDM command at the plant
  boundary and update its physical state.
- `AdaptiveOpticsSim.jl` should convert actuator commands into a sampled OPD
  surface when its DM model is being used.
- `AdaptiveOpticsSim.jl` should own common AO-path aberrations and sampled
  path-specific NCPA when they are represented on its native planes.
- `Proper.jl` should receive the caller-owned path OPD/field and prepared pupil
  geometry needed by the science prescription; it should not receive or retain
  mutable telescope path storage.
- Neither package should depend directly on the other for core functionality.
  Keep integration examples and benchmarks at the application boundary unless a
  stable shared package is justified.

The preferred seam renders the current published atmosphere epoch and visible
optic surfaces into a caller-owned science-path product before calling Proper:

```julia
using AdaptiveOpticsSim.Optics

science_pupil = PupilFunction(sim.tel)
science_renderer = prepare_atmosphere_renderer(
    sim.atm, sim.tel, science_source(sim))
render_atmosphere!(science_pupil, science_renderer, sim.atm,
    current_epoch(sim.atm))
update_surface!(sim.optic)
apply_surface!(science_pupil, sim.optic, DMAdditive())

payload = CoronagraphPayload(
    opd_map(science_pupil),
    pupil_amplitude(science_pupil),
    sim.tel.params.diameter,
    focal_length_m,
    lyot_stop_norm,
)

external_image, sampling = prop_run(science_model; payload=payload)
```

This does not advance atmosphere time and may use a different prepared source
direction from the WFS path. A later HIL path executor can own and update the
same `science_pupil` directly. On return, the integration adapter must construct a
caller-owned `IntensityMap` whose metadata declares physical sampling,
centering/orientation, wavelength, backend/device, normalization, spatial
measure, and incoherent-addition policy. `prepare_detector_acquisition` accepts
that result only when it is a photon-arrival-rate product, or when a
dimensionless result has an explicit prepared photon-rate scale. The current
raw-array example is therefore an integration proving ground, not evidence that
an undeclared PROPER array has physical detector units. Detector exposure
duration is never folded into the payload, PROPER result, or conversion scale.
If `prop_run` returns fresh storage, copy it into the prepared map; do not replace
the map storage bound to its detector-acquisition plan.

The `payload=...` keyword is preferred for new Julia-native integrations.
`PASSVALUE` is a PROPER compatibility adapter and should be kept for upstream
ports or parity harnesses, not used as the default HIL interface.

## Prescription Shape

Use a typed payload and an ordinary keyword argument:

```julia
struct CoronagraphPayload{O,P,T}
    opd_m::O
    pupil::P
    diameter_m::T
    focal_length_m::T
    lyot_stop_norm::T
end

function coronagraph_prescription(λm, n; payload::CoronagraphPayload)
    wf = prop_begin(payload.diameter_m, λm, n; beam_diam_fraction=1.0)
    prop_multiply(wf, payload.pupil)
    prop_add_phase(wf, payload.opd_m)
    return prop_end(wf)
end
```

Use the direct `Proper.prop_dm(wf, dm_surface)` path only when the external
science prescription should own a DM surface internally. If the AO runtime has
already applied the DM, pass the total sampled OPD instead.

## Optional Proper Graph Node

`Proper.jl` remains outside the AdaptiveOpticsSim core dependency graph. The
optional `AdaptiveOpticsProperHIL.jl` companion exposes a
[`Proper propagation graph node`](./glossary.md):

```julia
using AdaptiveOpticsProperHIL
using AdaptiveOpticsSim
using AdaptiveOpticsSim.AlgorithmGraphs

configuration = ProperPropagationConfiguration(
    coronagraph_prescription;
    resolution=128,
    output_rows=128,
    output_columns=128,
    diameter_m=8.0f0,
    wavelength_um=1.65f0,
)
node = proper_propagation_node(:science_propagation, configuration)
```

The maintained node has two complete-frame inputs, `pupil_opd` and
`pupil_amplitude`, and one output. Its configuration fixes the prescription,
square propagation resolution, rectangular output shape, physical diameter,
wavelength, random seed, port schemas, and numeric type before execution.
`output_rows` and `output_columns` default to `resolution`.
`prepare_algorithm_graph(...; target=...)` selects the exact CPU or GPU device
for the complete graph. The default output schema is normalized intensity. A
different schema may be declared only when the prescription and downstream
integration actually satisfy that contract; the adapter does not invent a
crop, resampling rule, photon-rate scale, or detector exposure.

The adapter preserves the package ownership model:

- its immutable execution plan contains only the run-immutable prescription
  contract
- evolving random state has a distinct persistent owner and resets to the
  configured seed
- the `Proper.RunContext`, wavefront field, prescription-specific assets, and
  reusable scratch belong to the replaceable workspace owner
- `AlgorithmGraphs` preparation binds the final admitted graph input and output
  arrays exactly, so a graph step performs no frame copy at that node boundary

A prescription that needs masks, propagation plans, or other prepared assets
may specialize `prepare_proper_assets`. It must return a concrete named tuple;
the preparation hook receives both the square propagation resolution and the
declared output shape so it can prepare a target-resident mapping without
allocating during a graph step. The prescription owns the physical meaning of
that mapping; rectangular dimensions alone do not define detector sampling.
`reset_proper_assets!` resets any replaceable asset state at a serialized graph
boundary. The prescription remains an ordinary Julia function and receives the
prepared `pupil_opd`, `pupil_amplitude`, `diameter_m`, field, wavefront, output,
and run context as keyword arguments.

For a YAML-defined graph, the application explicitly admits the trusted Julia
prescription under a node-type name with `proper_propagation_node_factory` and
passes that factory in the loader's immutable `node_types` map. The YAML file
can select the admitted name and construction values, but it cannot resolve or
evaluate Julia code. Direct Julia graph construction remains available when a
SPIDERS prescription or topology is generated or conditional.

The companion contains separate LLOWFS and SCC topology examples. Applications
can express these topologies in the maintained YAML schema. An application
registers each node type
with `proper_propagation_node_factory(configuration)`, where the captured
configuration owns the trusted prescription and all physical values. The files
are separate because the simple executor invokes every node once per graph
step; the caller can therefore drive LLOWFS and SCC at different complete-frame
model-time boundaries. These files end at sensor observations. The primary HIL
loop publishes those observations through an external transport, receives one
complete PDM command from the external RTC, applies the measured DM response in
AOS, and then renders later path OPDs. An in-process RTC graph is useful for
reference tests, but it is not implicit in either SPIDERS sensor file.

One prepared Proper node is homogeneous in numeric type, array backend,
and exact device. A complete algorithm graph may connect different element
types through explicit conversion algorithms, but every array in one graph is
currently placed on one exact compute target. Neither the node nor the
graph inserts a fallback or transfer. A GPU-produced science frame therefore
reaches a CPU RTC or external transport client only through an explicit
application-owned device-to-host copy or prepared handoff after successful
graph publication.

Focused companion tests exercise square and rectangular outputs on CPU and
AMDGPU/CUDA hardware with GPU scalar indexing disabled. They establish
CPU/GPU numerical agreement, exact residency, graph buffer identity, explicit
host publication, and zero warmed Julia heap allocation on the CPU path. The
SPIDERS files are also loaded and stepped independently with test
prescriptions. These checks do not establish coronagraph fidelity, SPIDERS
end-to-end validity, detector response, observation labeling, service time,
acquisition cadence, or asynchronous failure isolation.

The node is usable today from Julia scripts and
`AdaptiveOpticsSim.AlgorithmGraphs`. Direct execution of Julia prescriptions in
PipeWire remains a separate Julia-host/module adapter problem. This graph-node
adapter does not turn Julia code into a native FGN shared-library plugin or
make a particular FGN implementation part of the AOS API.

## Signed intensity changes for calibration

For a fixed monochromatic train, subtracting two bright images can bury
small signals in rounding error. Prepare a private owner per optical
configuration from a graph with bound pupil OPD (metres) and amplitude.
The CPU interface accepts a scalar Proper intensity node with an optional
terminal pixel integrator. Use independent dense matrices of the train's
precision. Geometry remains Float64.

```julia
using AdaptiveOpticsSim, Proper
import AdaptiveOpticsSim.AlgorithmGraphs as AG

owner = AG.prepare_differential_intensity(definition)
change = similar(delta_opd, size(owner))
AG.differential_intensity!(change, owner, delta_opd)
```

Let P propagate the complex field, E₀ = P(A exp(iφ₀)) and
h = π ΔOPD / λ. Propagating signed amplitude 2 A sin(h) at phase φ₀ + h
gives B. The new field is E₀ + i B, so the exact intensity change is
|B|² − 2 Im(conj(E₀) B). The overlap integrator sums the signed changes
on the detector grid. Ordinary intensity graphs retain nonnegative flux
validation. No linear approximation in ΔOPD is required.

Each call uses an increment relative to the same snapshot. Reprepare
after changing amplitude, baseline OPD, wavelength, prescription or pixel
geometry. Prepare a separate owner per concurrent worker and per chop
phase. Combine registered intensities downstream. This calculation needs
the coherent model and cannot recover fields from recorded images or
include moving screens, spectral mixtures or nonlinear detector effects.

## NCPA Ownership

Use the native `NCPA` or `OPDMap` model for a static or slowly varying
aberration that is adequately represented as sampled pupil OPD. Apply it only
to the direct-Julia or graph branch that contains the aberration, with exact
pupil-plane metadata and an application-owned run copy. Do not also mutate the
same path storage manually or apply the same OPD inside the external
prescription.

Keep the NCPA inside the `Proper.jl` prescription when its behavior depends on
the detailed instrument relay, wavelength-dependent surfaces, amplitude
effects that depend on that relay, coronagraph planes, or propagation between
several physical optics. Do not also add a collapsed native NCPA map for the
same surfaces.

A useful HIL compromise is to derive a sampled NCPA surrogate from a detailed
`Proper.jl` model, validate the surrogate over the required wavelength and
field range, and use it on a high-rate native path. The full prescription can
still execute at science cadence or offline without blocking a WFS deadline.
When a prepared external executor is selected, it receives the pupil after
atmosphere materialization, native sampled aberrations, controllable surfaces,
and autonomous path optics; the core does not import or schedule `Proper.jl`.

## Conventions To Validate

Before treating a new instrument integration as supported, validate these
conventions with small deterministic cases:

- **Units:** the OPD handoff is in meters.
- **Radiometry:** declare whether the returned array is photon irradiance,
  cell-integrated photon rate, normalized intensity, contrast, or another
  quantity. Put that contract in `OpticalPlaneMetadata`; use an explicit
  normalized-to-photon-rate scale only when the conversion is physically
  defined. Validate conversion, represented cell measure, and photon
  conservation before detector acquisition with a non-unit exposure.
- **Spectral coordinates:** wavelength-dependent results may be summed by array
  index only when their physical focal grids are compatible and the declared
  combination is incoherent; otherwise retain a bundle or use an explicit
  prepared mapping.
- **Sign:** a positive OPD perturbation should produce the expected science
  response for piston, tilt, focus, and one actuator poke.
- **Centering:** array center conventions should match between the telescope
  grid and the Proper wavefront grid.
- **Orientation:** row/column orientation should be verified with asymmetric
  maps, not only circular pupils.
- **Pupil ownership:** pass the actual `AdaptiveOpticsSim.jl` pupil amplitude
  when spiders, segment gaps, central obstruction, or custom reflectivity
  matter.
- **Backend ownership:** if both sides use the same GPU backend, keep arrays on
  device and construct `Proper.RunContext(typeof(opd_map(science_pupil)))`.

These are integration-contract checks, not optional polish. They prevent a
model from looking numerically plausible while using the wrong sign or grid
orientation.

## Runtime Guidance

For repeated HIL execution:

1. Build and prepare the AO scenario once.
2. Build and prepare the Proper science model once.
3. Reuse a typed payload whose arrays point at the current caller-owned science-
   path product and whose geometry/radiometry metadata was validated during
   preparation.
4. Prepare the returned intensity-map and detector-acquisition contract once;
   retain incompatible wavelength grids as separate products unless an
   explicit mapping is prepared.
5. Update the command and propagate each frame. In the
   [coronagraph example](../examples/support/proper_hil_coronagraph_common.jl),
   `hil_step!(ctx)` runs `ao_step!(ctx)` followed by `science_step!(ctx)`.
   The latter calls `prop_run(ctx.science_model; payload=ctx.payload)`.
   For detector output, update the caller-owned map and execute the prepared
   detector acquisition.
6. Benchmark the combined command-to-pixels path on each claimed backend.

For a portable complete-frame graph, replace steps 2 and 5 with preparation of
the optional Proper graph node and one `step_graph!` call. Keep the complete
Proper path atomic: the prescription may evaluate every required optical plane
internally, while the graph publishes only its completed output frame.

Avoid host transfers in the frame loop. Use `Array(...)` only as an explicit
boundary when the AO runtime and science model intentionally live on different
backends.

## Installation For Examples

Proper.jl is an optional dependency. In an application environment with the
[project registry](../README.md#installation), install both packages and load
them to activate the extension.

```julia
using Pkg
Pkg.add(["AdaptiveOpticsSim", "Proper"])
using AdaptiveOpticsSim, Proper
```

For the companion scripts in an AOS checkout, use the
[Proper test environment](release-validation-runbook.md#optional-properjl-check).
To test local changes, use `Pkg.develop(path="../Proper.jl")` in a separate
application environment with a sibling checkout. Preserve the resolved
manifest with the experiment for reproducibility.

## Current Companion Files

- [`model-cookbook.md`](./model-cookbook.md), Recipe 8, shows the user-facing
  pattern.
- [`../examples/integrations/proper_hil_coronagraph.jl`](../examples/integrations/proper_hil_coronagraph.jl)
  is the runnable example.
- [`../examples/support/proper_hil_coronagraph_common.jl`](../examples/support/proper_hil_coronagraph_common.jl)
  contains the shared setup and prescription.
- [`../scripts/profile_proper_hil_coronagraph.jl`](../scripts/profile_proper_hil_coronagraph.jl)
  is the current seam benchmark.

## When Not To Use This Seam

Use native `AdaptiveOpticsSim.jl` science products instead when the science arm
is direct photon-arrival-rate image formation or detector simulation already
covered by the package.
Use `Proper.jl` when the science prescription needs PROPER-compatible
propagation, coronagraph masks, or a model already written in PROPER style.

## Compiled Multi-Path Models

For a new sequential prescription, the core [internal reflection
example](model-cookbook.md#trace-internal-reflections) enumerates ghost paths
and exposes their fields and delays on the CPU. A compiled model already
specifies its paths, gains and phases. Do not add them again.

The optional `compiled_optical_paths_f32` and `compiled_optical_paths_f64`
factories execute a frozen multi-path Fresnel model. Load `Proper`, `YAML` and
`FITSIO`; FITSIO remains a weak dependency. Model YAML binds every real or complex
matrix by its path, logical shape, numeric type, FITS HDUs and axis permutation.
The loader checks that these paths stay inside the model directory. Git can
verify the file contents when an application is installed from a pinned export.
Parsing and file reads happen during preparation. Execution retains concrete
plans, arrays, scratch and exact live input bindings.

```yaml
type: compiled_optical_paths_f32
bindings:
  entrance_reference_amplitude: pupil_reference
config:
  model_path: model/sky.yaml
  dm_grid:
    size: [128, 128]
    axes: [1, 2]
    sampling_m: [0.0002578125, 0.0002578125]
    center_pixel: [65, 65]
  pupil_grid:
    size: [102, 102]
    axes: [1, 2]
    sampling_m: [0.07764705882352942, 0.07764705882352942]
    center_pixel: [52, 52]
  entrance_amplitude_mode: reference_ratio
  summation: coherent_modes
```

`model_path` is resolved by the calling application; the factory does not infer an
instrument root. Live ports are `dm_opd` and `pupil_opd` in metres and
`pupil_amplitude` in field-amplitude units. Grid axes are integer permutations
into logical `[y,x]`; pitches and centers describe that permuted grid. Bilinear
metric maps use zero OPD and zero full amplitude outside input support. Their
input sample counts need not equal the compiled screen dimensions. The graph
input adapter supports serial and threaded CPU execution, plus stream or captured
graph execution on CUDA and AMDGPU. Accelerator preparation retains the live
grids, interpolation maps, reference amplitudes and ratio workspace on the
selected device. Capture records
only fixed-address work; input/support/ratio status is checked outside capture
before the graph publishes a completed step. Reset preserves the captured storage.
Other accelerator backends remain unsupported by this adapter.

For [ranked CPU scheduling](runtime-dataflow.md#complete-frame-algorithm-graphs), build
each profiling graph with independent inputs and the same optical model.
The cost key includes the model path, the SHA-256 digest of the model YAML,
precision, grids, output calibration, optical settings and, for
`reference_ratio`, a digest of the reference amplitude at execution precision.
Identical reference values in independent storage can reuse a profile.
Profiling and budget checks read the descriptor and hash the reference during
preparation. Ordinary frame execution does neither. Keep the referenced FITS
files frozen and include the artifact revision and representative input
conditions in the CPU replay `workload_key`. A graph with a single optical
node has no independent nodes for the scheduler to run concurrently.

For a single Float32 node without links or a pixel MTF, requesting only
`fringed` or only `unfringed` selects that product in both serial and threaded
CPU graphs. Profiling measures the same selection. An unfringed step still
computes any reference fields needed by a shared propagation prefix.

A sky model already contains its static pupil. `reference_ratio` therefore maps
input and reference amplitudes first and applies only their ratio. Equal maps
add no attenuation, including reference-zero samples. Nonzero input at a
reference-zero sample is rejected. A newly opaque sample inside transmitting
support is rejected. Regenerate the optical model for changed pupil support; the
adapter does not invent a separately interpolated opacity field or use `log(0)`.
The model's entrance normalization is preserved. Native log-attenuation
execution keeps a zero incident field zero; `reference_ratio` instead rejects
new opaque support as described above. A source/bench model retains its frozen internal entrance and ignores the
common live pupil ports. These are separate cold model selections.

`entrance_amplitude_mode: log_attenuation` instead interprets `pupil_amplitude`
as the legacy additional logarithmic attenuation `a` in `exp(−a)` and requires
no reference binding. The native API
`Optics.prepare_compiled_optical_paths(metadata, read_array; ...)` accepts
`entrance_attenuation` directly on the compiled screen grid. Its metadata and
reader are cold inputs and are not retained in execution ownership. Call
`Optics.propagate_compiled_optical_paths!` on the returned standalone owner.

Preparation shares identical leading operations among paths at the same spectral
anchor when they use the same frozen entrance and coefficient bindings. Each
execution recomputes that prefix from the current live inputs and copies its field
into the remaining branches, preserving their operation and spectral summation
order. Prepared prefix buffers stay on the selected device; no field is reused
across calls or wavelength anchors.

When two sampled masks surround a live screen and no checkpoint needs an
intermediate field, preparation can combine the three operations. The last
mask defines the smallest rectangle containing every nonzero coefficient at
field precision. Interpolation evaluates only those output rows and columns,
using every input sample. The field update applies the first mask, OPD phase,
optional entrance attenuation and final mask in order. It writes zero outside
the rectangle. Normalization and diffraction still use the full grid. A fully
opaque mask retains the ordinary evaluation.

Serial interpolation and resampling operations reuse scratch of matching
shape. Repeated entrance maps have separate storage when they must survive
until a later wavelength uses them. Sharing requires the same interpolation
operator and rectangle, and every invocation refreshes both real maps.

The three outputs are simultaneous deterministic relative intensities:
`fringed`, `unfringed` and `reference`. They do not implement temporal chopping,
exposure cadence, detector noise or physical radiometry. Select an output as a
graph's ordinary intensity product and let the acquisition owner select complete
exposures. `summation: path_pairs` preserves the source arithmetic;
`coherent_modes` uses shared nonnegative coherent-mode synthesis. A fitted
signed pixel-MTF filter can reintroduce signed output, so photon acquisition
requires a no-MTF model and an explicitly qualified downstream detector response.

A fitted model may already sample a calibrated detector ROI even when its
internal propagation metric differs from the detector's manufactured pixel
pitch. In that case declare the existing samples' detector coordinates explicitly:

```yaml
output_sampling_calibration:
  sampling_m: 0.000015
  provenance: "Application calibration record identifying this fitted ROI and its plate scale"
```

The calibration requires a finite positive square-pixel pitch representable in
the node's numeric type and nonempty provenance. `optical_sampling_m` then
reports this pitch for observation/detector validation. The prepared node retains
the declaration as `output_sampling_calibration`. Every output value and shape
remains unchanged; the compiled propagation and resampling operations still use
the compiled model's metric. This differs from a Proper train's
`output_sampling_m`, which performs numerical grid mapping. Omit the calibration
to retain the artifact's `dx_output` pitch. The declaration establishes neither
absolute full-sensor ROI origin nor physical radiometry or detector response.
The application must record the empirical plate-scale evidence supporting its
coordinate calibration; matching pixel counts alone is insufficient.

The cold compiler `tools/export_optical_paths.py` is derived from SPIDERSSim
b479871's physical15 exporter and imports pinned spectre/spiders-sim only during
preparation. Cold tools require Python3.11+, NumPy, Astropy, PyYAML and the pinned
spectre environment. Python/JAX are absent from Julia execution. It emits portable YAML,
typed content-addressed FITS arrays with generated headers and source hashes.
`tools/import_compiled_optical_model.py` auto-detects typed `model.yaml` or a
historical `manifest.toml` export (an explicit YAML filename is also accepted),
retaining frozen FITS bytes and recording their original identity; `--link` is
for validation storage only. Deployments copy their immutable artifacts normally.
Bench and sky profiles may share identical array files in one model directory.
The importer removes origin workstation paths from generated execution metadata
while retaining hashes of the original provenance. Existing source checkouts and
raw fitted files remain untouched.

For an already prepared, frozen typed YAML model, use
`python tools/import_compiled_optical_model.py SOURCE OUTPUT --preserve-metadata`.
This mode validates every FITS descriptor and payload, stages the array bytes,
and copies the source YAML bytes exactly, retaining the model hash and existing
import provenance needed by matched calibration. It rejects TOML and YAML that
needs path, reference or live-screen name normalization. `--name` selects a single
relative `.yaml` or `.yml` filename. Keep authored inputs separate from this
generated output; neither metadata nor arrays in the frozen source are rewritten.

Validate the numerical executor with `test/proper/compiled_paths.jl`; it includes
an independent centered Fresnel-equation fixture, artifact schema and metric
mapping checks, opaque-reference admission, changed-support rejection and prepared
allocation checks. Shared-prefix checks compare with independent execution under
changing live inputs, both spectral summation modes and reset. The
optional `tools/compare_compiled_optical_paths.jl MODEL.yaml FROZEN_EXPORT`
compares a compiled model against the original compiler's hash-bound products.
Such agreement is a regression check between models with shared ancestry; it
does not establish independent physical truth or convergence.

### Tuning CPU propagation

A single compiled node can use multiple cores for FFTs and matrix products.
Omit the candidate tuple to tune both libraries on the complete graph.
Use a dedicated process with at least `max_cores` physical cores and Julia
threads. Choose the FFTW worker policy before creating plans. The search
changes process-wide thread counts and restores them on exit.

This example assumes a stateless Float32 YAML graph with the bindings above
and one output named `intensity`. Supply representative input arrays and
resolve the model path from the working directory. Each trial gets private
input arrays. Set the storage cap and tolerance for your own model.

```julia
using AdaptiveOpticsSim.AlgorithmGraphs, Proper, FITSIO, YAML, FFTW, LinearAlgebra
using AdaptiveOpticsSim.AlgorithmGraphs: tune_graph_cpu, with_graph_budget

FFTW.set_num_threads(1)
BLAS.set_num_threads(1)
make_definition() = load_algorithm_graph("optics.yaml"; bindings=(
    pupil_reference=copy(reference_amplitude), pupil_amplitude=copy(amplitude),
    pupil_opd=copy(opd_m), dm_opd=copy(dm_opd_m)))

expected = let graph = prepare_algorithm_graph(make_definition())
    step_graph!(graph)
    copy(graph_output(graph, :intensity))
end
verify(graph, budget) = isapprox(graph_output(graph, :intensity), expected; rtol=3e-5)
choice = tune_graph_cpu(make_definition, make_definition();
    verify, max_cores=4, max_graph_bytes=1024^3)
image = with_graph_budget(choice) do
    graph = prepare_algorithm_graph(make_definition(); execution=choice)
    step_graph!(graph)
    copy(graph_output(graph, :intensity))
end
```

With four cores the default search runs 234 steps across nine FFTW and
BLAS pairs. Inspect `choice.measurements` for median, p95 and retained
Julia storage. Keep the production loop inside the budget scope so that
plans and thread counts agree. For varying inputs, check each step
against its own reference.

For expensive steps, pass `expected_frames` to screen candidates using
the anticipated run length. Screening can miss the fastest pair. For
repeated runs, [validated CPU replay](runtime-dataflow.md#measuring-a-cpu-budget)
can cache the choice and skip the search.

### Optional comparison with a fitted camera

Ordinary tests use synthetic inputs. Run the cold-tool tests from the checkout
with `python -m unittest discover -s tools -p 'test_*.py'`. They need no source
checkouts, JAX runtime or fitted data. For an independent optical check, run
`test/proper/compiled_paths.jl` with the Julia environment below.

Use `tools/check_external_optics.py` only with trusted local source trees and
permission to use the fitted inputs. Prepare the Python dependencies of the two
projects (including CPU JAX, SciPy, Astropy and PyYAML) separately. Supply the
following clean revisions explicitly. The selector loads both packages from
their `src` directories, bypassing installed copies.

- `New-Earth-Lab/spectre` at `336ba8db23a14b75e500c95f1472f102b1257b87`
- `New-Earth-Lab/spiders-sim` at `5b9bdb92703d303aa9dc85e23c3e716162297fac`

`presets` compares the entire set of preset names, grids, bands, ghost switches
and detector MTF flags. `products` requires the upstream `models/physical15` tree
and an instantiated Julia environment using this checkout, Proper, FFTW, YAML
and FITSIO. The default is `test/proper`. `all` runs both checks.

```sh
export SPECTRE=/path/to/spectre SPIDERS_SIM=/path/to/spiders-sim
python tools/check_external_optics.py presets --spectre "$SPECTRE" --spiders-sim "$SPIDERS_SIM"
python tools/check_external_optics.py products --spectre "$SPECTRE" --spiders-sim "$SPIDERS_SIM" \
    --julia-project test/proper --samples 20
```

The CPU selector checks revisions and the fitted model manifest before
generating products. Missing inputs fail the requested check. It downloads
nothing and removes temporary exports after use. Allow several GiB of temporary
disk space and memory. Keep fitted inputs and generated products local unless
you have permission to redistribute them.

For the upstream `medium` preset (512², three spectral anchors, eight channels,
ghosts and fitted pixel MTF), construct the upstream camera independently of
the exporter. Compare all pixels of the fringed, unfringed and reference images
for the internal source and sky. Cases include zero command, three actuator
pokes, an asymmetric Fourier command and a sky case with extra OPD and
attenuation. The relative image L2 limits against the upstream Float64 products
are `2e-8` in Float64 and `5e-4` in Float32. This checks agreement with the fitted
simulation. Instrument performance still needs independent measurements.

Warm timing uses the final case per mode. Both sides start with sampled OPD
and end with three detector images. Command conversion, file I/O and exporting
extra fields are excluded. The selector checks that the timed upstream path
matches `Spiders.image`. It reports construction and export time separately,
then median and p95 latency. Julia preparation includes loading compiled
arrays. Julia heap allocation per call and retained owner size differ in scope
from Python's traced peak during a call, which excludes native JAX storage.
Peak process RSS includes earlier work and can inherit the launching process's
high-water mark. Use retained owner size to compare Julia precisions.

### Running compiled optical path tests

Explicit optional selectors (Julia 1.13+, with the checkout, Proper, YAML and
FITSIO in the selected environment) are:

```sh
julia --startup-file=no --project=/path/to/environment test/proper/compiled_paths.jl
JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 julia --startup-file=no --project=/path/to/cuda-environment test/cuda_compiled_paths.jl
JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 julia --startup-file=no --project=/path/to/amdgpu-environment test/amdgpu_compiled_paths.jl
JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 julia --startup-file=no --project=/path/to/amdgpu-environment test/amdgpu_compiled_paths_fitted.jl /path/to/spiders
```

The CUDA and AMD selectors require their respective backend package and disable
scalar device indexing. Both reuse the same small CPU-oracle/stream/capture,
reset and invalid-input checks. The last selector reads an existing SPIDERS
fitted program and its declared pupil reference, without copying or modifying
the frozen artifacts. CPU results are
numerical references; these tests never substitute a CPU simulator for a requested
GPU target. Measure initialization, compilation and capture separately
from repeated steps. Check instrument cadence with the complete application.
