# Extension Guide

Status: active

## Scope

Extend the canonical domain that owns the operation. Do not introduce a generic
package-wide algorithm base class or `process!` protocol. Optional dependencies
belong in Julia package extensions or companion packages.

All extensions follow the ownership rules in
[`maintainer-architecture.md`](maintainer-architecture.md): immutable params,
run-immutable plans, persistent state, replaceable workspace, caller-visible
products, and one concrete prepared owner.

## Prepared Numerical Operations

Plant-side response calibration accepts a callable `measure!(measurement, pupil)`
as its first argument. It writes the vector returned by
`measurement_storage(measurement)` in the declared order and units. It can
retain a source, detector and prepared estimator. Its other state remains under
the caller's control.

`interaction_matrix` and `Calibration.compute_meta_sensitivity_matrix` restore
the measurement vector even if the callback throws. The in-place
`Calibration.interaction_matrix!` writes the caller's matrix and retains the
last measurement. Its two output buffers may be partially written on failure.
All three operations restore the mirror and pupil OPD.

A new repeated operation should normally provide:

1. an immutable configuration/params value
2. a preparation function that validates shape, units, backend, and device
3. a concrete plan for immutable numerical data
4. separate state when later results depend on previous calls
5. a workspace for replaceable scratch
6. caller-owned or owner-held products with explicit metadata
7. a domain-specific mutating execution function
8. reset only when the operation has resettable state

Preparation may allocate and fail. The warmed operation should reuse storage,
avoid dynamic dispatch, and have a measured allocation budget.

Do not put exact caller-array identity into a reusable plan. Bind it in the
prepared owner. Do not store `Any` or an abstract array element type to make an
extension appear generic; specialize at preparation or add a function barrier.

## Reusing Prepared Optical Execution

The shared optical execution code accepts numerical plans and array backends;
instrument configuration, including YAML, supplies the prescription and
calibration. Prefer these
existing owners over copying a fast kernel into another instrument:

| Reuse point | Existing use | Conditions to preserve |
| --- | --- | --- |
| PROPER prepared field arithmetic | Compiled optical paths and prepared scalar trains | Fixed wavelength, sampling and geometry; serialize shared FFT scratch. The public field API requires caller fields separate from that scratch. The field operation does not advance wavefront geometry. |
| Scalar optical-train owner | Scalar, runtime-OPD and per-wavelength polychromatic trains | Keep live OPD inputs live, restore the prepared geometry, and retain the owner’s exact input/output bindings. |
| `Optics.prepare_spectral_synthesis` / `synthesize_spectrum!` | Calibrated multi-path spectral synthesis | Fields already share one detector grid; preserve path/anchor order, coherence, quadrature, response and normalization. See the [spectral recipe](model-cookbook.md#synthesize-calibrated-spectral-channels). |
| `CapturedGraphExecution` | Prepared algorithm graphs with capture-safe nodes | Fixed buffer/plan identities and device-work topology; input contents may change between completed replays. Host-side effects are not replayed. |

Compiled paths use PROPER's public `prepare_propagation` / `propagate!` surface,
with private lowerings for sibling batching and terminal cancellation. Scalar
trains coordinate private in-place kernels whose live field is the FFT scratch.
These lowerings require their owners' additional aliasing and scheduling proofs.
Use the public surface when starting a new prescription.

Polychromatic train preparation constructs the same scalar owner per wavelength,
so it already shares that implementation. Measure performance for each new
spectral configuration. New fixed-geometry PROPER prescription segments are
also possible callers of the public field-propagation API; keep changing DM/RNG
state outside immutable geometry preparation and validate against ordinary
`prop_*` execution.

The companion PipeWireAORTC external-pupil owner already batches completed
camera publications per optical source step. That transport concern stays in
RTC; optical kernels should produce fields and products without a PipeWire
dependency.

The native [propagation interface](../src/optics/propagation.jl) binds input
and output fields to a prepared plan and workspace. The
[Fraunhofer](../src/optics/fraunhofer.jl) and [Fresnel](../src/optics/fresnel.jl)
methods implement that interface in the same `Optics` module. Each model
dispatches on execution style for its CPU and accelerator operations.

Native AOS Fresnel propagation and Pyramid modulation already have their own
prepared paths. Their metadata, flux normalization, phase arithmetic and batch
contracts differ. Reuse the ownership and validation patterns there; replacing
their algorithms requires separate numerical and performance evidence.

Backend qualification remains separate from optical configuration. A portable
kernel does not establish that every batch size, phase-cache policy or GEMM
choice is faster on another card. Keep the ordinary executors as numerical
oracles and retain conservative fallbacks for unqualified combinations.

For Pyramid modulation, return the batch cap, main-stack budget, FFT
preference and selection reason together from `_pyramid_batch_policy`.
The shared selector enforces the divisor and budget and preserves the
workspace family on resize. Query the field's device during preparation.
Keep the provider's work-area check separate from measured exceptions.
In particular the 8 MiB intensity-store crossover and 512² split apply
only to the measured Radeon device class. Other AMD GPUs can still use
packed columns and mask callbacks when supported. The
[paired policy benchmark](../benchmarks/results/platform/2026-12-17-hardware-policy/README.md)
records the selected layout and actual batch storage.

### Compiled-Path Source Layout

Within the PROPER extension, `ext/compiled_paths.jl` contains the ordered
executor, ordinary/prepared propagation, checkpoint continuations and independent
field batches. Its included files separate other responsibilities:

- `compiled_paths/types.jl`: immutable numerical contracts and concrete storage owners
- `compiled_paths/fields.jl`: normalization, shifts, crops, padding and FFT/filter primitives
- `compiled_paths/scheduling.jl`: cold group selection, checkpoint boundaries and shared/unshared instruction ranges
- `compiled_paths/preparation.jl`: validated program loading, shared-prefix preparation and workspace construction
- `compiled_paths/execution.jl` executes prepared operations and propagation ranges

Batch-specific admission stays beside its executor so the dependency checks and
the storage they protect can be reviewed together. All files extend the same
module; splitting source files adds no dispatch or execution layer. Preserve
both arithmetic order and checkpoint ownership when changing these routines.

Fixed geometry is resolved when preparing the model. `PathExecutionPlan` stores
only execution decisions and indices in concrete fixed-size host arrays; live
OPD/amplitude inputs, FFT scratch and exact bindings stay in the prepared owner.
Group selection and terminal cancellation cannot cross a checkpoint. Separate
shared/unshared ranges retain the ordinary traversal's cache ownership. Rebuild
these decisions when changing the prepared backend or propagation policy.

Adjacent prepared propagations using the same FFT scratch stay in FFT
order. Each transform can have one preceding sampled mask. The executor
packs once, joins successive transforms in PROPER's multiplication order
and unpacks at the end of the range. Live screens and checkpoints end a
range. Normalization requires a power reduction over the complete field.
If a prepared FFT follows, its input pass reads `E / √P` before applying
the mask, edge or phase. Zero power produces a zero field. A checkpoint
between normalization and propagation requires the normalized field in
centered storage. The terminal transfer and resampling reduction
retains precedence. Range lengths and positions are ordinary indices, so
longer prescriptions use the same executor. The ordinary traversal remains
an independent numerical reference.

During preparation, scalar trains can keep the two axes of a quadratic
phase if their product reproduces every coefficient at field precision.
The FFT normalization stays on the original axis. Mask storage is a
separate choice. A transmission with only positive-zero imaginary parts
can use real samples. Scalar trains and compiled paths can store one
quadrant of an exactly symmetric mask. Each join reflects its FFT indices
about the origin, including the Nyquist sample on even grids. Preparation
checks the whole mask, including signed zeros, before dropping any samples.
The joins apply each optical factor in its original order.

Repeated entrance interpolation uses the same bound live inputs and
the identical interpolation matrix. Each evaluation refreshes both the
optical path difference and log attenuation before applying phase at the
individual wavelengths. The image filter can be omitted when all paths map
to their sources in order, have no defocus or ghosts, and every transfer
and phase multiplier equals unity. The calibrated main phase still applies.

## Algorithm Graph Adapters

A graph adapter is separate from the scientific implementation. It declares
ports, prepares one exact owner around domain plans/state/workspace, steps it,
and resets it.

~~~julia
import AdaptiveOpticsSim.AlgorithmGraphs as AOG

struct GainNode end

struct GainNodeConfig
    extent::Int
end

struct PreparedGainNode{G,I,O}
    gain::G
    input::I
    output::O
end

function AOG.graph_node_ports(::Type{GainNode}, config::GainNodeConfig)
    config.extent > 0 || throw(ArgumentError("extent must be positive"))
    shape = (config.extent,)
    return (
        AOG.graph_port_contract(
            :input, :input, :data, Float32, shape,
            "example.signal.f32/1", :column_major,
        ),
        AOG.graph_port_contract(
            :output, :output, :data, Float32, shape,
            "example.signal.f32/1", :column_major,
        ),
        AOG.graph_port_contract(
            :gain, :input, :parameter, Float32, shape,
            "example.gain.f32/1", :column_major,
        ),
    )
end

function AOG.prepare_graph_node(
    ::Type{GainNode},
    ::GainNodeConfig,
    props,
    inputs::NamedTuple,
    outputs::NamedTuple,
    parameters::NamedTuple,
    target,
)
    return PreparedGainNode(
        parameters.gain,
        inputs.input,
        outputs.output,
    )
end

function AOG.step_graph_node!(owner::PreparedGainNode)
    @. owner.output = owner.input * owner.gain
    return nothing
end

AOG.reset_graph_node!(::PreparedGainNode) = nothing
~~~

The real numerical implementation should usually be a domain function called by
`step_graph_node!`, not code duplicated in the adapter.

Port contracts declare:

- a stable name
- `:input` or `:output` direction
- `:data` or `:parameter` role
- concrete isbits element type
- fixed positive shape
- scientific schema string
- `:column_major` layout

The graph validates exact target, backend storage, element type, rank, shape,
schema, layout, connection direction, and single ownership before calling
preparation. A sparse parameter is initial prepared ndarray data; it is not a
per-frame property.

Initial scalar `props` are construction-time input to the adapter. If a node
needs runtime property updates, define an explicit node-specific transactional
owner before exposing that behavior; do not mutate a plan in place from an
uncoordinated task.

## Adding A Built-In Declarative Graph Node

A Julia graph adapter does not automatically become available to the declarative
graph loader. Built-in graph nodes also need:

- a stable type label in `builtin_graph_node_types`
- strict parsing of the node's configuration and props
- explicit external binding names for large arrays or application objects
- executable tests for file loading and, when used, parsed-dictionary loading
- documentation of scientific schemas and units

YAML file loading is provided by the optional YAML.jl extension, activated with
`using YAML`; dictionary compilation remains available without it. Keep the file
format static and declarative. Applications may decode another
interchange representation and pass its parsed root dictionary to
`load_algorithm_graph`; that does not add a second maintained file format. A
value that changes port shape or topology is configuration and requires graph
preparation. Large matrices, masks, influence functions, and calibration data
are ndarray parameters or external bindings, not scalar property text.

## Backend Extensions

A backend extension owns methods for the canonical `Backends` functions rather
than introducing a parallel abstraction. It must provide exact device identity,
compatible allocation, execution style, and synchronization needed by the
covered operation.

A GPU-ready scientific method must:

- avoid scalar indexing
- keep arrays on one admitted device
- make transfers explicit
- use AbstractFFTs or KernelAbstractions where appropriate
- preserve caller-visible product metadata
- validate unsupported algorithms before hot execution

CPU fallback is not implicit. If an algorithm is not supported on a target,
throw a structured preparation error.

### Choosing an execution strategy

Keep one scientific contract per operation. A graph describes quantities,
dependencies and timing. A prepared operator chooses how to compute its
products. The graph scheduler owns ordering, capture and completion. A new
instrument should compose existing operators without teaching the scheduler
about its optics.

1. Define what callers can observe. Include units, axes, normalization,
   numerical tolerances, update order, random draws, reset and completion.
   An approximation that changes those guarantees needs an explicit model
   choice and its own validation.
2. Share the equation. Start with an array-generic implementation. Extract
   scalar arithmetic when a column-major CPU loop and a parallel kernel
   need different traversal. Keep portable GPU kernels together. Use a
   vendor extension for library bindings, layouts and device-specific work.
3. Choose during preparation. Dispatch on the requested product, model and
   execution style. Use traits for independent capabilities such as an
   admissible layout. Keep the chosen executor and buffers concrete. Keep
   ordinary dimensions and calibration values as data unless specializing
   on them has a measured benefit that justifies compilation cost.
4. Prove when an intermediate is dead. Fuse or reuse storage only after
   accounting for other branches, delayed readers, public products, aliases
   and asynchronous completion. A shared relay must still execute once.
   Captured code must retain all referenced storage and handle bindings.

For example, the [Pyramid intensity consumer](../src/wfs/pyramid/optics.jl)
can finish an inverse FFT with either a complex field or normalized real
intensity planes. Both feed the same ordered reduction. Only the intensity
consumer can authorize discarding phase. A branch that needs a complex
field retains the ordinary inverse. This decision belongs to the operator
even when two different graphs exercise it.

### CPU FFTW workers

Choose the worker implementation once at startup, before constructing
optics, planning or starting other FFTW clients. Since 0.4.18 a dedicated
process can use the following setup on non-Apple hosts using FFTW.jl's
FFTW provider. Set affinity before launching Julia.

```julia
using AdaptiveOpticsSim, AdaptiveOpticsSim.AlgorithmGraphs
import FFTW

Backends.configure_fftw_threading!(:native)
@assert Backends.fftw_threading() === :native
graph = FFTW.set_num_threads(4) do
    Backends.with_measured_ffts() do
        prepare_algorithm_graph(definition)
    end
end
```

`definition` is the graph to prepare. The four-thread setting applies to
plans created inside the block. The worker policy lasts until process
exit. Omitting the startup call leaves the FFTW.jl callback unchanged
(`:default`). Repeating a choice is safe. AOS rejects conflicting choices
after selection or dense CPU planning. It cannot detect other packages'
plans or execution. Use this only when you control every FFTW client.
Never switch callbacks externally during a simulation.

FFTW.jl 1.10 schedules Julia tasks for threaded work on multithreaded
Julia. The native option clears the [FFTW threading callback](https://www.fftw.org/fftw3_doc/Usage-of-Multi_002dthreaded-FFTW.html)
for both precisions, including plans used by Proper. This removes Julia
task allocation during execution. Native allocations, stacks and plan
storage remain outside Julia heap measurements. Avoid oversubscribing
the CPUs with concurrent callers or threaded BLAS. Single-thread FFTs
already avoid dispatching a team. Measure the complete simulation before
choosing a policy. The [four CPU replays](https://github.com/DarrylGamroth/adaptive-optics-simulations/tree/main/benchmarks/fftw-threading)
showed lower Julia heap allocation and mixed timing results with eight
FFT threads. For strict replay keep all thread counts at one.

### Parallel CPU Pyramid modulation

Independent modulation points can use separate single-threaded FFTs. Start
Julia with enough default-pool threads, set FFTW once before constructing
the sensor and wrap the call that prepares the graph.

```julia
using AdaptiveOpticsSim, AdaptiveOpticsSim.AlgorithmGraphs

Backends.set_fft_provider_threads!(1)
graph = WavefrontSensors.with_pyramid_workers(4; scratch_bytes=64 * 1024^2) do
    prepare_algorithm_graph(definition)
end
step_graph!(graph)
```

The same scope works around `prepare_wfs_optics` and around preparation of
a YAML simulation. Each prepared Pyramid rate stage retains its own team.
The setting applies to pupil OPD and electric fields. Direct diagnostic
calls, accelerator batching and graphs prepared outside the scope keep
their existing execution paths.

The requested count includes the caller. The number of points, available
Julia threads and extra array budget per stage (256 MiB by default) cap it.
Each helper owns one centered or two uncentered complex planes, any
FFT tile and independent FFT handles. Whole-axis transforms also require
a real intensity plane per helper. Only the arrays count towards the cap.
A single point, insufficient budget, a multithreaded plan
or a provider other than native FFTW leaves the stage serial over points.
Allow for multiple prepared stages when budgeting a bundle or sweep.

Centered, at least twofold padded ComplexF32 fields use tiles with
single-threaded native FFTW when the grid side is a multiple of 32 from
512 to 2048. Each tile has 64 columns if the side is divisible by 64,
otherwise 32. At side length n a worker needs n × columns × 8 bytes
for the tile. The helper budget includes that storage, so a tight
budget can admit fewer workers with wider tiles.

The tiled CPU path transforms active pupil columns first. Each worker
then gathers a block of frequencies into its private tile, transforms the
second axis, applies the sampled mask and reverses that axis. The gather
reads adjacent frequencies in pairs and handles short pupil edges.
The [return transpose](../benchmarks/results/platform/2026-12-24-pyramid-simd/README.md)
moves 8 × 8 blocks through SIMD registers. Each 64-bit lane holds one
ComplexF32 sample, preserving both components without conjugation.
Once all blocks are back in the field,
the final inverse writes into the same tile. The fixed path uses its
full width. The tuner can use a narrower view for this axis alone.
Detection reads the result immediately.
Only the full diagnostic path also writes normalized complex samples
back into the field. This adds one
measured FFTW plan per workspace without increasing the array budget.
FFTW may choose a different factorization for a separate destination,
so allow floating-point rounding when comparing to an in-place inverse.
See the [paired CPU replays](../benchmarks/results/platform/2026-12-23-pyramid-axes/README.md).
A [direct-output inverse](../benchmarks/results/platform/2026-12-24-pyramid-direct/README.md)
removed the explicit scatter but increased all three replay medians.

Workers share the input, pupil phase, mask and modulation tables. On
tiled grids they first process separate modulation points through the
masked second axis. After all fields are ready, each worker takes a
disjoint range of output columns. For each block it runs the final inverse
and adds intensities directly to the output in modulation order. No helper
intensity images are needed when using only single-threaded FFT plans.
For example, at 2048² each helper needs 32 MiB for its field and 1 MiB
for its tile. The default budget fits seven helpers plus the caller.
See the [paired CPU replays](../benchmarks/results/platform/2026-12-23-cpu-reprofile/README.md).

Joint tuning with multiple FFT threads reserves the extra intensity
plane for whole-axis candidates. A resized sensor whose tiles no longer
cover the grid also uses the whole-axis path and counts the retained
tile against the budget. With whole-axis transforms, the team splits the
ordered sum across disjoint pixel ranges once the helper images total at
least 1 MiB. The caller handles smaller sums alone. In both paths every
pixel receives the original sequence of additions, and the entire team
finishes before the next batch reuses its arrays.

Keep one caller per stage, and use one worker when already distributing
independent simulations. Compare whole-loop times and memory for your
geometry. See [CPU Pyramid measurements](../benchmarks/results/platform/2026-12-22-pyramid-workers/README.md).

#### Selecting the worker count during preparation

When the best count is unknown, replace the fixed worker scope with a
search. Use a single FFTW thread and the Julia thread pool intended for
the production run.

```julia
graph = WavefrontSensors.with_pyramid_tuning(; max_workers=8,
        scratch_bytes=256 * 1024^2) do
    prepare_algorithm_graph(definition)
end
```

Each eligible Pyramid stage warms serial and every feasible worker count.
The search rotates the order of three timed trials and keeps the lowest
median, preferring fewer workers on ties. The timing includes modulation,
ordered intensity integration and binning of an asymmetric synthetic input.
The search rejects any parallel count that changes native intensity before
binning or guide-star elongation. A dark or nonfinite serial reference keeps
the serial path. Timing excludes elongation, camera noise and the rest of
the graph. Preparation never advances the live simulation.

The log reports the selected count, extra helper array bytes and candidate
medians in milliseconds starting at one worker. The search shares one set
of helper arrays and FFT plans across counts. Allow additional temporary
memory for the probe, one native reference plane and binned output. Only
the winning team is retained. For short runs or a fixed partition, use
`with_pyramid_workers` to skip tuning entirely.

#### Choosing the final inverse block width

When a tiled configuration wins, the tuner holds the worker count and
masked FFT tile fixed. It compares the original width with successively
halved widths down to 16 columns. A 64-column tile offers 64, 32 and 16.
A 32-column tile offers 32 and 16. This search also works with one
worker and no helper memory. Whole-axis FFT plans skip it.

Each candidate warms once and then runs 21 synthetic exposures in
rotating order. The timings include the final inverse, detection,
ordered sums and binning as part of the complete rate calculation.
A candidate must match the original native intensity exactly on every
trial. The lowest median wins among widths whose p95 does not exceed
the original width's p95. Ties favor the wider block. This comparison
protects the measured probe. Check the full simulation's p95 separately
under the intended load.

The log reports widths, medians and p95 in milliseconds. The modulation
decision includes `final_width` in columns, or zero for whole-axis
execution. Narrower inverses use a separate FFTW plan per participant
and overwrite a view of the original tile. They require no additional
optical arrays. See the [paired CPU results](../benchmarks/results/platform/2026-12-24-pyramid-inverse-width/README.md).

#### Joint tuning of CPU FFTs and modulation

To include multithreaded FFTs in the same search, start with a single
FFTW thread during construction and preparation. Set an upper bound for
the number of FFT threads per modulation point.

```julia
graph = Backends.with_measured_ffts() do
    WavefrontSensors.with_pyramid_tuning(; max_workers=8, max_fft_threads=8,
            scratch_bytes=256 * 1024^2, cache_dir=cache) do
        prepare_algorithm_graph(definition)
    end
end
```

With the startup policy above, the equivalent joint search in the
[shared simulation host file](https://github.com/DarrylGamroth/adaptive-optics-simulations/blob/main/host.cpu.example.yaml)
uses a Julia default pool of eight threads and the following settings.

```yaml
simulation:
  backend: cpu
  cpu:
    fftw_threading: native
    fftw_wisdom: true
    pyramid_tuning:
      max_fft_threads: 8
      helper_memory_mib: 256
      cache: true
```

The shared tools also persist wisdom when enabled. With the Julia API
supply a separate `wisdom_path` per worker policy and thread count for
this behavior. The YAML helper budget (formerly `scratch_mib`) is in
mebibytes. Multiply by 1,048,576 for Julia's `scratch_bytes`. Zero
prevents additional modulation helpers while still allowing FFT teams.

The default `max_fft_threads=1` keeps FFTW single-threaded. Each
stage tries powers of two through the capped FFT limit and includes the
limit itself. Each group tests every feasible modulation count subject
to `fft_threads * workers <= Threads.nthreads(:default)`, the point count
and the helper budget. Set `max_workers=1` to compare FFT teams alone.
The search logs `candidates` as (FFT threads, modulation workers) in the
same order as `median_ms`. Counts rotate within each FFT group.

Multithreaded candidates use private whole-axis plans over the same
scratch planes. Only the Pyramid propagation changes. Pyramid FFTs use measured planning, which
can substantially increase setup time. The optional outer scope also
measures other eligible transforms and supports persistent wisdom. The planner
thread count is restored before execution. Serialize planning with other
FFTW users. The native intensity of a threaded plan must agree with the
one-thread reference within relative L² tolerance `64eps(T)`. For a given
FFT decomposition every parallel modulation count must match its own
serial intensity exactly. A change in FFT decomposition may affect
detector rounding. Use the default search for exact modulation ordering
with the original FFT plans. Check your own full replay before deployment.

#### Reusing CPU Pyramid worker counts

Pass a trusted host directory to reuse choices across Julia processes.

```julia
graph = WavefrontSensors.with_pyramid_tuning(; max_workers=8,
        cache_dir=joinpath(homedir(), ".cache", "aos", "pyramid")) do
    prepare_algorithm_graph(definition)
end
```

Without `cache_dir` each preparation repeats the search. AOS stores a
worker candidate index and final inverse width with a shared checksum.
Existing count-only entries miss once. The key includes the masked tile
width, FFT thread limits, FFTW worker policy, measured planning mode,
workspace type, input type, precision,
pupil and FFT geometry, mask, modulation, CPU model, Linux affinity when
available, thread pools, worker and memory limits, and Julia, AOS and FFTW
versions. Use separate directories for different pinning or load policies.
The key cannot predict contention. Remove the relevant `.workers` files
or choose a fresh directory to retune after a change in load.

On a hit AOS allocates only the selected helpers and skips both timing
searches. It checks parallel or narrower execution against serial native
intensity with the current FFT plans. Only the original serial option
needs no probe. The log includes `cache_hit=true`
and omits timings. Bad records or failed comparisons trigger a new search.
Writers replace individual records atomically. Concurrent misses may both
tune, and the last completed write wins. Storage errors leave the selected
team usable for this preparation. No file access occurs during exposures.
FFTW wisdom is separate and can be used alongside worker selection.

### Preparing repeated CPU FFTs

For a long run, let FFTW time candidate algorithms during preparation.
For example, given an incident electric field, prepare a reusable drift
and execute it outside the scope.

```julia
using AdaptiveOpticsSim, AdaptiveOpticsSim.Optics

drift = Backends.with_measured_ffts() do
    FresnelPropagation(field; distance_m=45.0)
end
out = ElectricField(field, drift)
Optics.propagate!(out, field, drift)
```

Wrap graph preparation in the same way. Tasks created inside inherit the
choice. Existing plans keep their algorithms. This applies to the general
AOS in-place FFT helpers for dense CPU arrays of `ComplexF32` or `ComplexF64`
on non-Apple hosts using FFTW. The planner can overwrite its inputs, so
each search uses a temporary array. If its alignment differs from the
destination, preparation falls back to estimation. Sensor operations that
already request measurement retain their own policy.

The same scope prepares both directions for propagating Proper optical trains
on dense CPU arrays. Wrap the call that prepares the graph or simulation
system. Proper uses its own planning scratch before the entrance field is
initialized. This lets a wisdom file include the relay plans on the first
save. Trains without propagation skip that search. The default outside
the scope remains estimated planning.

Dense CPU trains also prepare fixed circular apertures and obscurations
at the sampling of each incident surface. Their transmission maps use up
to 32 MiB per independent train. Shared branches reuse these maps. A stop
that exceeds the budget or whose antialiasing level has changed uses the
ordinary Proper surface operation.

Use fresh processes to compare choices. FFTW may reuse wisdom after the
scope exits, and different algorithms can change roundoff. For short runs
the extra planning time may exceed the savings. See the
[matched propagation benchmark](../benchmarks/results/cpu/fresnel.md).

#### Reusing measured choices across runs

Choose a dedicated local file in a writable directory. Set the FFTW worker
count before preparation and reuse the same settings in later processes.

```julia
path = joinpath(cache_dir, "rtc-fftw-1thread.wisdom")
drift = Backends.with_measured_ffts(; wisdom_path=path) do
    FresnelPropagation(field; distance_m=45.0)
end
```

The first successful call saves FFTW's process-wide choices for both
precisions. Later calls import them, build fresh plans for the current
buffers and measure any missing transforms. FFTW matches features such as
size, strides, direction, precision, alignment and thread count. No optical
data or executable plans are stored. Allow for normal workspace allocation
and scratch even on a hit.

Use a trusted path with one writer. The directory must exist. AOS checks
the new file before renaming it over the previous snapshot. A failed
callback leaves the file alone. A write failure is reported after the
callback has run. File errors and incompatible data raise exceptions.
Regenerate in a fresh process with a new path when the CPU, FFTW build or
thread configuration changes. Errors do not roll back process-wide wisdom.
Serialize imports and avoid overlapping or nesting persistent scopes.
For a read-only deployment, load a previously generated file once with
`FFTW.import_wisdom(path)` and use the path-free scope for preparation.

### Tuning CUDA FFT layouts

With CUDA loaded, wrap model or graph preparation in the tuning scope.
This is a preparation policy for AOS workspaces. It does not change raw
AbstractFFTs calls or plans created by another package.

```julia
using AdaptiveOpticsSim, AdaptiveOpticsSim.Optics, CUDA

drift = Backends.with_fft_tuning(Backends.CUDABackend()) do
    FresnelPropagation(field; distance_m=45.0)
end
```

Dense CUDA device matrices with complex Float32 or Float64 samples can
use a native two-dimensional transform or two contiguous axis transforms
with tiled transposes. The axis implementation multiplies by the transposed
transfer and restores the original orientation. Both apply the inverse
normalization once. This decision also applies to layered Fresnel waves
and graph destinations prepared in the scope.

For standalone transforms the same scope compares the native plan
with two contiguous axis transforms and **two** tiled transposes to
restore output order. Each stack plane is independent. The cache
separates forward, normalized inverse, unnormalized backward and
Fresnel pair choices. Shape includes batch size. A standalone inverse
divides by the plane area once, regardless of batch size.

Eligible fixed workspaces include Fraunhofer propagation, direct imaging,
spatial filters, pixel MTF, turbulence spectra, spatial AO filtering,
partial KL, LiFT, curvature, Zernike and AOS-owned compiled path FFTs.
They require dense complex CUDA device matrices or stacks transformed
on axes (1, 2). Arbitrary views, single-axis transforms and transforms
owned by Proper keep their existing planning. The chosen plan may retain
a cuFFT work area and one transposed stack. Use a separate workspace
for each concurrent writer and budget device memory before opting in.
See the [plane benchmark](backend-validation-guide.md#standalone-cuda-plane-transforms).

For resizable sensors, wrap construction **and** subsequent geometry
changes or cloning in the scope to tune each new plan. Shack–Hartmann
microlens, asterism and laser guide star convolution stacks, pointwise
Pyramid and Bi-O-edge share the standalone plane keys. Each workspace
owns its own scratch. The enclosing plan type stays fixed when a resize
selects the other layout. Replacement plans created outside the scope
use native cuFFT. Kernel generation during laser guide star calibration
keeps its existing planner. See the [sensor benchmark](backend-validation-guide.md#resizable-cuda-sensor-transforms).

For Pyramid modulation, the scope times one complete synthetic batch from
pupil modulation through intensity reduction. Native and transposed FFTs
compete first. When the pupil is narrower than the diffraction grid, the
winner also competes with a packed forward transform. This layout omits
zero columns until the first transpose and restores the physical axes
during detection. Its additional complex storage contains
`side × pupil_width × batch_size` elements, excluding cuFFT work areas.
A miss also needs temporary candidate plans, input, mask and reference
storage. Batch size, accumulation order and resize policy stay fixed.

On Linux with matching CUDA runtime and compiler releases from 13.5,
the tuner also tries multiplying the focal mask as cuFFT writes the second
forward axis. Candidates use dense ComplexF32 or ComplexF64 samples on
a padded square grid with prime factors at most seven, and compute
capability 8.0 or later. The stack must fit the signed 32-bit element
limit used here for cuFFT planning. Each private callback handle shares
the fixed work area of its corresponding ordinary plan. The workspace
executes one transform at a time. If the callback needs more scratch
than the ordinary plan provides, it falls back to separate execution.
The transposed mask stays bound for the
lifetime of the workspace. Ineligible plans and changes of mask storage
use the separate multiplication kernel. The measured SM 8.6 device profile
with 5 MiB L2 requests fusion by default for a 960² grid, 240² pupil
and 24 modulation points.

The same profile also selects four points per batch for an eligible
2048² grid, 512² pupil and 24 points in ComplexF32 and default math mode.
With a supported MathDx provider the masked axis uses one transform per
block. Otherwise it requests fused cuFFT endpoints. Explicit tuning keeps
the original eight-point search and its cache keys. The four-point
default changes the grouping of intensity sums, so allow for Float32
rounding. See the [paired measurements](../benchmarks/results/platform/2026-12-22-pyramid-2048/README.md).

Loading `MathDx` 0.1.2 alongside CUDA adds cuFFTDx candidates to both
tuning scopes on those same eligible grids. The remaining length limit
is 4096 and the tile must fit the default shared memory per block.
Install MathDx from DarrylGamrothRegistry. Projects using 0.1.1 retain
cuFFT-only tuning.

Each block gathers one row from the packed first-axis transforms and
inserts zeros for the omitted columns. It runs the forward FFT, focal
mask multiplication and unnormalized inverse in shared memory. The
tuner also tries four rows per block on sides up to 512 divisible by
four when they fit.
The outer cuFFT transforms can use the pupil load and intensity store.
One tiled transpose restores the physical axes before detection. The
packed input aliases the stack, so the additional complex storage is one
full stack. After the return transpose, the cuFFT intensity callback
reuses the first half of that consumed complex spectrum. A resize uses
separate axis transforms until fresh preparation.

On SM 8.6 with MathDx 0.1.2 and libMathDx 0.5.0, the tuner checks the
forward block descriptor before compiling non-power-of-two sides above
512. When the block has at least twice as many element slots as the
transform length, it searches only the cuFFT layouts. This skips the
expensive 960 and 1152 candidates while retaining 1000. A power of two
remains eligible for timing. Other devices and provider versions retain
the full search. See the [profile](backend-validation-guide.md#cufftdx-block-expansion).

Screened grids use the existing cuFFT-only cache key. For eligible grids
the cache distinguishes candidate sets and versions of MathDx, libMathDx
and the compiler. A cache hit still prepares the selected kernel locally.
When block planning is unavailable the candidate uses the cuFFT endpoint
path. Execution errors and numerical disagreements fail the trial.

For any eligible padded grid, tuning compares the mask alone, mask
with pupil load, mask with intensity store, and all three callbacks.
The load evaluates the weighted pupil, separable tilt and centering phase as
cuFFT loads the first axis. A stream-ordered kernel binds the current
field and tilt range through a 64-byte device table. Unsupported input
representations still use explicit modulation.

The store computes normalized intensity during the inverse FFT.
The reduction still sums points in order. This strategy
needs a separate real stack at the input precision to avoid overwriting live complex inputs,
adding 4 or 8 bytes per sample per tilt (84.375 MiB at 960² × 24 in
single precision). Each callback can fall back
to its separate operation if planning fails. The prepared context keeps
the plan and the bound buffers alive through replay.

The Pyramid key includes the pupil width and total modulation point count
alongside the device and actual stack shape. Older Pyramid decisions miss
once. Older readers may reject new callback entries, so use separate
files when alternating software versions. Untuned preparation retains
the measured defaults. See the [Pyramid benchmark](backend-validation-guide.md#cuda-pyramid-modulation).

For a Fresnel pair, AOS checks the two outputs on an asymmetric synthetic
field and phase transfer using private buffers. It then measures the
forward transform, transfer multiplication and inverse together on the
current stream. Seven CUDA event samples per candidate alternate order.
The lower median wins and a tie keeps native execution. Run on an idle
device and budget for both workspaces plus trial arrays. The scope
propagates to child tasks. Existing models keep their chosen plans.
Graph replay uses the selected workspace without repeating the search.
Compare the [captured graph benchmark](../benchmarks/cuda/fft_tuning.jl)
on the deployment device before opting in.

#### Reusing CUDA choices across runs

Pass a dedicated local file to save the selected layout for each workload.

```julia
drift = Backends.with_fft_tuning(Backends.CUDABackend();
        cache_path=joinpath(cache_dir, "fresnel.tsv")) do
    FresnelPropagation(field; distance_m=45.0)
end
```

Use a trusted regular file in an existing directory with one writer. Join
child tasks before leaving the scope. Matching entries skip timing and
rebuild only the selected plans and private work areas. No optical arrays,
pointers or graph bindings cross processes. Without a path each call
measures eligible layouts. The [driver's compilation cache](backend-validation-guide.md#cuda-fft-compilation-cache)
remains independent.

Persistence saves preparation time. Replay uses the captured layout without
consulting the file. Tuning can speed up each step if it selects a faster
layout than the default. Reading that same choice from disk gives the same
execution path as a fresh search. See the [setup and replay measurements](backend-validation-guide.md#sharing-the-cuda-transfer-multiplication-across-fft-layouts).

The key records a versioned operator, GPU UUID and capability, driver
API and driver release when NVML is available, runtime, cuFFT, CUDA.jl,
AOS and Julia versions, math mode, precision, dimensions, strides and
alignment class. Each entry represents one dense plane. A different key
triggers measurement. Old entries remain in the file. Use a fresh path
when changing driver builds without NVML or when changing the execution
environment in ways the key cannot detect. Bump the operator revision
when changing the candidates or the selection method.

A successful scope replaces a changed file by renaming a sibling temporary
file. A failed callback does not publish its choices. Invalid headers,
duplicate keys and unknown layouts raise errors. Avoid overlapping writer
scopes. Independent writers may lose each other's additions.

#### Choosing layouts by complete CUDA graph replay

Use `Backends.prepare_fft_graph` when the time for a complete frame guides
layout selection. This is an alternative preparation entry point. Keep
the existing per-operator scope for workloads that cannot be replayed
safely. For a prepared algorithm graph with a deterministic optical
train and a CPU reference named `expected`, use

```julia
using AdaptiveOpticsSim, AdaptiveOpticsSim.AlgorithmGraphs
import CUDA

function prepare_relay(build, expected, cache_dir)
    valid(graph) = isapprox(Array(graph_output(graph, Val(:field))), expected;
        rtol=2e-12)  # ComplexF64
    return Backends.prepare_fft_graph(build, step_graph!, valid, Backends.CUDABackend();
        reset! = reset_graph!, graph_key="relay-45m-64-f64/v1",
        cache_path=joinpath(cache_dir, "fft.tsv"))
end
```

Each `build()` prepares and captures the same graph on fresh mutable
storage. Keep its plans, arrays and execution context alive in the returned
owner. Join child tasks before returning. Use the same representative
inputs every time. The replay callback must wait for completion on the
correct stream, as `step_graph!` does. Supply a synchronous reset for
stateful graphs, including RNGs and mutable boundary inputs, or omit it
for idempotent graphs. Keep live controllers, devices with external
effects and unrecoverable state out of trials.

AOS alternates 21 synchronized samples per candidate after warming both
graphs. Reset and output validation are outside timing. The lower median
wins, with ties retaining the incumbent. All uses of the same operator
key share a choice. The result is a fresh build with no trial steps.

Start with the uniform native and transposed layouts and a sweep that flips each of K keys
once. With one or two keys this covers all binary combinations. To investigate
interactions, pass `extra_trials=10` to cover every binary combination through
four keys. The budget counts additional distinct layout configurations,
independently of replay samples. If all 2ᴷ configurations fit within
`K + 2 + extra_trials`,
the search completes the enumeration. Five keys need 25 extra trials.
Otherwise it tries pairs of changes from the current winner, prioritizing
keys with matching device, geometry, precision and alignment. Pair search
can miss improvements requiring several simultaneous changes. Even
exhaustive coverage ranks candidates using noisy measurements. Budget
for simultaneous graph owners and transposed scratch.

After the binary search each distinct padded Pyramid key gets a packed
trial, followed by the four callback combinations and optional cuFFTDx
trials when eligible.
Each substitution uses the current best graph.
A win carries forward to the next trial. This greedy pass can miss
improvements that require packing several keys together. The existing
YAML graph tuning workflow uses the same search and cache automatically
when enabled.

Use a unique versioned graph key for each topology, precision, geometry,
input regime and execution policy. AOS compares the set of FFT keys and
cannot infer changes such as different non-FFT kernels or repeated uses of
one key. A hit builds once and skips validation and search. A miss replaces
only this graph's entries for the chosen budget after a successful final
build. The default of zero extra trials preserves the original graph cache.
Positive budgets use separate entries, so a previous sweep cannot suppress
a wider search.
Operator entries stay separate. See the [replay measurements](backend-validation-guide.md#whole-graph-cuda-fft-tuning)
and [executable example](../benchmarks/cuda/graph_fft.jl).

#### Tuning a YAML instrument offline

For instruments in `adaptive-optics-simulations`, pass the simulation
declaration to PipeWireAORTC's instrument compiler inside the builder.
It resolves the selected graph, factories and bindings. The YAML
declaration needs no new fields. This example uses the Copper internal
source and checks the deterministic photon rate before detector noise.
Pass the simulations repository root and a trusted cache file path.

```julia
using AdaptiveOpticsSim, AdaptiveOpticsSim.AlgorithmGraphs
import CUDA, PipeWireAORTC, Proper, YAML, LinearAlgebra
const IC = PipeWireAORTC.InstrumentConfiguration
LinearAlgebra.BLAS.set_num_threads(1)
Backends.set_fft_provider_threads!(1)
CUDA.allowscalar(false)

function tune_copper(root, cache_path)
    path = joinpath(root, "revolt-copper", "simulation", "definition.yaml")
    simulation_graph = "internal-source"
    cpu = IC.prepare_system(path; simulation_graph).graph
    step_graph!(cpu)
    expected = copy(graph_output(cpu, :pwfs_photon_rate))
    target = Backends.compute_device(CUDA.zeros(Float32, 1))
    build() = IC.prepare_system(path; simulation_graph, target,
        execution=CapturedGraphExecution()).graph
    valid(graph) = isapprox(Array(graph_output(graph, :pwfs_photon_rate)),
        expected; rtol=5e-4)
    return Backends.prepare_fft_graph(build, step_graph!, valid, Backends.CUDABackend();
        reset! = reset_graph!, graph_key="copper-internal-source-480-v1",
        cache_path, extra_trials=10)
end
```

Use fresh offline graphs only. For evolving atmospheres, restore the
same physical screens, commands and RNG state before each timed frame.
The [REVOLT benchmark](../benchmarks/cuda/instruments/graph_fft.jl)
shows this for YAML-derived production models with noise disabled. See
the [measurements](backend-validation-guide.md#interacting-fft-layouts-in-revolt-graphs).
Do not wrap a running RTC or bind the trials to live transport.

### Using profiles to choose defaults

Start with an end-to-end baseline and a specific hypothesis. Separate
configuration, compilation, FFT planning and capture from steady execution.
Use the same inputs, thread settings, precision and completion boundary.

| Target | First measurements | Example decision |
| --- | --- | --- |
| CPU | Sample a warmed call with Julia's profiler. Use `Profile.Allocs` and inspect inference at allocating call sites. Check strides, contiguous traversal, FFT threading and scratch reuse. | [Mixed train traversal](../benchmarks/results/platform/2026-12-16-pyramid-traffic/review.md#cpu-graph-measurements) removed allocations. Similar timing changes in the control left the speedup uncertain. |
| CUDA | Trace a synchronized exposure with Nsight Systems. Distinguish submissions, device kernels, host waits and transfers. Use kernel counters where available to test a suspected bottleneck. | [Clocked replay](../benchmarks/results/platform/2026-12-14-clocked-replay/README.md) cut submissions from 42 to 8 with little change in median time. |
| AMDGPU | Inspect the HIP graph and trace device work. Record queue occupancy across processes, clock variation, scratch capacity and host/device allocations. Separate driver refreshes from per-step costs. | [Radeon queue residency](../benchmarks/results/platform/2026-12-16-radeon-residency/README.md) isolated a slowdown caused by other resident queues. [Intensity stores](../benchmarks/results/platform/2026-12-16-pyramid-traffic/README.md#integrated-store) benefited large stacks but lost on small ones. |

Use an isolated operator to test the hypothesis, then alternate the ordinary
and candidate implementations in representative graphs. Include small,
boundary and large cases, a changed live input, and a workload outside the
one that motivated the change. Compare intermediate scientific quantities
against an independent reference, then verify graph outputs, reset,
capture, allocations, median and tail latency. Report traffic estimates
separately from measured hardware counters.

Prefer a reusable selection rule based on the product and resource costs,
such as stack bytes or FFT work area. Keep hardware-specific exceptions
narrow and link them to measurements. Retain a portable strategy for
unqualified cases. If no stable advantage survives paired graph measurements,
keep the experiment in the benchmarks. Run tuning offline so capture and
replay never choose a different strategy mid-run.

## Optical And Atmosphere Extensions

New physical optics belong in `Optics`. Use explicit plane metadata,
coordinates, spectral coordinates, normalization, spatial measure, and
combination policy. New atmosphere models belong in `Atmospheres` and should
separate evolving state from direction renderers.

Custom atmosphere models implement their own source-dependent methods.
Timed models use `render_atmosphere!(pupil, renderer, atmosphere, epoch)`.
A direction renderer consumes a published atmosphere epoch; it does not advance
the atmosphere or consume RNG. A batch freezes a homogeneous direction axis and
writes caller-owned output.

## Detector Extensions

`Backends.compute_device(context)` returns the exact device of a prepared
execution context. Detector validation dispatches on the acquisition, sensor,
response, readout or workspace through `Detectors._validate_target`.
Check each resident array with `_require_device` and explicitly identify host
staging buffers. Unknown implementations must fail validation.

A detector family belongs in `Detectors` and composes the shared acquisition
pipeline where possible. Keep these concerns distinct:

- detector-facing photon-arrival-rate product
- exposure/integration policy
- sensor response and defects
- stochastic state
- readout/sampling products
- output conversion and metadata

Validate units and ordering. Pass RNG state explicitly or own it in one prepared
node; never look up a global stream in the hot path.

## Wavefront-Sensor Extensions

A composed WFS should implement only the staged contracts that its maintained
ownership boundary requires:

1. optical formation into detector-facing products
2. acquisition into `WFSObservation`
3. estimation into `WFSMeasurement`, when the owning package provides that
   estimator

Zernike and Bi-O-edge implement the first two stages in AOS; registered
FilterGraphAlgorithms owns their calibrated estimation and RTC processing.
Shack–Hartmann, Pyramid, and Curvature likewise stop at complete detector
observations and use FGA for operational estimation. LiFT uses AOS physical
forward prediction and its analytic Jacobian callback with the registered
`AdaptiveOpticsCalibration.PhaseRetrieval` direct API for inverse policies,
solves, products, and diagnostics; this is not a detector slope-estimation
contract.

Reusable masks, microlens arrays, phase spots, and defocus optics belong in
`Optics`. Detector physics belongs in `Detectors`. Do not hide a detector inside
an estimator or use slope/flux vocabulary interchangeably.

## Calibration, RTC Composition, And Tomography

AOS calibration owns simulated physical response acquisition and plant-side
observables. AdaptiveOpticsCalibration owns reusable inverse methods and
calibration products. FilterGraphAlgorithms and FilterGraphs own runtime
reconstruction, controller state, frame delay, and VDM/PDM routing. Tomography
owns atmospheric reconstruction geometry and DM projection. Keep large
prepared arrays in plans or parameter owners and mutable histories in state.

An in-process RTC composes with the AOS plant at an explicit package boundary;
it is not an AOS algorithm-graph node. An external RTC connects through
`PreparedGraphHILBoundary`. Downstream applications own either composition and
its system-level timing and acceptance evidence.

### Matrix-free reconstruction in an optical study

For an offline simulation with a rectangular actuator grid, specify the
ordered linear indices of controlled sites. Supply the registered forward
response as pairs of three-dimensional factor arrays, one pair per sensor
channel. The factor planes act on the left and right of the full command
grid. This can represent distinct horizontal and vertical sensitivities
without an interaction matrix. A mask or inverse noise standard deviation
can vary at every sample. Apply that weight once to the measurement too.

```julia
import AdaptiveOpticsCalibration as C
import AdaptiveOpticsSim.WavefrontSensors as W

response = W.prepare_grid_response(channels, sites, weights)
method = C.Reconstructors.IterativeFit(; rtol, damping, max_iterations)
fit = C.prepare(method, (response, weights))
result = C.allocate_result(fit)
work = C.allocate_workspace(fit)
b = similar(weights, length(weights))
measured = reshape(b, size(weights))

# Per observation, with matching sample order, units, precision and device
measured .= weights .* (observation .- reference)
C.process!(result, work, fit, b)
```

Use a positive damping value in measurement units per command unit when
poorly observed directions would otherwise amplify noise. Record the
iteration count and verified relative normal residual. Use commands only
after successful return. Give each concurrent solve its own response and
workspace. A simulation must specify its command sign, limits, gain and
measurement age separately.

For an aligned Pyramid, `W.pyramid_response_factors` derives the two
channels from the prepared optical mask, modulation, sampling, wavelength
and flux. Pass the two influence axes, two reference amplitude vectors and
the pair of detector window ranges. Each signed difference subtracts the
later range from the earlier range, summing over both ranges on the other
axis. Pass the returned `channels` into `prepare_grid_response`. Rebuild after optical
or registration changes. A finite rank approximates the derivative on
the supplied reference. The reported discarded fraction excludes aperture
mismatch, site selection, detector noise, weighting and nonlinear response.
Compare independent optical probes and delayed closed-loop trajectories
before relying on a given model.

## Proper.jl

Proper.jl is optional. An application may prepare a prescription and call it
between AOS optical products, or provide a graph adapter whose owner holds the
prepared Proper context and exact arrays. The adapter must still satisfy the
same ownership, metadata, reset, backend, and allocation contracts. See
[`proper-integration-guide.md`](proper-integration-guide.md).

## Testing Checklist

- invalid configuration fails during preparation
- element type, axes/shape, units/schema, backend, and device are checked
- warmed execution has the declared allocation budget
- state has one writer and reset is deterministic
- outputs are unchanged or the owner becomes failed when execution throws
- CPU reference behavior is covered
- applicable AMDGPU/CUDA paths run with scalar indexing disabled
- graph adapters have direct Julia and YAML tests when both surfaces are public
- new public terminology is added to [`glossary.md`](glossary.md)

## Fitted SCC on FilterGraphs

The optional FilterGraphAlgorithms extension exposes the fitted SCC propagator
and fitted pixel MTF as two Algorithm declarations. Load Proper, FITSIO, YAML
and FilterGraphAlgorithms with AdaptiveOpticsSim. Select this chain explicitly
by preparing the in-memory definition.

The graph extension supports FilterGraphs 0.10 and 0.11. For the current RTC
graph-owner releases, use FilterGraphs 0.11.2 and FilterGraphAlgorithms 0.13.9.

```julia
using AdaptiveOpticsSim, Proper, FITSIO, YAML, FilterGraphAlgorithms, FilterGraphs

pilot = AdaptiveOpticsSim.Optics.fitted_scc_filter_graph(model_path)
graph = FilterGraphs.prepare_graph(pilot.document; algorithms=pilot.algorithms)
```

The inputs are `dm_opd`, `pupil_opd` and `attenuation` on the compiled model's
native grids. OPD is in metres. Attenuation is the additional log-amplitude
value in `exp(-attenuation)`. The three raw optical products are `fringed`,
`unfringed` and `reference`. The `detector` product applies the fitted
pixel MTF to `fringed`. All ports use Float32. Exposure integration, detector
noise and model time are handled by the application around this chain.

On the CPU, call `FilterGraphAlgorithms.process!` with caller-owned outputs.
On GPU, call `FilterGraphs.prepare_captured_graph(graph, device)` and then
`FilterGraphs.process_device!` to consume completed device products.
GPU preparation requires native capture for the complete chain.

## Optical train and pixel integration on FilterGraphs

Use `description = AdaptiveOpticsSim.Optics.llowfs_filter_graph(definition)`
for a Float32 optical train followed by pixel integration. Pass
`description.document` and `description.algorithms` to
`FilterGraphs.prepare_graph`. The inputs are pupil OPD, pupil amplitude and
DM OPD. The output is detector-grid intensity.

For multiple optical observations use `AlgorithmGraphs.prepare_external_pupil`.
Supply matching named tuples of graphs, exposure durations and observations.
Each observation selects its output and can configure its own chopping and
detector response. The application chooses the names and optical layout.

## Shack–Hartmann and CMOS camera adapters

The standalone `Optics.shack_hartmann_rate_filter_graph(definition)` and
`Optics.cmos_filter_graph(definition)` recipes expose the prepared AOS
Float32 Shack–Hartmann optical-rate and global-shutter CMOS acquisition
nodes through FilterGraphAlgorithms. Their one-node graphs retain the
authored pupil and detector port contracts. The detector's configured
exposure and random state stay with the AOS model. Select a supported
device and use native capture for the accelerator path. The focused
selectors are `test/filtergraphs_shack_hartmann.jl` and
`test/filtergraphs_cmos.jl`.

For a complete Shack–Hartmann camera with global-shutter CMOS acquisition
and a UInt16 frame layout, select the authored raw-frame output.

~~~julia
recipe = O.shack_hartmann_camera_filter_graph(aos_definition; frame_output=:wfs_frame)
camera = FilterGraphs.prepare_graph(recipe.document; algorithms=recipe.algorithms)
metadata = (; opd=sample_metadata)
result = FilterGraphs.process!((; frame), camera, (; opd), metadata)

bound_definition = O.with_filtergraphs_shack_hartmann_camera(
    aos_definition; frame_output=:wfs_frame)
~~~

The recipe exposes pupil OPD and the completed raw frame. The AOS-bound
definition keeps the original inputs, links, outputs and diagnostic arrays.
AOS retains model-time stepping and upstream DM behavior. The CMOS integrates
for its configured exposure duration and propagates the supplied sample
metadata. Match that duration when describing the sample. Prepare one native
captured graph for GPU execution.

CPU loan pools can bind the monochromatic Shack–Hartmann input slots directly
and share the prepared optical scratch. The internal CMOS node retains one
seeded random stream across the slots. Reset restores that stream for replay.
Keep the owner single-writer while selecting input and raw-frame output slots.
