# Determinism And RNG Policy

Status: active

AdaptiveOpticsSim.jl results should be reproducible when inputs, configuration,
RNG seeds, and execution settings are fixed.

## Goals

- Repeatable outputs for a fixed run configuration.
- Explicit provenance for configuration, inputs, seeds, and backend.
- One writer for every evolving RNG state.
- Random ownership that does not depend on task, thread, tuple, or completion
  order.

Cross-hardware bitwise identity and hard real-time determinism are not claimed.

## RNG Policy

Stochastic scientific APIs accept an explicit `AbstractRNG`. Do not use the
global/default RNG for validation artifacts or reference comparisons.

Use `deterministic_reference_rng(seed)` when an established
`MersenneTwister` stream is part of a frozen reference. Use
`runtime_rng(seed)`, which returns the package-owned `SplitMix64RNG`, for
new simulations and benchmarks. Runtime simulation code does not use Julia's
task-local default RNG.

~~~julia
atmosphere_rng = runtime_rng(0x1234)
detector_rng = runtime_rng(0x5678)

epoch = advance_by!(atmosphere, 1e-3; rng=atmosphere_rng)
render_atmosphere!(pupil, renderer, atmosphere, epoch)
form_wfs_optical_products!(photon_rate, pupil, prepared_optics)
acquire_wfs_observation!(
    observation,
    photon_rate,
    prepared_acquisition,
    detector_rng,
)
~~~

An evolving RNG is persistent scientific state, not replaceable workspace
scratch. Give independently replayable atmosphere layers, detector channels,
and other stochastic owners separate streams. Deliberately sharing one stream
makes results depend on call order and must be documented by the application.

Rendering a published `AtmosphereEpoch` does not consume RNG. A zero-duration
advance after initialization returns the current epoch without changing the RNG
stream or epoch sequence. Direction renderers and direction batches may render
the same current epoch in any order before the atmosphere advances.

Atmosphere screens use the same native `[x,y]` axes as pupil-plane metadata and
DM surfaces. Frozen-flow sampling subtracts `(v_x t / Δ_x, v_y t / Δ_y)` from
the screen coordinates; source footprints add `(h θ_x / Δ_x, h θ_y / Δ_y)`.
Consequently, 0° wind transports features toward increasing first index and
90° toward increasing second index. Infinite-screen boundary injection and
fractional interpolation use these same axes. Version 0.3.3 corrects the earlier
swapped wind and footprint axes: seeded evolved traces change, while initial
screen generation and the wind-component equations remain unchanged. Image
presentation must separately honor the product's declared coordinate system.

## Algorithm Graph Ownership

A stochastic native graph node owns one prepared RNG and its immutable reset
seed. For example, atmosphere and detector node configurations declare
`rng_seed`. Preparation creates the stream, `step_graph!` is its only writer,
and `reset_graph!` restores the configured seed and state.

Finite multilayer atmosphere and spatial AO residual nodes use the same
array counter stream on CPU, CUDA and AMDGPU. For a fixed seed, layer order,
grid and precision, each native layer draws its real and imaginary planes
in order. Optional low-frequency screens follow all native layers. Moving
the screens consumes no further draws. Previously saved CPU graph screens
will change for the same seed. FFT libraries and transcendental functions
can introduce small differences between backends.
Standalone atmosphere calls still honor the supplied RNG.

CPU detector nodes retain an explicit `SplitMix64RNG`. CUDA and AMDGPU
detectors use the same array counter mechanism as the atmosphere.
The counter seed stays fixed and the draw sequence lives on the selected
device. Each nonempty array fill advances that sequence once and derives
samples with stable SplitMix64
domains for normal, uniform, and Poisson draws. Element and sub-draw indices
are explicit, so a recorded random-fill graph produces a new field on every
replay. Reset restores the device draw sequence without replacing its storage.
This is an execution detail of prepared graph owners, not a scalar
`AbstractRNG` API for scientific code.

Finite multilayer-atmosphere capture retains its moving-screen offsets on the
selected device. Each native graph replay advances those offsets before
rendering; after successful device completion, the single graph writer advances
the matching host atmosphere offsets and publishes its epoch. `reset_graph!`
restores both representations without replacing any recorded device storage.

Use distinct explicit seeds for independent nodes. Graph declaration order must
not be used as an implicit seed derivation rule. A graph file and its bound
configuration are therefore sufficient to identify the intended streams.

The default host graph runtime is serial. With `ThreadedGraphExecution`,
each node retains its own writer and random stream. Record the worker budget
and schedule (`:levels`, `:ready` or `:ranked`). For ranked runs also
record `profile.node_ns`. Keep shared inputs read-only until the
whole frame completes. Combine inputs in a fixed order even when independent
branches finish in a different order.

For deterministic reference runs use one graph worker and one thread in
each numerical library. [CPU budget trials](runtime-dataflow.md#measuring-a-cpu-budget)
use measured times, so a repeated search can select a different team.
Record the candidates, chosen counts, Julia pool, affinity, FFTW policy,
library providers and accuracy tolerances. Rebuild plans with the selected
settings before replay. Threaded reductions may change rounding.

Accelerator array fills are addressed by a node-local draw sequence, random
domain, element, and sub-draw. CPU detector draws advance their node-local
SplitMix64 state.
If execution replicates or distributes a stochastic owner, it will also need a
stable owner identity and explicit frame or event sequence.

## Deterministic Configuration

- Use fixed seeds and record them with the run.
- Keep Julia, BLAS, and FFT-provider thread counts at one when strict replay
  matters. For parallel comparisons record the
  [FFTW worker policy](extension-guide.md#cpu-fftw-workers), plan thread
  counts, wisdom and selected modulation team. Retuning can change rounding.
- Disable detector noise for deterministic optical baselines unless noise is
  the subject of the test.
- Record configuration, graph file, command inputs, package revision, Julia
  version, backend versions, and compute device with validation artifacts.
- Use `StableRNGs.jl` only when a separately maintained cross-version bitstream
  is required.

## Phase Screens And Noise

Each standalone timed atmosphere and detector owns a stream initialized with
`runtime_rng(0)`. Calls to `advance_by!` and `advance_to!` share the atmosphere
stream. Direct, prepared and batched captures share the detector stream.
Resetting an integration clears accumulated signal without rewinding noise.
Passing an explicit RNG uses only that generator for the call.

Identical owners start with identical seeds. For independent channels, pass
distinct, retained generators as shown above. To replay an experiment,
recreate the scientific state and start from the same seeds. Pass an explicit
RNG to standalone phase-screen generation functions that have no state owner.

`Detector(noise=NoiseNone())` is the deterministic baseline. Stochastic
cross-backend tests should compare declared distributions or tolerances unless a
backend-specific bitwise contract has been established.

The host and device Poisson samplers share one distribution calculation.
Float16 rates are widened to Float32 before sampling because the Float16
probability `exp(-λ)` rounds to zero at λ = 18. Counts are converted back
to the destination precision after sampling.
Below a mean of 30, they count arrivals by multiplying uniforms. For means
at or below machine epsilon, they compare the complementary probability
with `-expm1(-λ)` so rare arrivals remain possible when `exp(-λ)` rounds
to one. A zero mean consumes no host draw. Each positive mean consumes at
least one, including tiny rates that previously returned −1 without advancing
the stream. A nonempty device fill advances the counter once, independent of
the pixel values. Device inversion is bounded at 96 draws. Higher means and
the bounded fallback use a rounded, nonnegative normal approximation.

## Captured simulation replay

Use one strictly increasing capture collection per operation. Map every
source to the same run origin and keep the source, acquisition ordinal and
clock uncertainty with its record. `Simulations` orders by model timestamp.
Uncertainty is metadata and never shifts a boundary. Ties between sources
follow the [declared phases and dependencies](runtime-dataflow.md#serial-multi-rate-simulations).
A command becoming effective between source samples can change both camera
rates while the current atmosphere remains held.

Reset the whole simulation before replay. Rebuild scheduled RTC owners whose
ordinary reset retains clock fences. Compare the ordered command trace and
copied frames to an independent run with the same inputs. Repeating the
scheduler alone cannot check the physics or the external clock mapping.

## Testing

- Run the same prepared operation twice from reset with the same seed and
  compare caller-visible products.
- Reverse independent operation order and verify that separately owned streams
  retain their products.
- Verify `reset_graph!` restores stochastic graph nodes.
- Compare reference data within an explicitly justified tolerance.
- Treat CPU/GPU parity as numerical or statistical evidence, not automatic
  bitwise identity.

## GPU Notes

GPU reductions and random providers may differ from CPU implementations.
Deterministic validation should default to CPU unless the specific accelerator
path has a documented deterministic contract. A GPU-ready algorithm must avoid
host scalar indexing and hidden host/device RNG transfers.

The prepared CUDA and AMDGPU counter streams keep draw advancement and sample
generation on the device and are compatible with capture of their asynchronous
random-fill operations. Both backends use the same bounded SplitMix64 source
implementation. Backend math lowering can still differ, so cross-hardware
bitwise equality is not claimed. This does not claim that an arbitrary complete
AOS graph is command-graph capturable; every node in that graph must
independently satisfy the capture contract.
