# Radeon 680M memory efficiency

## Warmed graph replay

Each pair used the same optical geometry, sampling and modulation sequence.
The baseline includes the [earlier Radeon work](../2026-12-15-radeon-optics/README.md).
These medians cover synchronized captured plant graph steps. They exclude
preparation, validation readback, profiling and the external RTC.

| Graph | Existing ms | Candidate ms | Reduction | Faster paired blocks |
| --- | ---: | ---: | ---: | ---: |
| GPI2, three-layer Fresnel | 52.62 | 44.00 | 16.4% | 8/8 |
| Copper, default | 88.41 | 78.34 | 11.4% | 8/8 |
| Copper, fast | 58.83 | 55.59 | 5.5% | 9/9 |
| Classic, Fourier pixels | 20.13 | 18.72 | 7.0% | 9/9 |
| SPIDERS, fitted fringed | 74.30 | 69.59 | 6.3% | 9/9 |
| SPIDERS, fitted unfringed | 67.48 | 65.85 | 2.4% | 9/9 |
| SPIDERS, low-order | 40.96 | 35.01 | 14.5% | 6/6 |
| CAL2, fringed | 943.06 | 926.87 | 1.7% | 6/6 |
| CAL2, unfringed | 914.89 | 885.04 | 3.3% | 6/6 |
| CAL2, low-order | 1351.99 | 1319.75 | 2.4% | 6/6 |

See [paired blocks and allocation counts](replay.csv) for all variants.
The first variant rotated between blocks. Each variant ran 12 warmups,
one unrecorded block and two allocation warmups. Allocation counts cover
64 separate steps. For the large CAL2 branches we used two warmups, one
allocation warmup, six rotating single steps and four allocation steps.
Six observations are too few for a tail estimate. These are local timings
on a shared host. Hardware traffic counters were unavailable. The byte
counts below refer to buffers, not measured DRAM traffic.

## Execution decisions

- The transposed Pyramid FFT packs active columns into the inverse
  transform's existing buffer. GPI2 uses 240 of 960 columns across 24
  modulation points. Copper uses 480 of 1024 columns per 32-point batch.
  This removes 75% and 53% of first-axis transforms respectively. The
  transpose restores zeros before the second axis. The mask and inverse
  transforms still use the full grid.
- The fast Copper profile uses 96 points on a 512² grid. Native rocFFT
  needs no extra work area here. Two packed 16-plane stacks retain the
  original 64 MiB FFT storage. Packed 32-plane batches took 54.63 ms
  but doubled that storage. We chose 16 for 96 points when at least
  half the columns are empty. This changes the grouping of the intensity
  sum, so we checked the resulting rates and flux against CPU.
- The Fourier pixel integral remains W |F / N|² Wᵀ. A thread shares each
  intensity sample across adjacent signed row sums. Preparation chooses
  the largest divisor of the pixel count up to 16 on Float32 AMDGPU.
  A 22-pixel lenslet uses 11 accumulators, so the first pass evaluates
  the same intensity twice instead of 22 times. Two accumulators gave
  19.87 ms in the initial sweep from 20.40 ms. The table reports the
  independent retest with the final kernel. Each sum follows the original
  order. Clipping follows both passes.
- For compiled 512² ComplexF32 paths, a common real even edge multiplier
  needs 264,196 bytes of active Float32 coefficients instead of 2,097,152
  bytes of ComplexF32 coefficients. The original table remains available
  to the ordinary executor. Total retained storage grows by the compact
  table. Preparation verifies reflection, signed zeros and shared identity.
  The fitted replay used three wavelengths without ghosts.
- At 1024² the SPIDERS low-order camera took 38.25 ms with phase axes
  alone and 35.01 ms with fixed surfaces included. The selected cache
  retains 155,952 bytes of axes and 34,672,708 bytes of fixed masks.
  The existing 128 MiB train cache limit still applies. At 480² the full 12-node GPI2 optical
  graph took 55.62 ms ordinarily, 55.57 ms with axes and 55.37 ms with
  surfaces. That small difference did not justify additional storage.
  All three variants used the packed Pyramid path and came within one
  ADC code of the noiseless CPU reference on the live command sequence.
- The 3072² and 4096² ComplexF32 trains reuse the axes of a separable
  phase. The initial version checked the product against every stored
  coefficient. The follow-up below builds the axes directly in Proper.
  Surface masks stay in the train. The added axes total 1,180,416 bytes
  per 3072² branch and 1,278,576 bytes for the 4096² branch. Other phase
  arithmetic can fall back to ordinary propagation.

### Mixed precision

A 132,098-byte Float16 quadrant widened on read took 70.49 and 67.98 ms
on SPIDERS. Both were slower than the exact Float32 quadrant. Maximum
relative complex field error rose from 4.96 × 10⁻⁶ to 6.45 × 10⁻⁵.
Maximum image error rose from 4.60 × 10⁻⁶ to 4.99 × 10⁻⁵. Storage tests
do not measure peak FP16 arithmetic throughput.

The Classic trial also halved storage for the 22 × 120 Fourier weight
matrix. Float16 weights with Float32 accumulation took 18.65 ms versus
18.72 ms with Float32 weights. The relative flux error reached 1.61 ×
10⁻⁴ against the 5 × 10⁻⁵ limit. Both half-precision trials stay outside
the runtime.

## Proper preparation

The [preparation measurements](preparation.csv) isolate
`prepare_propagation` with warm FFT plans and device synchronization,
eight alternating observations per variant. The field is ComplexF32 and
geometry is Float64. The reference builds a full phase and copies its
quadrant. The candidate writes the quadrant directly using the full grid's
signed FFT coordinates. Stored factors were identical in all nine cases.
Each prepared factor saves one temporary plane. Replay storage is unchanged.

| Side | Device bytes allocated before → after | PTP ms | WTS ms | STW ms |
| ---: | ---: | ---: | ---: | ---: |
| 512 | 2,625,544 → 528,392 | 1.20 → 0.10 | 0.56 → 0.04 | 0.75 → 0.05 |
| 3072 | 94,396,424 → 18,898,952 | 28.08 → 6.66 | 21.62 → 5.98 | 19.35 → 4.87 |
| 4096 | 167,804,936 → 33,587,208 | 34.00 → 9.69 | 33.82 → 8.14 | 34.74 → 8.22 |

## Lazy phase reconstruction

The [captured comparison](lazy.csv) uses the same Proper plans, scratch,
input and destination for both variants. The eager path retains the
ComplexF32 quadrant. The lazy path uses the AOS train's two copied axes
and reconstructs the product on demand, preserving the scale order.
Inputs were tilted Gaussian fields with an asymmetric phase term. The
reference used ordinary Float64 CPU propagation. Field and intensity
relative L² errors were below 2.63e-7 and relative flux error was below
1.42e-7. Both captured paths gave equal complex fields in every case.
Poisoning the eager table and preparation scratch and forcing garbage
collection did not affect the lazy replay. Each 64-step allocation check
returned zero host and device bytes.

| Side | Phase bytes eager → lazy | PTP ms | WTS ms | STW ms |
| ---: | ---: | ---: | ---: | ---: |
| 512 | 528,392 → 4,112 | 0.706 → 0.612 | 0.442 → 0.371 | 0.530 → 0.450 |
| 1024 | 2,105,352 → 8,208 | 3.828 → 3.842 | 2.115 → 1.966 | 2.073 → 1.988 |
| 3072 | 18,898,952 → 24,592 | 31.94 → 30.90 | 17.53 → 16.95 | 18.17 → 17.24 |

Times are medians of block means, including completion after each replay.
The initial run used ten alternating pairs of eight steps. The smaller
grids were noisy, so their rows above use twelve pairs of 64 steps.
For 1024² WTS the original eight-step blocks split 5/10 and the direction
of the median reversed on repeat. For 1024² PTP the longer test split
6/12. The 3072² lazy path won 10/10, 10/10 and 9/10 pairs respectively.
Use the storage reduction and end-to-end graph measurements when deciding
where to reconstruct phases. Proper's standalone API continues to store
the quadrant. AOS selects lazy axes only on qualified train grids.

## CPU applicability

The ordinary CPU path still uses FFTW, dense atmospheric transfers and
the existing CPU sensor integrators. A separate [one-thread CPU experiment](cpu.csv)
tested whether the two phase optimizations would transfer to prepared
plane-to-plane propagation. It did not change CPU defaults.

| Field | Side | Phase construction ms, full → quadrant | Replay ms, stored → lazy |
| --- | ---: | ---: | ---: |
| ComplexF32 | 512 | 1.149 → 0.232 | 23.35 → 23.19 |
| ComplexF32 | 1024 | 4.789 → 0.935 | 115.04 → 114.32 |
| ComplexF64 | 512 | 2.318 → 0.320 | 11.43 → 11.35 |
| ComplexF64 | 1024 | 4.906 → 0.625 | 50.28 → 49.14 |

The prototype uses Proper's strided CPU phase routines with the original
signed coordinates and a quadrant-sized destination. It won all ten paired
blocks in each construction case. At 1024² the allocations dropped by about
8 MiB for ComplexF32 and 16 MiB for ComplexF64. This only times building
the phase with warm workspaces. It excludes FFT planning and graph setup.

For replay, the existing prepared quadrant and the AOS lazy axes shared
the same FFT plans and input. Both allocated zero warmed bytes and gave
identical fields. Differences of 0.6–2.3% across the four cases were too
small to justify changing CPU execution from this isolated comparison.
The timings are medians of ten alternating pairs with one construction,
four 512² replays or two 1024² replays per block. Additional 17² and 18²
checks covered the odd and even quadrant boundaries.

## Captured graph preparation

The [graph benchmark](graph.jl) ran each instrument in a fresh Julia
process with existing package caches. It used AOS `0c468642`, Proper
`d63ddc2` and the unmodified generated definitions at
`adaptive-optics-simulations` `63de441`. Each process used the thread
counts and local ROCm environment below. The [observations](graph-preparation.csv)
separate the first call from five repeated builds. Each timing includes
device synchronization. A full GC preceded each build outside the timer.

| Graph | First preparation | Reported compilation | Warm preparation | Resolved graph only | Reset |
| --- | ---: | ---: | ---: | ---: | ---: |
| SPIDERS low-order, 2 nodes | 73.45 s | 70.13 s | 1,373 ms | 857 ms | 0.35 ms |
| GPI2 optical reference, 12 nodes | 112.73 s | 107.23 s | 1,164 ms | 216 ms | 1.90 ms |

Preparation sums the declaration (load, settings and graph document)
and system (bindings, graph construction, warmup, reset, HIP capture
and instrument setup) for each trial. All repeated figures are medians.
The resolved column separately calls `prepare_algorithm_graph` with the
last definition. It still creates a fresh graph and capture. Imports
(4.89 and 5.44 s), device setup (0.58 and 0.55 s) and the first public
step (0.36 and 1.00 s) are outside preparation. Julia's `@timed`
compilation and GC counters can overlap.

Warm preparation allocated 1,042 MiB on the host and 146 MiB on the
device for SPIDERS, and 322 and 439 MiB for GPI2. These are cumulative
allocations reported by Julia and AMDGPU. Peak and retained memory
were outside this experiment.

GPI2 declaration alone took a median 702 ms. Reuse the resolved
definition when its bindings and configuration remain valid. For a
repeat with identical bindings and starting inputs, reset the existing
graph. Both first-frame products (SPIDERS intensity and GPI2 photon rate)
matched exactly after reset on all six trials. All nodes were captured.
Warmed steps and replays allocated zero host and device bytes. Timed
GPI2 resets reported 128 host bytes, with zero on SPIDERS. Neither
reset allocated device memory.

### Reusing fixed optical geometry

The [train experiment](train.jl) built a fresh SPIDERS low-order train
owner using the existing geometry argument. It shared only fixed masks
and surface geometry in addition to the original plan and input bindings.
Every owner had separate output, wavefront field and FFT scratch. The
reference came from the captured graph. After poisoning each new output,
the complex field and intensity matched the reference exactly. The parent
graph also reproduced both products after reset.

| Owner preparation | Median ms | Host MiB allocated | Device MiB allocated |
| --- | ---: | ---: | ---: |
| Recompute masks and surfaces | 745.76 | 557.9 | 141.2 |
| Reuse masks and surfaces | 347.35 | 157.8 | 117.2 |

Reuse was faster in all six alternating pairs after warmup. Individual
times varied from 613 to 1,322 ms and from 207 to 937 ms respectively.
The 53% reduction in median time applies only to this owner. The timers
exclude binding allocation, enclosing graph capture and output checks.
This experiment retained the original plan and device throughout. It
does not establish reuse across different optics, sampling or devices.

A separate SPIDERS compilation trace included 5.44 s for the declaration
wrapper, 5.18 s for GPUCompiler inference machinery, 4.44 s for the
runtime OPD train warmup method and 2.40 s for mask resampling. These
are individual compilation records. The warmup method runs before
HIP capture. The trace does not time HIP capture itself.

## Reducing graph preparation time

Follow-up measurements used the same single-threaded environment and
instrument definitions. The AOS and Proper changes started from local
`main` at `eb1948e0` and `d63ddc2`, respectively. The AOS checkout had
an unrelated untracked FFT comparison. The Proper checkout was clean.
The changes use a small in-memory YAML workload and an 8² host relay
for precompilation. Scalar optical
trains can borrow frozen geometry and masks from an idle graph with the
same device, node name and plan. Each new train binds its wavefront to
its own FFT scratch from the start. Proper advances the reference
geometry while preparing the optical primitives. Full graph capture
still warms the complete frame, resets the simulation, then records it.

### Cold and repeated builds

[Stage measurements](preparation-stages.csv) include the first process
with the precompile changes alone (`first`), a SPIDERS comparison after
geometry reuse (`rebuild2`), the final [paired driver](rebuild.jl)
(`llfinal`, `gpifinal`) and the original [graph driver](graph.jl) on the
final code (`lloriginal`, `gpioriginal`). The paired driver uses a different
call sequence. Use the original driver for comparisons to the earlier run.

| Graph | First preparation, s | Reported compilation, s | Warm preparation, ms | Resolved graph only, ms | Reset, ms |
| --- | ---: | ---: | ---: | ---: | ---: |
| SPIDERS low-order | 73.45 → 51.70 | 70.13 → 48.83 | 1,373 → 1,075 | 857 → 661 | 0.35 → 0.35 |
| GPI2 optical reference | 112.73 → 82.62 | 107.23 → 77.82 | 1,164 → 1,159 | 216 → 308 | 1.90 → 1.97 |

The arrows compare the [earlier baseline](graph-preparation.csv) with
the final runs, using the same timer boundaries. Compilation still
accounts for about 94% of first preparation. The five repeated GPI2
graph builds ranged from 198 to 645 ms. Their median rose, while the
median for the complete warm preparation changed by less than 1%.

The first SPIDERS observation with the two precompile workloads alone was
69.46 s. Rebuilding the package caches and loading AOS, Proper and YAML
took 22.55 s in that environment. That figure includes compilation and
imports. The Proper extension package image grew by about 8.3 MiB. First
calls are single observations in separate processes on a shared host.
Compilation, GPU setup and system load can vary. These measurements do
not isolate a speedup attributable solely to precompilation.

### Rebuilding the same resolved definition

The paired driver alternated six pairs after one warmup pair. Both arms
created a new captured graph, including its own state, outputs and FFT
scratch. The second arm used `prepare_algorithm_graph(definition;
reuse=graph)`. Validation reads and the explicit GC before each build
were outside the timer.

| Graph | Fresh ms | Reuse ms | Fresh → reuse host MiB | Fresh → reuse device MiB |
| --- | ---: | ---: | ---: | ---: |
| SPIDERS low-order | 345.63 | 117.25 | 558.0 → 157.9 | 94.6 → 70.6 |
| GPI2 optical reference | 129.18 | 126.69 | 19.5 → 19.4 | 436.5 → 436.5 |

The first reuse call included 1.57 s of compilation for SPIDERS and
2.21 s for GPI2. SPIDERS benefited in all six pairs, saving about 228 ms
per warm rebuild. At that rate it takes about seven rebuilds to offset
the initial compilation. GPI2 saw little benefit from reusing surfaces.
Prefer `reset_graph!` for another run on the same graph. The earlier SPIDERS
pair with geometry reuse alone took 758.35 and 346.95 ms. Direct axes and
scalar planning reduced fresh device allocations from 292 to 135 and
from 152,589,910 to 99,199,384 bytes. These are cumulative allocation
requests. The graph's persistent storage was not measured.

### Captured replay and CPU comparison

Both SPIDERS nodes and all 12 GPI2 nodes participated in HIP capture. All 14
builds per graph reproduced the original Radeon products exactly on
their first frame and after reset. The replay columns give the median
synchronized time and **total** allocations for a warmed block of 64 steps.

| Graph | Replay ms | Host bytes | Device bytes | Relative field error | Maximum relative image error | Maximum relative flux error |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| SPIDERS low-order | 33.18 | 0 | 0 | 6.77e-7 | 6.53e-7 | 6.14e-7 |
| GPI2 optical reference | 55.27 | 96 | 0 | 1.33e-6 | 1.81e-6 | 1.37e-6 |

The GPI2 host total matches the size of the periodic eager GC allocation
observed in earlier runs. This block did not trace its origin. Eager GC
remained enabled. GPI2's CPU and Radeon runs generated different initial
atmospheric phases with the same configuration. Comparing those different
inputs gave a relative field difference of 1.44. After timing, the driver
copies the initial Radeon phases into the CPU graph and verifies exact
input equality. The table compares the resulting science relay field,
intensity and photon rate. SPIDERS used its original inputs throughout.
The intensity sums on the Radeon were 3,175.64538 and 44,455.54267 for
SPIDERS and GPI2 respectively. The GPI2 photon rate summed to 102,743,656.92.

Proper passed 1,866 CPU and 1,707 Radeon prepared propagation checks.
Review extended the CPU comparisons to all three supported field and
geometry precision pairs. The Float32-only PTP case exposed a coefficient
rounding difference of up to 5.85e-8 in the resulting phase factors.
After matching the ordinary CPU loop's rounding order, all factors agreed
exactly. The Radeon timings above use Float64 geometry.
AOS passed 963 HIP capture and train checks, 1,117 CPU optical checks
and 2,556 CPU graph and input-copy checks. The isolated graph core then
passed all seven checks including three new assertions on pending
submissions and independent delayed state.

### Phase preparation

The [phase benchmark](axes.jl) compared the default stored quadrant with
`phase_storage=:axes` on the Radeon, with eight alternating observations
per mode on warmed FFT plans. The folded coefficients matched
exactly on device, including signed zeros, for all nine transforms.
The [raw observations](axes.csv) use a ComplexF32 field, Float64 geometry,
a 1.57 µm wavelength, 41.1 µm pitch and −13 mm propagation.

| Side | Device bytes per phase | PTP ms | WTS ms | STW ms |
| --- | ---: | ---: | ---: | ---: |
| 1024 | 2,105,352 → 8,208 | 0.490 → 0.040 | 0.411 → 0.026 | 0.441 → 0.030 |
| 3072 | 18,898,952 → 24,592 | 3.093 → 0.076 | 3.876 → 0.074 | 3.008 → 0.064 |
| 4096 | 33,587,208 → 32,784 | 5.251 → 0.076 | 4.981 → 0.066 | 5.187 → 0.065 |

Allocation sizes refer to preparation of one active phase. The previous
lazy train already retained compact axes. Direct construction avoids
building a temporary quadrant and testing every product to recover them.
The new gain applies during preparation.

## Graph construction and instrument configuration

The baseline used local AOS `27c6f97b`, Proper `a31961e` and PipeWireAORTC
`22c2c62f`. The candidate used the AOS changes here and PipeWireAORTC
`f04b2b30` on `codex/instrument-latency`. Both arms used the same Proper,
resolved dependency versions and generated instrument definitions. The
earlier results above used the registered RTC, so compare within this series.

Each [graph driver](graph.jl) process started with package caches built.
Declaration covers file loading, settings and graph selection. System covers
bindings, graph construction, warmup, reset and HIP capture. Preparation
combines those two intervals. Julia compilation time is part of this total.
Imports and device initialization are separate.

### First preparation

| Series and graph | Declaration, s | System, s | Preparation, s | Julia compilation, s |
| --- | ---: | ---: | ---: | ---: |
| Original order, SPIDERS | 17.51 → 17.16 | 50.38 → 65.92 | 67.88 → 83.08 | 63.79 → 78.60 |
| Original order, GPI2 | 50.35 → 46.43 | 68.94 → 82.74 | 119.29 → 129.16 | 113.90 → 121.41 |
| Reverse order, SPIDERS | 15.31 → 14.44 | 40.47 → 45.27 | 55.77 → 59.71 | 52.55 → 56.22 |
| Reverse order, GPI2 | 31.62 → 22.97 | 49.63 → 41.96 | 81.25 → 64.93 | 77.31 → 61.07 |
| Fixed affinity, SPIDERS | 14.10 → 10.26 | 41.22 → 36.84 | 55.32 → 47.10 | 51.77 → 43.62 |
| Fixed affinity, GPI2 | 29.00 → 22.36 | 50.85 → 42.73 | 79.84 → 65.08 | 75.28 → 60.52 |

All arrows show baseline → candidate. The [first series](compilation-latency.csv)
ran the baseline first. Both graphs got slower overall. Imports also rose
from 5.55 to 8.33 s for SPIDERS and 6.47 to 9.55 s for GPI2. We repeated
the first build in reverse order and then baseline first with both processes
restricted to logical CPUs 6 and 8. The [counter runs](compilation-counters.csv)
used one fresh process per revision per graph. They include CPU instructions
and cycles in user space for the whole process, including imports, device
initialization and verification. They do not isolate the compiler or measure
GPU instructions.

With fixed affinity, first preparation fell by 14.9% for SPIDERS and
18.5% for GPI2. Declaration time fell in all three untraced comparisons.
The overall timing was sensitive to the run, especially for SPIDERS.
These are single pairs on a shared host. The size of the speedup remains
uncertain.

First preparation consistently allocated less host memory. SPIDERS went
from 6.32 to 5.40 GiB (14.5%) and GPI2 from 7.85 to 6.42 GiB (18.2%).
User-space CPU instructions fell by 5.3–5.4% for SPIDERS and 14.0% for
GPI2 across both counter runs.

### Repeated preparation and replay

| Graph | Warm preparation, ms | Resolved graph, ms | Reset, ms | Replay, ms |
| --- | ---: | ---: | ---: | ---: |
| SPIDERS low-order | 1,362 → 1,663 | 940 → 900 | 0.34 → 0.36 | 34.92 → 39.75 |
| GPI2 optical reference | 1,072 → 1,366 | 251 → 425 | 1.94 → 2.02 | 55.70 → 57.79 |

These are medians of five subsequent trials from the first series.
The resolved graph skips instrument loading. Warm GPI2 declaration
allocations fell by 16.9 MiB. Device allocations for preparation were
unchanged at 94.75 MiB for SPIDERS and 437.20 MiB for GPI2.

### What compiled

Julia's `--trace-compile-timing` ran separately from the measurements.
A record can include multiple inlined methods. A method disappearing
from the trace does not by itself show how much wall time was saved.

- The baseline topological sort specialized a mapping of names over the
  full admitted node tuple. It also built a second tuple of outputs in the
  same order. The new sort returns names. Preparation selects each node,
  output and optional source by name before entering its device context.
- A single cold lookup resolves each frame or parameter binding by node
  and port. This avoids separately compiling searches for every remaining
  tail of the binding tuple. Each prepared owner still holds concrete
  named tuples. Capture, reset and frame execution use the same paths.
- The optical cache decision runs before specializing on the detailed
  train. ZEMAX provenance checks still parse and validate both snapshots,
  check hashes and compare the generated graphs. Only generation needs the
  ordered glass and prescription documents for writing.
- The RTC optics extension precompiles file loading by signature and
  exercises settings, component expansion, bindings and graph construction
  on a two-channel host response. The workload requires no instrument
  files, GPU or running service.

| Trace records | SPIDERS | GPI2 |
| --- | ---: | ---: |
| Total | 1,000 → 846 | 1,926 → 1,683 |
| With `InstrumentConfiguration.` in the signature | 170 → 119 | 244 → 195 |
| Ordering nodes, s | 0.516 → 0.012 | 2.639 → 0.020 |

The ordering row sums records containing `_ordered_graph_nodes` before
and `_graph_node_order` after. The separate GPI2 compilation for train
cache selection on an unsupported grid disappeared.
The large dictionary reversal for GPI2's glass catalog also disappeared.
The remaining compilation records for `_prepare_graph_execution` total
7.09 s and 8.53 s, and those mentioning `GPUCompiler.GPUInterpreter`
total 6.58 s and 7.51 s for SPIDERS and GPI2 respectively. Both traces
still include 32 recompilations.

The RTC optics extension's package image grew from 0.25 to 13.29 MiB.
The AOS Proper extension grew from 9.97 to 19.10 MiB. Rebuilding the
affected caches and importing all benchmark packages took 95.1 s while
tests were also running. That is a one-time observation including imports.
It does not isolate the incremental cost of either workload.

### Verification of the latency changes

All runs captured both SPIDERS nodes or all 12 GPI2 nodes. The first
frame and the frame after reset agreed exactly in each trial. All fresh
processes reproduced the previous Radeon sums of 3,175.64537897 for
low-order intensity and 102,743,656.92042 for photon rate.
The five warmed frames and replays per
graph used zero host and device bytes. Warm GPI2 resets allocated 128 host
bytes apiece on both revisions. These checks compare runs on the Radeon.
The previous section records the matched-input CPU reference.

The CPU input-copy, algorithm graph and ZEMAX selectors passed 3,169
checks, including an eleven-node graph with reversed declarations and
distinct parameter bindings, snapshot validation and deterministic
regeneration. AOS passed 963 Radeon checks. RTC passed 179 component,
binding and settings checks without AOS, then 298 CPU optical integration
checks with the extension loaded. CUDA stayed unloaded.

### Reproducing the latency measurements

The local run directory `graph-latency-20261215` holds the resolved
environment, raw timings, import profiles and compilation traces. AOS and
Proper started on local main. The repeat runs used a detached AOS
baseline. The RTC used a separate worktree for the candidate. Untracked
AOS FFT pair results and local application edits were left untouched.

Use the environment below with all three local packages developed. Build
caches before timing, then repeat the two `graph.jl` commands below in
fresh Julia processes. For the separate traces add
`--trace-compile-timing --trace-compile=<instrument>.txt` before the
script path. No custom system image was used.

The fixed-affinity counter run used the following command. Omit
`taskset -c 6,8` for the unrestricted run and substitute
`"$GPI2" optical-reference photon_rate` for the second graph.

```sh
perf stat -x, -e instructions:u,cycles:u -- taskset -c 6,8 \
    julia --startup-file=no -t1 --project="$RUN/env" \
    -e 'include(ARGS[1]); GC.gc(true); sample_graph(1, ARGS[2], ARGS[3], Symbol(ARGS[4]))' \
    "$HERE/graph.jl" "$SPIDERS" llowfs intensity
```

## GPU compiler invalidation and frame capture

This comparison starts at AOS `d78d19eb` on local main. Proper `a31961e`,
PipeWireAORTC `f04b2b30` and the two generated definitions are the same as
in the preceding comparison. The untracked FFT pair results and the local
edits in the application checkout were left alone. The application graphs
use the Radeon 680M, AMDGPU 2.13.1, GPUCompiler 2.29.0 and Julia 1.13.5.
Julia 1.10.14 is outside the supported range.

### Why the first GPU kernel recompiled the compiler

The earlier traces showed Julia recompiling `typeinf_local` for
`GPUCompiler.GPUInterpreter`. With AMDGPU alone, Julia found this method
in the package image. The full instrument environment needed another
5.43 s and 496 MiB to compile that one signature. Importing AMDGPU first
still cost 6.45 s and 542 MiB.

Julia's method invalidation log traced the change to
`convert(::Type{Vector{Compiler.MethodMatchTarget}}, ::AbstractArray)`.
Loading StaticArrays added two applicable methods for sized arrays.
In a fresh process with only AMDGPU loaded, adding StaticArrays alone
reproduced the invalidation. The cache lookup took 30 µs before the import
and recompilation allocated 542 MiB afterwards.

AOS used Interpolations only for bilinear sampling of measured mirror
influences. This dependency brought in StaticArrays. The resampler now
computes the source interval and fractional offset once per coordinate.
It interpolates down each source column and then across in Float64 before
scaling and converting to Float32. It still rejects uncovered coordinates.
At the last sample the last interval gets weight one on its upper value.

Resolving the same application environment offline removed ten packages,
including Interpolations and StaticArrays. No remaining version changed.
The original compiler probe with the full imports then used 24 µs and
192 bytes. Other applications may load StaticArrays independently and
still see the invalidation. No runtime code calls Julia compiler internals
or changes package load order.

### Capture and first preparation

Warmup and native recording now call one non-inlined frame function that
enqueues the nodes and publishes delayed links. Preparation still checks
every node before warmup, waits for completion, resets nodes and delayed
buffers, then waits again before recording. Replay and completion hooks
are unchanged.

The [three runs per instrument](capture-latency.csv) used the original
graph driver with the same import order. `base` is the starting revision,
`after` is AOS alone, and `joint` also includes the RTC change on
`codex/instrument-latency` at `a4c0df04`. Compilation is included in
preparation time. GB and billions of instructions are decimal.

| Graph | Changes | Declaration, s | System, s | First preparation, s | Compilation, s | Host GB | CPU instructions, billions |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| SPIDERS | Baseline | 9.88 | 35.25 | 45.13 | 42.06 | 5.80 | 365.66 |
| SPIDERS | AOS only | 28.64 | 64.46 | 93.09 | 86.67 | 6.38 | 352.76 |
| SPIDERS | AOS + RTC | 23.22 | 69.83 | 93.05 | 85.91 | 5.48 | 332.18 |
| GPI2 | Baseline | 21.86 | 40.65 | 62.51 | 58.43 | 6.89 | 448.46 |
| GPI2 | AOS only | 57.16 | 72.11 | 129.27 | 121.85 | 7.59 | 443.38 |
| GPI2 | AOS + RTC | 52.23 | 75.36 | 127.59 | 119.45 | 6.72 | 420.50 |

The host became busy after the baseline. Load average rose from around
4 to over 20 on 16 logical CPUs. Imports alone took about 10 s compared
with 4.7–5.5 s earlier. Wall time rose substantially for both instruments.
The difference in host load prevents a useful comparison of wall times
in this table. The [paired rerun](#paired-preparation-on-quiet-cores)
limits background work during each measurement.

The separate compilation traces no longer included any records for
`GPUCompiler.GPUInterpreter`. The prior traces contained three per
instrument. The AOS-only traces still spent 12.25 s and 10.74 s compiling
`_prepare_graph_execution` for SPIDERS and GPI2 under load. We have no
isolated timing gain for the shared callback. It keeps delayed publication
and node ordering identical by construction.

### Why the RTC change matters

AOS alone cut allocations during system construction but increased them
during instrument loading. The AMDGPU import invalidated RTC metadata
checks that call `all` and `any` on abstract arrays. Reversing the imports
still left about 1.4 GiB of compiler allocations when requesting the
`load_simulation(::String)` signature. The optional RTC extension asks
Julia to compile this signature with the AOS and AMDGPU methods available.
It adds a 3.87 MiB package image. A fresh request then allocated 525 MiB,
so some recompilation remains.

The combined changes reduced first preparation allocations by 5.6% and 2.6%
and whole-process CPU instructions by 9.2% and 6.2% for SPIDERS and GPI2
respectively. Device allocations during preparation stayed at 94.75 and
437.20 MiB. The counters include imports, six system builds and six
resolved graph builds. They do not measure GPU instructions.

All builds captured both SPIDERS nodes and all 12 GPI2 nodes. The first
frame and the frame after reset agreed exactly in each trial. The sums
across revisions matched the previous Radeon values for intensity and
photon rate. Each of the five warmed frame and replay measurements used
zero host and device bytes.
Warm resets used zero host bytes for SPIDERS and 128 for GPI2 throughout.
CUDA stayed unloaded.

### Paired preparation on quiet cores

The [paired measurements](paired-capture.csv) compare the baseline with
both changes together (`current` uses AOS from this commit and RTC
`a4c0df04`). Each pair ran the baseline first, with fresh Julia processes,
the same driver and identical input hashes. First preparation includes
loading the instrument definition and building the system, including
compilation and capture. Imports and device initialization are separate.
Warmed values are medians of five subsequent measurements per process.

| Graph | First preparation, s | Compilation, s | Host GB | Warm preparation, ms | Warm replay, ms |
| --- | ---: | ---: | ---: | ---: | ---: |
| SPIDERS | 39.10 → 36.06 | 36.09 → 33.52 | 5.80 → 5.48 | 1266 → 997 | 31.49 → 31.95 |
| GPI2 | 63.05 → 61.03 | 58.92 → 56.78 | 6.89 → 6.72 | 964 → 935 | 52.94 → 52.97 |

First preparation took 7.8% less time for SPIDERS and 3.2% less for GPI2.
System construction saved 3.99 s and 5.80 s respectively, while instrument
loading cost an extra 0.95 s and 3.78 s. The processes executed 9.6% and
6.1% fewer user-space instructions. With one pair per instrument, these
are observations for the combined changes. The timings cannot isolate
the effect of AOS or establish a replay speedup.

All 24 system builds captured every node and produced identical frames
before and after reset. Output sums matched across revisions. Device allocation
during preparation stayed constant. Every warmed frame and replay used
zero host and device bytes. Reset still used 128 host bytes for GPI2
and zero for SPIDERS.

Julia ran on CPUs 6 and 8. We sampled utilization once per second and
checked the preceding 15 seconds before each run. The Radeon averaged
0% before every run. The CPU group includes CPUs 6–9 to cover the SMT
siblings. We subtracted the benchmark process's CPU time to estimate
background activity during each run.

SPIDERS ran on an idle host. Mean background CPU use was 3.0% for the
baseline and 8.6% for the candidate. For GPI2, other jobs kept the host
busy. The paired GPI2 runs used quiet benchmark cores with 3.4% and 4.5%
other work, while background use across the host was 20.3% and 22.1%.
A separate candidate run with 2.0% background CPU use took 49.54 s.
We excluded it because no baseline completed under matching whole-host
idle conditions.

### Checks and reproduction

The 50 CPU mirror tests include exact endpoints, an off-centre impulse,
strided inputs, signed scaling, input validation and a mirror OPD check.
A separate seeded comparison against Interpolations 0.16.3 matched all
651,330 output values byte for byte. It used five noncontiguous source
planes, Float32 and Float64 input, seven pupil sizes from 1 to 128 and three
command scales. The Radeon capture checks passed 104 assertions covering
changed inputs, delayed publication, command updates, reset and allocation
limits.

The CPU RTC package and measured-influence selectors passed 138 checks
with the optional extension inactive.

The local `capture-latency-20261215` directory contains the resolved
environment, diagnostic scripts, logs and traces. The paired runs used
`idle-capture-20261215` with separate baseline and current environments,
utilization samples and per-process logs. Use the two `graph.jl`
commands in the reproduction section with package caches built and prefix
each with `perf stat -x, -e instructions:u,cycles:u -- taskset -c 6,8`.
Use separate fresh processes with `--trace-compile-timing` and
`--trace-compile=<instrument>.txt` for compilation records. For the
invalidation probe, time the `precompile` statement for the affected
`typeinf_local` signature from the baseline trace in each fresh process.
Compare with AMDGPU alone and with the driver's imports. The signature
depends on Julia and GPUCompiler versions.

## Precompiling instrument configuration and ZEMAX preparation

This comparison started at AOS `c5b77025` on `main`, with only unrelated
untracked FFT results present. The RTC `codex/instrument-latency`
worktree started clean at `a4c0df04` and ended at `5bb10c40`. Proper
stayed at `a31961e`. The simulations used the same local input files at
`63de441` with pre-existing changes. No calibration or optical parameters changed.

### First configuration and preparation

The [measurements](instrument-startup.csv) cover a fresh process per
instrument, revision and backend with package caches already built. The
table uses the first timed pair, including the GPI2 CPU sample discussed
below. Configuration includes loading, settings and graph resolution.
Preparation adds system construction, including capture on the Radeon.
Both exclude imports, device initialization and the first frame. Host
allocation totals include compilation and use decimal MB.

| Graph | Backend | Configuration (s) | Configuration (MB) | Preparation (s) |
| --- | --- | ---: | ---: | ---: |
| SPIDERS | CPU | 10.64 → 8.80 | 898 → 391 | 24.12 → 27.22 |
| GPI2 | CPU | 28.61 → 25.95 | 1,946 → 1,318 | 54.17 → 51.11 |
| SPIDERS | Radeon | 15.58 → 9.24 | 1,382 → 478 | 57.38 → 66.58 |
| GPI2 | Radeon | 31.21 → 18.26 | 2,587 → 1,427 | 78.51 → 65.35 |

The first configuration used 32–65% fewer host bytes. Full preparation
used 16.6–21.3% fewer host bytes with unchanged device allocation totals.
The host was shared. SPIDERS system construction alone grew from 41.80
to 57.34 s on the Radeon. On the repeat it took 52.43 s, with
8.01 s for configuration and 60.44 s overall. Both SPIDERS observations
exceeded the original 57.38 s. These individual trials show no end-to-end
speedup for SPIDERS. The build used about 4.09 GB of host allocations in
all three runs.

### Where compilation moved

The [separate traces](configuration-traces.csv) use AMDGPU imports and
time each configuration stage independently. The RTC workload parses a
small in-memory response graph and exercises scalar and array settings.
After loading the GPU array methods, loader and settings recompilation
records fell from 25 to zero for SPIDERS and 28 to zero for GPI2 with
RTC alone. First-time compilation still occurs. Traced settings
allocations fell from 302 to 1.37 MB and from 423 to 1.19 MB respectively.

AOS then precompiled provenance validation and component preparation
for the mapping type returned by its strict YAML reader. No instrument
files are read at precompile time. Relative to RTC alone, traced loader
allocations fell from 714 to 319 MB for SPIDERS and from 1,512 to 1,021 MB
for GPI2. The two signatures were cached with AOS and YAML alone.
Probing after each import showed that HIL, then RTC, could each invalidate
both. A separate probe of the loaded CPU stack found that adding AMDGPU
also invalidated both. The Proper and FITSIO probes showed no invalidation.
The combined GPI2 trace includes two recompilations during loading,
taking 0.83 s for provenance and 0.98 s for component preparation.
SPIDERS recorded none. These findings depend on the import sequence
and package set.

The RTC host and AMDGPU extension images grew by 0.56 and 4.09 MiB.
The AOS YAML extension grew by 6.33 MiB. The incremental rebuild and
import runs took 78 s for RTC and 65 s for AOS on this host.

### Parity and reproduction

The full declaration, resolved settings and selected graph document
matched the saved CPU inputs exactly. All three reset and replay cycles
reproduced each process's first frame bit for bit. Both Radeon graphs
captured every node (2 and 12) and replayed with zero host and device
allocations. Warm reset still used 128 host bytes for GPI2. CPU replay
remained at zero bytes for SPIDERS and 24,624 bytes for GPI2. Warm
configuration and replay reported zero compilation time.

The Radeon fields and images matched their own baselines exactly. With
identical CPU phase screens, the largest relative errors against CPU
across the two instruments were 1.34 × 10⁻⁶ for the complex field,
1.82 × 10⁻⁶ for images and 1.39 × 10⁻⁶ for total flux. The SPIDERS CPU
outputs matched exactly.

The first GPI2 CPU run after the changes failed a stricter cross-process
bitwise check after timing. Its error columns are empty. With identical
phase screens, three subsequent processes matched the baseline complex
field and science intensity exactly. The Pyramid photon-rate image differed
by at most 9.03 × 10⁻⁸ in relative L² norm and 2.38 × 10⁻⁸ in total flux.
The within-process reset checks remained exact. In a separate experiment
the binding guard correctly rejected changing FFT plans on a prepared
sensor. Preparing a fresh binding for each of three FFTW plan pairs
with fixed input reproduced differences of 9.08 × 10⁻⁸ to 1.05 × 10⁻⁷
in image norm. Restoring the original plans restored the exact output.
This accounts for the scale of variation. The first process's plans
were not recorded.

Run the `zemax` selector and RTC's `test/captured_optical_preparation.jl`
with `PIPEWIREAORTC_TEST_BACKEND=cpu` and `amdgpu` in separate processes.
The ZEMAX selector passed 608 checks and RTC passed 256 core checks,
300 CPU optical checks and 308 Radeon optical checks.

Use Julia 1.13.5, AMDGPU 2.13.1 and the resolved `idle-capture-20261215/current`
environment with one Julia, BLAS and FFT thread. Set `RUN` to the local
`instrument-compile-20261215` directory, which contains the measurement
driver, logs and stage traces. Set `WORK` to a fresh scratch directory
and `ENVIRONMENT` to the resolved project directory. From the AOS
root, run `bash "$RUN/reproduce.sh" save "$WORK" "$ENVIRONMENT"` before
the changes and repeat with `check` using the same scratch directory and
resolved environment. The driver pins CPUs 6 and 8, measures SPIDERS
`fitted-no-ghosts/llowfs` and GPI2 `optical-reference` in reverse order
on the second pass, and checks fields, images and flux against the saved
inputs. For separate traces run `stages.jl` with
`--trace-compile=stderr --trace-compile-timing`, the definition path,
graph name, `amd` and the saved input file. CUDA remained unloaded.

## Graph construction and capture compilation

The [graph build measurements](graph-build.csv) start at AOS `cdf105e1`
on `main` in the existing AdaptiveOpticsSim.jl checkout. Only the unrelated
untracked FFT results were present. We kept RTC at `5bb10c40`, Proper at
`a31961e` and the same simulation inputs at `63de441` with local changes.
Julia 1.13.5 used AMDGPU 2.13.1 on the Radeon 680M. CUDA stayed unloaded.

### First build from a resolved instrument

Each row compares two fresh processes with package caches already built.
The timed call to `prepare_system` includes graph loading, preparation,
warmup and capture. Imports, device initialization, instrument configuration
and the first public frame are timed separately. The `before` and `final`
runs reverse instrument order. User instructions and cycles come from
`perf stat` enabled only around `prepare_system`. Host bytes include
temporary compiler allocations.

| Instrument | Build (s) | Julia compilation (s) | Host allocations (MB) | User instructions (billions) |
| --- | ---: | ---: | ---: | ---: |
| SPIDERS | 37.10 → 47.43 | 33.45 → 43.12 | 4,088 → 3,789 | 185.75 → 182.97 |
| GPI2 | 64.92 → 63.44 | 47.45 → 57.50 | 4,117 → 4,113 | 237.15 → 198.74 |

SPIDERS allocated 299 MB less on the host (7.3%). GPI2 used 16.2%
fewer user instructions with little change in host bytes. Timings were
mixed on this shared machine. The one-minute load average at process
start ranged from 10.5 to 20.9. The change did not demonstrate a faster
first build across both instruments. Rebuilding from the same model
reported zero compilation in both revisions. The new rebuilds took
1.34 s for SPIDERS and 0.86 s for GPI2.

### What compiled

The baseline traces showed compilation of graph configuration methods,
temporary arrays for heterogeneous nodes, optical train lowering and the
frame callback. Graph loading now builds its tuple directly. A single
pass checks the optical steps and collects distinct mask roles in order.
The preparation loops limit specialization on configuration and binding
types. Each device callback receives the local bindings for its node.
Execution still uses concrete prepared segments.

Capture checks every node before warmup, then records the ordered owners
and delayed links. Node labels and their port descriptions stay outside
the frame callback. The same callback runs for warmup and capture. The
recorded device graph and its buffers still belong to one preparation.

The separate `baseline` and `tracefinal` runs use
`--trace-compile=stderr --trace-compile-timing`. During the build,
the number of records for `graph_node_configuration` fell from 4 to 2
for SPIDERS and from 18 to 1 for GPI2. Records for collecting and
widening arrays of GraphCore types fell from 6 to 0 and from 12 to 6.
Total records fell from 452 to 442 and from 645 to 626. Counts describe
specializations seen by the tracer. The count gives each record equal weight.

The sum of trace entries from `_prepare_graph_execution` up to the
`PreparedAlgorithmGraph` constructor grew from 9.23 to 10.58 s for
SPIDERS and from 8.28 to 9.32 s for GPI2. This interval includes
downstream compilation. For example, SPIDERS spent 5.31 s compiling
`_propagate_train_field!` separately in the new trace. Counting only
the capture entry point would miss that cost.

### Changing only node names

After each final trace we compared host compilation for the old capture
method (copied under a private name) and the new one in the same process.
Both were warmed on the original node types. We then used `precompile`
with three fresh sets of node names, alternating method order. Owner
types, bindings, context and link types stayed fixed.

| Instrument | Median compilation (ms) | Median host bytes |
| --- | ---: | ---: |
| SPIDERS | 1,615 → 151 | 3,275,768 → 500,048 |
| GPI2 | 903 → 183 | 16,946,032 → 5,190,864 |

This measures the extra host compilation for a renamed layout. It excludes
device recording and does not predict the first build of a new owner type.

### Exploratory variants

The CSV retains two exploratory variants. A dynamic enqueue loop
(`pilot`, run with local method replacements) increased GPI2 host
allocations to 4,193 MB. A separate call per owner with the named node
tuple still in the callback (`after`, `repeat`, and traced `updated`)
left the callback dependent on node names. The two untraced GPI2
builds of this variant took 45.54 and 73.06 s. A second process had
Radeon queues during the exploratory trials. These samples are excluded
from the main pair.

### Checks and reproduction

The declaration, settings, graph document, sampled complex fields,
intensities and GPI2 photon rates matched the saved baseline exactly.
We checked five reset and replay cycles and a fresh build in each
process. Both revisions captured all nodes (2 for SPIDERS, 12 for GPI2),
retained the same device allocation totals (99,348,152 and 458,438,336
bytes per build) and used zero host and device bytes during warmed
replay. Warm reset used zero host bytes for SPIDERS and 128 for GPI2.
After 64 warmup frames, another 64 consecutive frames on the updated
graphs also allocated zero bytes on host and device. Median frame times
were 37.08 ms and 56.80 ms respectively. Reset restored the first frame.

The CPU `algorithm-graphs` selector passed 2,530 checks. These include
mask role order across live OPD steps and rejection of incompatible
output sampling. CPU optical trains, sampled masks and runtime OPD
passed a further 691 checks. The Radeon graph checks passed 104 assertions, including
changed inputs, delayed publication and reset. The Radeon Proper capture
and runtime OPD tests passed another 1,014 assertions.

To repeat the first-build timing, use the [graph driver](graph.jl)
commands in the reproduction section below and compare the first
`system` row. For the additional measurements and saved-output checks,
the local `graph-build-20261215` directory contains the drivers, traces
and logs. Copy `reproduce.sh`, `measure.jl`, `bench.jl`, `finalbench.jl`,
`layout-v2.jl` and `results.py` into a fresh directory. Export
`ENVIRONMENT` pointing to the same resolved project as the preceding
experiment and `PIPEWIREAO_PREFIX` pointing to the local SDK. From the
AOS root run `bash "$RUN/reproduce.sh" before` at the baseline and
`bash "$RUN/reproduce.sh" after` with the changes, using the same
directory for `RUN`. The script uses CPUs 6 and 8, one Julia, BLAS
and FFT thread, SPIDERS `fitted-no-ghosts/llowfs` and GPI2
`optical-reference`. The two main pairs run separately from the
exploratory variants.

## First compilation of optical operations

This comparison starts at AOS `06f8a0b7` and Proper `a31961e` on their
local `main` branches. The AOS checkout had unrelated untracked FFT
results. The sibling Proper checkout was clean. RTC stayed at `5bb10c40` on
`codex/instrument-latency` and the simulations at `63de441` with local
changes. We used Julia 1.13.5, AMDGPU 2.13.1 and the Radeon 680M.
The drivers checked that CUDA and CUDACore stayed unloaded.

### Where the compiler spent time

SPIDERS `fitted-no-ghosts/llowfs` used 27 steps in a prepared 1,024²
train. GPI2 `optical-reference` used 31 steps in an ordinary 480² train.
We sampled the first system build with Julia's CPU profiler at 3 ms
intervals and collected compiler records with
`--trace-compile=stderr --trace-compile-timing`. The
SPIDERS profiles highlighted compilation of fixed surfaces and the
prepared propagation loop. GPI2 spent time compiling the ordinary
train warmup. We measured the individual host methods with
[`precompile` probes](optical-operations.csv) in fresh processes.

* The old sampled-mask method contained a compiled call to
  `prop_multiply` on the original amplitude map. At runtime it used the
  already resampled mask. Dispatch on the prepared matrix now removes
  the unused call. Host compilation for the mask fell from 2.74 to
  0.30 s and from 149.2 to 21.5 MB. The following explicit probe of
  the unused map operation now compiles it for the first time. The
  `multiply` row shows the cost of that extra probe. It is outside
  the application path for a prepared mask.
* Proper's AMDGPU extension precompiles the aperture, lens and propagation
  entry points for `ComplexF32` fields and `Float64` geometry. The probes
  for all three together fell from 3.19 to 1.68 s and from 243.4 to
  98.6 MB. The extension image grew by 3.39 MiB. The cache build
  succeeded with devices hidden and the expected HIP no-device warning.
  It ran no optical kernels. Rebuilding and importing the two updated
  extensions and their dependents took 56 s on this host.

A separate import-order probe loaded Proper and AMDGPU first. The three
signatures required zero additional JIT bytes there and after loading
AOS. All three required recompilation after loading PipeWire HIL.
After that recompilation, importing RTC and FITSIO required no further
code for these signatures. The instrument driver loads HIL before Proper
and AMDGPU. The import-order probe does not identify an individual
invalidating method.

### First optical build from a resolved instrument

With package caches ready, `prepare_system` includes graph construction,
optical preparation, warmup and capture. The timer excludes imports,
device setup, instrument configuration and the first public frame.
Host allocations are cumulative. JIT memory is the change in
`Base.jit_total_bytes()`, which includes native code and associated data.
`perf stat` counted user-space CPU instructions around this stage.

The table gives medians across three fresh processes per revision.
The [CSV](optical-compilation.csv) has the individual observations.
The original and updated run labels are `before` and `after`, then
`control` and `paired`, then `baseline` and `repeat`. In the latter two
pairs we reversed the order for GPI2. The final pair began after
the competing Radeon workload ended.

| Graph | Build (s) | Compilation (s) | JIT memory (MB) | Host allocations (MB) | Instructions (billions) |
| --- | ---: | ---: | ---: | ---: | ---: |
| SPIDERS | 55.57 → 56.27 | 51.10 → 50.67 | 5.46 → 4.95 | 3,785 → 3,472 | 182.90 → 169.22 |
| GPI2 | 57.69 → 68.81 | 51.16 → 55.79 | 7.09 → 6.84 | 4,109 → 3,931 | 198.86 → 193.17 |

JIT memory fell 9.3% on SPIDERS and 3.6% on GPI2. Cumulative host
allocations fell 8.3% and 4.3% respectively. Both measures fell in
every pair. First builds did not get consistently faster. For instance,
updated GPI2 took 68.81 and 39.30 s with nearly identical instruction counts
(193.17 and 193.16 billion). The first updated GPI2 run also retired
more instructions than its control (217.78 versus 198.65 billion).

A second process had Radeon queues during the interleaved SPIDERS
runs. In the final pair the host varied from about three busy logical
CPUs to nearly all 16 according to one-second samples of `/proc/stat`.
The observed spread prevents attribution of the time differences to
the optical changes alone.

During setup we restored the same local ROCm preference in the control
project and rebuilt its package caches. One GPI2 control stopped before
timing. We restored the missing `data/generated/node-defaults.json` from
`06f8a0b7`, checked it against the working copy and reran the control.
Only completed measurements appear in the table.

We kept the profiled `tracebase` and `traceafter` runs separate. The sum
of SPIDERS sampled-mask records fell from 4.07 to 0.28 s. The GPI2
ordinary warmup entry grew from 5.85 to 6.12 s. Trace timings include
profiling overhead. A zero in a trace column means no separate record
for that method.

### FFT experiments

Both SPIDERS experiments stayed in the benchmark. Recording the known
FFT boundaries in the types of the two prepared segments (`trial`) reduced
JIT memory from 5.43 to 5.03 MB against the original code. The cost was
another specialization for each distinct pattern of skipped FFTs. The
original trace showed 82 method instances for the recursive continuation
across 23 propagation entries, three of them identities. The count
includes instances created by inference. Preventing
inlining at just the FFT and join calls (`barrier`) used 4.95 MB, almost
identical to the updated build. The production code keeps the existing
grouping logic.

### Validation and reproduction

The declaration, settings, graph document, complex fields at the
selected relays, both intensity images and the GPI2 photon-rate image
matched the saved Radeon references exactly, including after reset and
independent reconstruction. Rebuilding from the same resolved model
generated no additional JIT memory and reported zero compilation.
All nodes were captured (2 and 12). Device allocations during the first
build remained 99,348,152 and 458,438,336 bytes respectively.

All six updated builds allocated zero host and device bytes for 64
consecutive replays after 64 warmup frames. The SPIDERS `before` run
and the GPI2 `control` run each reported 128 host bytes across that
series. Their individual timed replays reported zero. Warm reset used
128 host bytes on GPI2 and zero on SPIDERS.

The CPU optical tests passed 691 checks. The AOS Radeon optical tests
passed 1,014 checks and Proper's Radeon prepared propagation selector
passed 1,707. The first AOS Radeon run exposed a race in the geometry reuse
test. The sentinel fill and replay used different streams. With a 64 MiB
fill ahead of the sentinel on the caller's stream, the original test
left NaNs in 100 of 100 attempts. Issuing the sentinel write on the
graph stream passed all 100 with the backlog. Both variants passed
another 100 attempts without the backlog. This correction affects only
the test.

Run `test/test_proper_optical_train.jl`, `test/proper/runtime_opd.jl`
and `check_prepared_train(Array, Backends.HostComputeDevice())` from
`test/proper/prepared_train.jl` for CPU. Use `test/amdgpu_proper_capture.jl`,
`test/amdgpu_proper_runtime_opd.jl` and Proper's
`test/test_prepared_propagation.jl --amdgpu` for the Radeon.
The local `streams.jl` probe exercises both orders. The `probe.jl` and
`cache.jl` scripts measure the individual operations and import sequence.

Run the two [graph driver](graph.jl) commands below and compare the
first `system` rows. To reproduce the interleaved counters and saved-output
checks, copy `measure.jl`, `summarize.py` and `reproduce.sh` from the local
`optic-compile-20261215` directory into a fresh directory. Export
`ENVIRONMENT` and `PIPEWIREAO_PREFIX` as in the graph construction
experiment. Run `bash "$RUN/reproduce.sh"` from the updated AOS checkout
with `RUN` set to that directory. The script uses the same resolved
packages for both variants, with the source paths of AOS and Proper
pointing to their respective revisions. Julia, BLAS and FFT each use
one thread on CPUs 6 and 8.

## Optical compilation when loading PipeWire HIL

We compared local AOS `main` at `ef02683d` with the new precompile
extension. Proper stayed on local `main` at `f4020b5`. The AOS checkout
had unrelated untracked FFT results. Proper was clean. RTC stayed at
`5bb10c40` in the existing
`codex/instrument-latency` worktree, and the simulation checkout at
`63de441` retained its local edits.
Both input YAML checksums were unchanged. Julia 1.13.5 used registered
AMDGPU 2.13.1, PipeWire HIL 0.6.1, YAML 0.4.18 and StringEncodings 0.3.7.
The only change to the resolved package set was the AOS extension entry.
CUDA and CUDACore stayed unloaded.

### Cause and cache coverage

Julia's invalidation trace led from all three optical calls through
AMDGPU synchronization, eager GC and pool creation to
`AMDGPU.memory_pool_handle_type()`. Its declared return type inserts
a call to `convert(String, preference)` with an inferred argument type
of `Any`. Loading YAML brings in StringEncodings, which adds a conversion
from an encoding to a requested string type. That changes the applicable
methods. Loading YAML alone reproduced the invalidation. Loading HIL
afterwards required no further compilation of those calls.

The [AOS extension](../../../../ext/AdaptiveOpticsSimAMDGPUOpticsExt.jl)
caches the host calls for radius, focal length and distance steps with
AMDGPU, Proper and YAML loaded together. It infers the default wavefront
and context types for single-precision complex fields and double-precision
geometry. The cache build ran with Radeon devices hidden, emitted the
expected HIP no-device warning and added a 1.27 MiB native image.
AMDGPU's own preference reader can still be invalidated. The extension
restores the optical callers in the combined environment without
changing dependencies, import order, numerical operations or GC policy.

The [cache regression](optical_cache.jl) requests the public aperture, lens
and propagation signatures in fresh Julia processes. [Probe results](hil-cache.csv)
sum those three calls in each process. These times are separate from
the instrument measurements.

| Import order | Time (ms) | Host bytes | JIT bytes |
| --- | ---: | ---: | ---: |
| Proper and AMDGPU, then HIL | 1,627 → 0.14 | 121,383,840 → 17,088 | 523,094 → 0 |
| Proper and AMDGPU, then YAML | 1,662 → 0.12 | 121,383,232 → 17,088 | 523,158 → 0 |
| Application with HIL before AMDGPU | 1,378 → 0.16 | 105,181,296 → 17,088 | 417,067 → 0 |

### CPU and Radeon measurements

The [instrument measurements](hil-compilation.csv) use the same SPIDERS
and GPI2 graphs as above on a Ryzen 7 6800H with integrated Radeon 680M.
CPU runs used native Julia arrays and stream execution with AMDGPU
unloaded. HIP captured both SPIDERS nodes and all 12 GPI2 nodes.
Julia, BLAS and FFTW each used one thread with affinity to CPUs 6 and 8.
We reversed the order of the four fresh processes for the updated build.

| Graph | Backend | First build (s) | Compilation (s) | Median frame (ms) |
| --- | --- | ---: | ---: | ---: |
| SPIDERS | CPU | 10.55 → 8.69 | 9.09 → 7.50 | 223.82 → 203.82 |
| SPIDERS | Radeon | 34.35 → 28.44 | 30.80 → 25.26 | 33.35 → 35.56 |
| GPI2 | CPU | 17.36 → 19.46 | 15.09 → 17.23 | 460.59 → 415.58 |
| GPI2 | Radeon | 34.83 → 38.93 | 31.25 → 35.05 | 52.53 → 50.98 |

The build includes preparation and capture as applicable. It excludes
imports, device initialization, configuration and the first public step.
Each frame time is the median of 64 synchronous `step_graph!` calls
after 64 warmups. The input staging and validation reads are outside
the timed loop.

On the updated graphs the Radeon delivered 5.73× the single-threaded
CPU frame rate on SPIDERS and 8.15× on GPI2. The CPU finished the first
build and first frame sooner on both graphs, taking 13.01 versus 28.77 s
and 29.37 versus 39.24 s respectively.

Cumulative host allocations during the first Radeon builds fell by
67.1 and 97.5 MB. JIT memory fell by 5.6% and 5.8%. CPU instructions during
the Radeon builds fell by 2.9% and 3.7%. Device allocation totals
remained 99,348,152 and 458,438,336 bytes. The single pairs under
varying load showed no consistent reduction in build time. Timing
changes on the CPU and during warmed replay illustrate the variability.
The workload runs only when Julia builds the extension cache.

### Correctness and allocations

Reset restored the first frame on each backend. The Radeon fields and
images matched the original revision exactly. With identical atmospheric
phase screens, the largest relative errors against the saved CPU reference
were 1.34 × 10⁻⁶ for complex fields, 1.82 × 10⁻⁶ for images and 1.39 × 10⁻⁶
for flux. CPU results matched exactly except for the GPI2 photon-rate
image, which differed by 7.93 × 10⁻⁸ in relative norm and 2.15 × 10⁻⁸ in
total flux between fresh processes.

CPU replay used zero host bytes on SPIDERS and 24,624 per frame on
GPI2 in both revisions. The Radeon allocated zero device bytes and
individual timed replays allocated zero host bytes. Both original
64-frame series and the updated GPI2 series recorded 128 host bytes
each. The updated SPIDERS series recorded zero.

In a separate trace of 192 frames per graph we recorded the AMDGPU
eager GC statistics timestamp before and after each step. Each graph
allocated 128 host bytes on exactly one step, coincident with a
timestamp change. All other steps allocated zero bytes. Expiring the
timestamp reproduced 128 bytes three times per graph. The subsequent
step allocated zero each time. Julia's allocation profiler attributed
six allocations to the reserved and used memory queries in
`AMDGPU.maybe_collect`. Eager GC stayed enabled.

### Reproduction

Use the same SDK and resolved project as above from the AOS root.
After changing revisions, run `Pkg.resolve()` in a copy of the project
to refresh extension metadata. For each cache check use a fresh process
with the corresponding project and `--startup-file=no -t1`. Run
`optical_cache.jl` with `hil`, `yaml` and `application` in turn. Pass
`--measure` as the second argument for the original revision.

For the complete comparison copy `optical_cache.jl` and the local
`hil-compile-20261215` drivers `measure.jl`, `pairs.sh`, `summary.py`,
`cache.py`, `allocations.jl` and `reproduce.sh` to a fresh directory.
Set `RUN` to that directory and export `ENVIRONMENT` and
`PIPEWIREAO_PREFIX` for the corresponding checkout. Run
`bash "$RUN/reproduce.sh" before` on the original revision and
`bash "$RUN/reproduce.sh" after` on the update in the same directory.
The driver gates `perf stat` counters around the first system build.

## Multithreaded CPU and Radeon replay

On this Ryzen 7 6800H the fastest CPU settings differed by graph.
The fastest standard SPIDERS CPU run took 205.00 ms with 16 Julia
threads and 16 FFT workers. A single thread took 221.25 ms and used
zero host bytes per frame. GPI2 ran fastest with eight Julia threads
and eight FFT workers at 258.85 ms, down from 443.32 ms with one thread.
The Radeon 680M delivered 6.16× the fastest standard CPU frame rate on
SPIDERS and 5.09× on GPI2.

| Graph | Fastest standard CPU median / p95 (ms) | Radeon median / p95 (ms) |
| --- | ---: | ---: |
| SPIDERS | 205.00 / 216.80 | 33.28 / 34.98 |
| GPI2 | 258.85 / 281.36 | 50.82 / 51.96 |

The [standard frame measurements](threaded-replay.csv) use SPIDERS
`fitted-no-ghosts/llowfs` and GPI2 `optical-reference`. Each cell is
the median time in milliseconds per synchronous `step_graph!` call.
Each graph has a one-worker FFTW control and a run with as many
FFTW workers as Julia threads. FFTW.jl schedules those workers
on the Julia thread pool. BLAS and GC each use one thread.

| Julia threads | SPIDERS, one FFT worker | SPIDERS, matching | GPI2, one FFT worker | GPI2, matching |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 221.25 | 221.25 | 443.32 | 443.32 |
| 2 | 229.91 | 719.96 | 446.87 | 515.29 |
| 4 | 217.49 | 448.99 | 442.74 | 347.44 |
| 6 | 232.80 | 382.95 | 466.12 | 271.55 |
| 8 | 220.70 | 422.30 | 435.75 | 258.85 |
| 16 | 230.17 | 205.00 | 464.97 | 303.17 |

The fastest CPU runs allocated 277,120 host bytes per frame on SPIDERS
and 592,944 on GPI2. Keeping FFTW at one worker held those figures
at 0 and 24,624 bytes for every Julia pool size. Both Radeon graphs
reported zero host and device allocations across their timed blocks.
The periodic AMDGPU memory statistics refresh described above can
still allocate. No measured block reported compilation.

### FFT layout check

Proper's dense FFT plans keep the worker count selected during planning.
The 1,024² SPIDERS relay is eligible for the padded single-thread
`ComplexF32` FFT path. The 480² GPI2 relay uses dense plans. Changing
the FFT worker count therefore also changes the SPIDERS memory layout.

An [isolated FFT comparison](fft-layouts.csv) held the worker count
fixed. For a single 1,024² forward transform with four workers the
median fell from 21.03 ms to 5.84 ms with 24 extra rows of storage,
including both copies. The 480² transform went from 0.92 to 1.37 ms.
The [test](fft_layouts.jl) alternated dense and padded transforms
over 24 samples each after four warmups. It compared against a
ComplexF64 transform with relative field errors below 1.64 × 10⁻⁷.
The four-worker plans allocated 4,032 host bytes per transform in
both layouts. Julia's allocation profiler found FFTW.jl's
`spawnloop` on 60 of 68 allocation stacks at each grid size.

A separate [SPIDERS graph experiment](threaded-padding.csv) let
Proper select padded plans at the requested worker count. We used a
temporary copy of Proper at `f4020b5`, keeping its grid, precision,
planner and FFT decomposition checks. The production defaults are
unchanged. Results below are paired within a process.

| Julia and FFT threads | Dense median / p95 (ms) | Padded median / p95 (ms) | Host bytes/frame in either layout |
| ---: | ---: | ---: | ---: |
| 4 | 535.03 / 632.92 | 200.46 / 217.38 | 80,640 |
| 16 | 211.63 / 222.51 | 162.84 / 175.92 | 277,120 |

We ran dense first at four workers and padded first at sixteen.
The dense four-worker median varied between runs (448.99 and
535.03 ms). The comparison supports testing multithreaded padding
on eligible grids. It does not establish a portable speedup or
a reason to pad the 480² grid.

To reproduce this experiment in a disposable copy of Proper, change
the single-worker eligibility condition in `src/core/workspace.jl`
to also accept `get(ENV, "AOS_TRIAL_PADDING", "no") == "yes"`.
In the padded planner, pass `FFTW.get_num_threads()` to
`FFTW.set_num_threads` in place of the constant 1. Run the SPIDERS
portion of the replay below with the same worker count twice per
process, setting the environment switch before each graph build.
For each setting we confirmed the layout on a separate rebuild after
the first frame, when the CPU has bound its plans. All four runs
matched the one-thread reference exactly.

### Method and reproducibility

AOS `40cabdf0` and Proper `f4020b5` ran on their local `main` checkouts.
Only the unrelated untracked FFT pair results were present in AOS.
We used the preceding RTC worktree, instrument inputs and resolved
project with Julia 1.13.5, FFTW.jl 1.10.0 and AMDGPU 2.13.1. The
[benchmark](threaded_replay.jl) loads AMDGPU only for the Radeon run.
Neither CUDA nor CUDACore loaded. HIP captured both SPIDERS
nodes and all 12 GPI2 nodes.

The process order was one and four Julia threads, Radeon, then
eight, two, six and sixteen threads. For the two FFT settings within
a process we reversed their order between SPIDERS and GPI2.
The eight physical cores each have two logical CPUs. The 16-thread
run used both hardware threads on each core. We ran one benchmark
process at a time. The six-core test omitted cores 0 and 1, since
one-second samples of `/proc/stat` showed sustained competing load
on logical CPU 2 (core 1).
These were single process runs on a shared host. Differences of a
few percent are too small to rank the one-worker SPIDERS results.

Each graph was rebuilt after selecting the FFT thread count. We
excluded preparation, first step, warmup, reset, input staging and
validation reads. After one warmup block we measured four blocks
of 16 frames, starting each from reset with the same saved phase
screens. Every call waits for completion before the next starts.
The CSV reports the median across 64 frames, each block median,
the 61st ordered sample as p95, the maximum and the ratio of process
CPU time to elapsed time. Host and device bytes are totals across
all 64 frames. Only one frame was in progress at a time.

We compared the complex relay field, intensity images and GPI2 photon
rates at frames 1 and 16 against one CPU thread with identical phase
screens. The maximum relative errors for field, image and total flux
were 0, 9.44 × 10⁻⁸ and 5.65 × 10⁻⁸ on CPU and 1.36 × 10⁻⁶, 1.86 × 10⁻⁶
and 1.44 × 10⁻⁶ on the Radeon. Each block reproduced the warmed
sixteenth frame exactly. Reset restored the first frame exactly.

Use the same offline instrument project, SDK and ROCm settings as
above. Run from the AOS root, with `HERE` pointing to this directory,
`ENVIRONMENT` to the project and `REF` to an empty scratch directory.
The first run saves the reference inputs and outputs.

```bash
export OPENBLAS_NUM_THREADS=1
run_replay() {
    local cpus=$1 threads=$2
    shift 2
    taskset -c "$cpus" julia --startup-file=no --project="$ENVIRONMENT" \
        --threads="$threads" --gcthreads=1 "$HERE/threaded_replay.jl" "$REF" "$@"
}
run_replay 6 1 cpu 1
run_replay 4,6,8,10 4 cpu 4 1
run_replay 6,8 1 amd 1
run_replay 0,2,4,6,8,10,12,14 8 cpu 1 8
run_replay 6,8 2 cpu 1 2
run_replay 4,6,8,10,12,14 6 cpu 6 1
run_replay 0-15 16 cpu 16 1
taskset -c 4,6,8,10 julia --startup-file=no --project="$ENVIRONMENT" \
    --threads=4 --gcthreads=1 "$HERE/fft_layouts.jl"
```

## Optical document conversion and graph construction

We measured changes to AOS `main` at `40cabdf0` and RTC
`codex/instrument-latency` at `5bb10c40` in its existing
`instrument-latency/pipewireao-rtc` worktree. Proper stayed at
`f4020b5`. The same two instrument definitions came from the simulation
checkout at `63de441` with its existing edits. The AOS checkout had
uncommitted CPU comparison results and the older FFT pair results.
The RTC checkout started clean. No generated files changed.

### Configuration

RTC's two optical preparation paths now make an independent mutable
document using the normalization pass of the RTC decoder. The optical
generator supplies string keys, vectors, strings, integers and finite
floating-point numbers. Serialization at the external JSON boundary
is unchanged. In AOS the provenance check compares decoded graph and
execution mappings directly. File generation and exported component
graphs retain their ordering. Validation still checks paths, hashes,
source sets and the full generated content against the authored inputs.

In a GPI2 configuration trace, the baseline generated 327 compilation
records that referenced `Base.ImmutableDict`. Two additional records
compiled a JSON writer. Neither group appeared in the updated configuration
trace. Total configuration records fell from 886 to 503 on GPI2 and
remained at 257 on SPIDERS.
The first conversion experiment called the normalizer directly. It
cut GPI2 configuration allocations from 1,426 MB to 924 MB but raised
SPIDERS from 477 MB to 536 MB. A separate function now limits type
inference across the boundary with the generated prescription.

### Graph build and capture

Julia 1.13.5's length-based `ntuple` collects temporary arrays for
lengths above ten. GPI2 has twelve nodes with different concrete types.
We map over tuples of entry indices and pair each node with its
execution context in topological order. RTC maps its mirror names and
descriptions from the same tuple of keys. The optical train computes
its runtime OPD input positions once per prescription, including after
a split at a shared relay. Port admission, input validation and sampling
reuse those positions. The captured frame callback is unchanged.

First-build host allocations include compilation. MB and kB are decimal.
The figures below compare the untraced `base` and `final` processes
per graph, with configuration and graph build measured separately.

| Graph | Configuration MB | Configuration JIT kB | Build MB | Build JIT kB |
| --- | ---: | ---: | ---: | ---: |
| SPIDERS | 477 → 480 | 1,195 → 1,190 | 3,405 → 3,470 | 4,674 → 4,524 |
| GPI2 | 1,426 → 874 | 3,393 → 2,294 | 3,834 → 3,892 | 6,446 → 6,270 |

GPI2 used 38.7% fewer host bytes and 32.4% less JIT memory during
configuration. SPIDERS configuration remained within 1% of baseline.
Graph builds produced 3.2% and 2.7% less JIT code, respectively, at
the cost of 1.9% and 1.5% more cumulative host allocations. Graph build
trace counts fell from 405 to 397 and 605 to 597. The subset involving
temporary collection fell from 5 to 3 and 11 to 3. A separate `limits`
trial restricted inference on the parser and exact node preparation
arguments in memory. It raised build allocations another 19 and 10 MB.
We omitted those additional restrictions.

The elapsed times below show baseline, updated and repeat runs in that
order. The first updated runs started at a one-minute load average of
32 and 27 on a host with 16 logical CPUs. The repeats started at 6 and
9, versus 5 for the baseline. The CPU activity samples during the first
updated runs include intervals with every logical CPU busy. These
measurements establish no consistent improvement in elapsed build time.

| Graph | Configuration (s) | Graph build (s) | Warmed frame median (ms) |
| --- | ---: | ---: | ---: |
| SPIDERS | 5.29 → 9.88 → 5.61 | 28.09 → 47.72 → 31.67 | 33.12 → 35.76 → 35.80 |
| GPI2 | 15.77 → 19.97 → 13.76 | 35.45 → 64.04 → 50.43 | 52.16 → 50.28 → 51.65 |

The baseline ran GPI2 first. The two updated comparisons ran SPIDERS
first. The repeat used the accompanying driver with unused counter
and prescription diagnostics removed. The CSV retains all runs.

### Method

The [measurements](configuration-graph.csv) use fresh processes on the
Radeon 680M with the HIL environment described above, Julia 1.13.5,
AMDGPU 2.13.1, one Julia thread, one BLAS thread and one FFT worker.
Package caches were built before timing. The [driver](configuration_graph.jl)
uses the same `declaration_for` and `build_system` as the earlier
[graph benchmark](graph.jl). Configuration includes YAML loading,
settings and graph resolution. Building the resolved model includes
admission, preparation, warmup and capture. Each stage records elapsed
time, Julia compilation time, process CPU time, host allocation bytes
and the change in Julia's JIT memory counter. Time spent importing,
initializing the device and running the first public frame is separate.

The `trace` rows use `--trace-compile=stderr --trace-compile-timing`
in separate processes. Counts include all precompile records between
the stage markers. The graph collection count selects `collect_to!`,
`collect_to_with_first!` and `grow_to!` for graph file entries, exact
node preparation, runtime OPD ports and RTC optical extension methods.
`traceconfig` precedes the graph changes and the separate RTC
normalizer function.

Every run captured both SPIDERS nodes or all 12 GPI2 nodes. The resolved
configuration, complex relay fields, intensity images and GPI2 photon
rates matched the serialized baseline exactly. Five resets, a new
graph from the same model and a reset after sustained replay reproduced
the first frame. Reconfiguring and rebuilding each reported zero
compilation. Graph build device allocations were unchanged at
99,348,152 and 458,438,336 bytes. After 64 warmups, each timed block
of 64 synchronous frames reported zero device bytes and either 0 or
128 host bytes, consistent with the periodic AMDGPU refresh discussed
above. CUDA and CUDACore stayed unloaded. Julia 1.10 LTS is outside
both projects' compatibility ranges.

All 5,490 checks passed on Julia 1.13.5. The AOS `algorithm-graphs`
selector passed 2,530 checks, including a 12-node document in reverse
dependency order with ten consumers. ZEMAX and component provenance
passed 491 checks, including nested edits with recomputed receipt
hashes. The host optical train and shared prefix tests passed 1,034.
On AMDGPU the graph capture, grouped and delayed publication checks
passed 104, the Proper capture and sampled OPD checks passed 1,016,
and RTC's `test/captured_optical_preparation.jl` passed 315 with
`PIPEWIREAORTC_TEST_BACKEND=amdgpu`. These are simulator tests.
They did not exercise live PipeWire hardware.

To repeat, set `HERE` to this directory at the updated revision,
`ENVIRONMENT` to the matching instrument project for each checkout and
`REF` to the same initially empty scratch directory. Run at the AOS
root with the SDK and ROCm environment above. Use `save` on the
baseline and `check` for subsequent runs.

```bash
compare_graph() {
    local mode=$1
    shift
    OPENBLAS_NUM_THREADS=1 taskset -c 6,8 julia --startup-file=no -t1 \
        --project="$ENVIRONMENT" "$HERE/configuration_graph.jl" "$REF" "$mode" "$@"
}
compare_graph check ../adaptive-optics-simulations/spiders/generated/fitted-no-ghosts/definition.yaml \
    llowfs llowfs intensity
compare_graph check ../adaptive-optics-simulations/gpi2/generated/simulation.yaml \
    optical-reference science_relay science_relay_intensity photon_rate
```

## First-build compilation and mask preparation

The [measurements](first-build.csv) compare local main at `f5f2ef6d` with
four cumulative changes in `27f6ddb7` on 16 December 2026. This checkout at
`~/workspaces/codex/AdaptiveOpticsSim.jl` started with one unrelated
untracked FFT benchmark directory. No simulation definitions were edited.

* `optical` precompiles host calls for entrance, propagation, fixed
  multipliers and intensity readout. The signatures depend on field and
  geometry types. They do not encode an entire prescription.
* `capture` limits inference on the heterogeneous node and owner tuples in
  capture setup. The pilot loaded these two methods in memory after imports.
  The later runs used the source changes. The frame callback still receives
  the concrete owners. Warmup and recording use that same callback.
* `nodes` adds host preparation signatures for a single moving layer, a
  modulated pyramid and an EMCCD with photon and readout noise. The workload
  constructs declarations without allocating device buffers or running kernels.
* `final` also converts mask data directly into private storage, scales
  optical path differences in that storage and shifts Fourier indices instead
  of two full complex planes. A single host buffer receives successive
  fixed multipliers during preparation. Each surface still needs a transfer
  for the host symmetry check.

Both pairs compare baseline → updated. In the first pair SPIDERS ran
before GPI2. The repeat ran the updated version first, then the registered
0.4.5 release with the same source and dependency trees as the baseline,
with GPI2 first. The repeat driver added three more blocks of 64 steps
after the existing reset check, followed by another reset and comparison.
The CSV labels this pair `base2` and `final2`. Compare within each pair
because the driver's compiled harness and host load varied.

| Graph and run | First build (s) | Compilation (s) | First build (MB) | Rebuild (MB) | Startup (s) | Warm frame (ms) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| SPIDERS 1 | 22.76 → 20.25 | 20.07 → 17.76 | 3305 → 2500 | 1073 → 610 | 31.35 → 32.63 | 32.67 → 32.76 |
| SPIDERS 2 | 24.38 → 22.01 | 21.39 → 19.50 | 3476 → 2667 | 1073 → 610 | 35.25 → 32.84 | 32.74 → 32.73 |
| GPI2 1 | 30.69 → 26.46 | 27.46 → 23.09 | 3727 → 2923 | 128 → 128 | 44.15 → 40.46 | 51.09 → 50.49 |
| GPI2 2 | 35.13 → 27.02 | 31.32 → 23.56 | 3898 → 3089 | 128 → 128 | 56.23 → 41.64 | 50.94 → 50.90 |

The most repeatable changes were allocation reductions. First builds
used about 0.80 GB fewer host bytes per graph. SPIDERS rebuilds saved
463 MB (43%). GPI2 rebuilds still allocated 128 MB. Reconfiguration and
rebuilding produced no additional compilation. The warm replay timings
show no clear speedup. Imports and declaration times varied enough to
reverse the SPIDERS startup comparison in the first pair. Two trials on a
shared machine cannot establish a fixed wall-time saving.

All runs captured 2/2 and 12/12 nodes, respectively. Each updated run compared
the resolved model, complex relay field, image and, for GPI2, photon
rate with the serialized reference. All matched exactly, including after
reset and rebuild. Device allocations during construction stayed at
99,348,152 and 458,438,336 bytes. All warmed blocks used zero device
bytes. Host allocations were 0 or 128 bytes per block. GPI2 showed the
same sequence of 128, 0, 0 and 128 bytes on both versions in the repeat.

### Measurement boundaries

Use the two `compare_graph` commands above with the same saved reference,
one fresh process per graph, Julia 1.13.5, AMDGPU 2.13.1, GPUToolbox 3.10.0,
Proper 0.4.7, PipeWireAORTC 0.9.1, AdaptiveOpticsSimPipeWireHIL 0.6.1 and
AdaptiveOpticsCalibration 0.18.1. The simulation checkout was at
`63de4419` with unrelated edits outside the two generated input trees.
The Radeon 680M used local ROCm. Julia, BLAS and FFTs used one thread each,
with CPUs 6 and 8 allowed. The resolver and runtime excluded CUDA and
CUDACore. Julia 1.10.14 LTS is outside the project's Julia 1.13 requirement.

The driver measures configuration separately. The system interval covers
preparation from the resolved model through warmup and device recording.
Julia's compilation counter includes downstream calls. It cannot isolate
the time spent in the HIP capture API. The startup column adds imports,
device initialization, configuration, system construction and first frame.
It excludes explicit GC between stages and verification readback.
Allocation counts measure cumulative bytes. Peak live memory was not measured.
`Profile.Allocs` sampled a separate SPIDERS rebuild after the timed blocks.
The large allocations identified mask resampling, host copies of the live
field, input conversion and the instrument artifact loader. The comparison
uses whole-stage counters. The samples only locate allocation sites.

### Remaining compiler work

Separate fresh processes ran the same driver with
`--trace-compile=stderr --trace-compile-timing` on the final source.
The table shows selected first-build records, including compilation of
the traversal of the concrete owner tuple in the capture callback. Each
record can include downstream compilation. The timings measure host
compilation and cannot isolate HIP recording or kernel execution.

| Graph | Build records | Optical operation | Preparing the node tuple | Capture callback traversal |
| --- | ---: | --- | ---: | ---: |
| SPIDERS | 376 | Prepared train field propagation, 3.29 s | 2.71 s | 1.12 s |
| GPI2 | 563 | Science relay preparation, 2.56 s | 0.82 s | 4.58 s |

The first configuration emitted 257 and 503 records, respectively.
Neither reconfiguration nor a second build produced a compiler record.
The two graphs captured all nodes, reproduced their first frames after
reset and rebuild, and matched the untraced intensity and photon-rate sums.

### Cost of precompilation

Rebuilding the AOS caches and importing the benchmark packages took 102.63 s
at baseline, 130.55 s after the first three changes and 125.58 s with all
four changes. The final difference was **22.95 s**. These single wall-clock
observations include Julia startup, invalidated dependent extensions and the
AMDGPU availability check. Dependencies were installed and cached. The two
AMDGPU extension shared libraries together grew from about 1.54 to 13.60 MB.
This cost applies to cache rebuilds. Ordinary imports in a fresh process
with a valid cache are included in each CSV row separately.

To repeat that comparison, use the same dependency depot and clean AOS
package images for each revision. Use the local PipeWire SDK and ROCm
settings above. The cache measurement ran this command before the driver.

```bash
time OPENBLAS_NUM_THREADS=1 taskset -c 6,8 julia --startup-file=no -t1 \
    --project="$ENVIRONMENT" -e '
    using AdaptiveOpticsSim, AdaptiveOpticsSimPipeWireHIL, PipeWireAORTC
    using Proper, AMDGPU, FITSIO
    @assert AMDGPU.functional()
    @assert !any(k -> k.name in ("CUDA", "CUDACore"), keys(Base.loaded_modules))'
```

### Correctness checks

The CPU `algorithm-graphs` selector passed 2,530 checks. Optical train,
runtime OPD, prepared train and shared-prefix tests passed 1,042 on the
CPU. The independent Fourier sum covers even and odd rectangular masks
with fractional centers. The tests also check that conversion preserves
the original OPD and that overwriting temporary host samples cannot change
a retained multiplier. On the Radeon, capture, grouped execution and delayed
publication passed 104 checks and Proper capture and OPD passed 1,016.
These tests use simulation inputs and do not exercise live hardware.

## Numerical checks

Relative L² gates were 5 × 10⁻⁴ for fields and images and 5 × 10⁻⁵ for
relative total flux. The table gives upper bounds on the observed maxima.
Classic and GPI2 shared CPU phase screens and checked frames 1, 6 and 12.
Their fields, rates and camera frames were byte-identical between the
Radeon paths. Copper used the native five-layer geometric atmosphere and
checked rate and flux at frames 1 and 6. SPIDERS used a flat DM and two
signed command pairs. CAL2 used a flat pupil and opposing 400 nm slopes.
The production candidates reproduced their first frames after reset.

| Graph | Field | Rate or image | Flux |
| --- | ---: | ---: | ---: |
| GPI2 Fresnel | 5.25e-7 | 3.15e-7 | 1.88e-7 |
| Copper default | — | 1.10e-7 | 5.85e-8 |
| Copper fast | — | 9.98e-8 | 1.68e-8 |
| Classic | 7.54e-7 | 4.45e-7 | 3.21e-7 |
| SPIDERS, both fitted branches | 4.96e-6 | 4.60e-6 | 2.24e-7 |
| SPIDERS low-order | 6.91e-7 | 7.21e-7 | 6.80e-7 |
| GPI2 science relay | — | 1.88e-6 | 1.46e-6 |
| CAL2, three branches | 2.05e-6 | 2.59e-6 | 2.59e-6 |

## Verification

All device candidates required every graph node to participate in HIP
capture. Comparisons used loaded graphs with device-side inputs and
outputs. CPU reference and validation reads were outside timing. No
device allocations occurred in the paired replay measurements. Host
totals were zero or six allocations totaling 96 bytes in a block.
The [earlier forced refresh test](../2026-12-15-radeon-optics/README.md)
reproduced that periodic cost with AMDGPU's eager collection alone.

| Local selector | Passed checks |
| --- | ---: |
| AOS `test/runtests.jl ka-cpu` | 1,342 |
| CPU analytic Fourier pixels and wavefront-sensor range | 72 |
| CPU `check_prepared_train` | 317 |
| Proper `test/test_prepared_propagation.jl` CPU | 1,648 |
| Proper `test/test_prepared_propagation.jl --amdgpu` | 1,647 |
| AMDGPU masked FFT, Fresnel, Fourier pixels and captured wavefront sensors | 255 |
| AOS `test/amdgpu_compiled_paths.jl` | 7,041 |
| AOS `test/amdgpu_proper_capture.jl` | 953 |
| Lazy phase comparisons, initial and extended | 45 + 30 |

Using the production defaults after the Proper change reproduced all 18
CAL2 field and image error measurements and every reset. As an indication
of run-to-run variability, four additional unpaired steps gave 948.91,
900.96 and 1391.83 ms medians, including one 1236.05 ms fringed outlier.
We use the paired runs above to estimate the effect of the change.
The default SPIDERS low-order and Copper fast graphs also passed parity
and reset checks. They used zero host and device bytes over 64 warmed
steps each. The 4096² CAL2 check recorded 96 host bytes in four steps.

The train regression overwrites both the original table and the reusable
phase workspace before executing the lazy factors on 17² and 18² grids.
This detects accidental aliasing and incorrect treatment of the Nyquist
coordinate. The sensor regression also resizes a packed FFT stack to a
grid with no padding and restores the original grid.

### Regression check after the CPU changes

The [CPU propagation work](../2026-12-15-cpu-propagation/README.md)
exposed a dispatch error in Proper. Its new CPU phase loops accepted
`StridedMatrix`. Julia includes dense arrays in that alias, and
`ROCArray` inherits from `DenseArray` through GPUArraysCore. With scalar
indexing disabled, the independent field batch and lazy phase tests
both failed during preparation. Proper `d63ddc2` also requires
`CPUBackend` for those two specializations.

The rerun with AOS `0c468642` passed 1,677 CPU and 1,647 AMDGPU checks
in Proper's prepared propagation selector. AOS passed all 953 AMDGPU
Proper capture checks and 7,041 compiled path checks.

## Reproduction

These comparisons used Julia 1.13.5, AMDGPU 2.13.1, KernelAbstractions
0.10.9, AdaptiveOpticsCalibration 0.18.1, PipeWireAORTC 0.9.0 and
AdaptiveOpticsSimPipeWireHIL 0.6.1. The Ryzen 7 6800H integrated Radeon
used system ROCm 7.2.1. Julia, BLAS and FFT provider thread counts were
one, scalar indexing was disabled on device and eager GC stayed on.
CUDA was excluded. Both local projects require Julia 1.13.

All inputs came from existing local `main` checkouts in
`~/workspaces/codex`. AdaptiveOpticsSim.jl began at `3ab5b3b1` with
the AMDGPU minimum, layered transfer, rocFFT normalization, compiled
propagation and prior benchmark work in progress. Proper.jl began at
`fcc216b` with AMDGPU compat edits. The application definitions came
from `adaptive-optics-simulations` at `63de441` with local changes and
were read without editing. The first CAL2 comparison used Proper 0.4.6
before the quadrant change. Subsequent integration used the local source.

The local run directory `amd-680m-20261215-memory` holds the resolved
Julia environment, preferences, experiment drivers and raw logs. Run from
the AOS checkout with `RUN` pointing to that directory and the local
PipeWireAO libraries configured. Each experiment uses a fresh process
so benchmark-only preparation methods are isolated.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export HSA_OVERRIDE_GFX_VERSION=10.3.0 ROCM_PATH=/opt/rocm
julia --startup-file=no --project="$RUN/env" "$RUN/cpu.jl" cpu
julia --startup-file=no --project="$RUN/env" "$RUN/cpu_review.jl"
julia --startup-file=no --project="$RUN/env" "$RUN/measure.jl" amd all run
julia --startup-file=no --project="$RUN/env" "$RUN/edge.jl" amd all
julia --startup-file=no --project="$RUN/env" "$RUN/relays.jl" amd all
julia --startup-file=no --project="$RUN/env" "$RUN/classic.jl" amd all run
julia --startup-file=no --project="$RUN/env" "$RUN/phase.jl"
julia --startup-file=no --project="$RUN/env" "$RUN/lazy.jl"
julia --startup-file=no --project="$RUN/env" "$RUN/lazy_extended.jl"
julia --startup-file=no --project="$RUN/env" "$RUN/cal.jl" amd all
julia --startup-file=no --project="$RUN/env" "$RUN/cal_final.jl" amd all reuse
```

The graph probes use the same dependencies. The follow-up used a fresh
environment at `radeon-graph-preparation-20261215/reduction/env` with both
local packages developed and resolved, including PrecompileTools for AOS
and Adapt for Proper. Set `RUN` to that environment's parent directory.
The train probe traces compilation in a separate process and excludes
the first pair from the comparison.

```sh
HERE=benchmarks/results/platform/2026-12-15-radeon-memory
APPS=../adaptive-optics-simulations
SPIDERS="$APPS/spiders/generated/fitted-no-ghosts/definition.yaml"
GPI2="$APPS/gpi2/generated/simulation.yaml"
julia --startup-file=no --project="$RUN/env" "$HERE/graph.jl" "$SPIDERS" llowfs intensity
julia --startup-file=no --project="$RUN/env" "$HERE/graph.jl" "$GPI2" optical-reference photon_rate
julia --startup-file=no --project="$RUN/env" --trace-compile="$RUN/compile.txt" \
    --trace-compile-timing "$HERE/train.jl" "$SPIDERS" llowfs llowfs
julia --startup-file=no --project="$RUN/env" "$HERE/axes.jl"
julia --startup-file=no --project="$RUN/env" "$HERE/rebuild.jl" "$SPIDERS" llowfs llowfs intensity
julia --startup-file=no --project="$RUN/env" "$HERE/rebuild.jl" "$GPI2" optical-reference science_relay science_relay_intensity photon_rate
```
