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
  phase. Preparation checks the product against every stored coefficient.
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

The graph probes use the same environment. The last command traces
compilation in a separate process so tracing stays outside the graph
timings. The train comparison excludes the first pair in that process.

```sh
HERE=benchmarks/results/platform/2026-12-15-radeon-memory
APPS=../adaptive-optics-simulations
SPIDERS="$APPS/spiders/generated/fitted-no-ghosts/definition.yaml"
GPI2="$APPS/gpi2/generated/simulation.yaml"
julia --startup-file=no --project="$RUN/env" "$HERE/graph.jl" "$SPIDERS" llowfs intensity
julia --startup-file=no --project="$RUN/env" "$HERE/graph.jl" "$GPI2" optical-reference photon_rate
julia --startup-file=no --project="$RUN/env" --trace-compile="$RUN/compile.txt" \
    --trace-compile-timing "$HERE/train.jl" "$SPIDERS" llowfs llowfs
```
