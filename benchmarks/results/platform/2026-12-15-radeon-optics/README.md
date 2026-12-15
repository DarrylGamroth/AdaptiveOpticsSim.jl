# Radeon 680M optical replay

## Decisions

- Fold the final inverse Fresnel scale into the contiguous rocFFT axis. Keep
  this plan out of the general unscaled plan cache. Native 2-D plans and
  other FFT users retain their existing normalization.
- Use the existing prepared Proper propagation groups on AMDGPU. Both
  camera modes prepared 24 groups across the available schedules. The
  CPU reference continued to execute ordinary propagation.
- For layered Float32 propagation on ROCArray, retain one ComplexF64 axis
  per nonzero drift. Each spectral sample uses ComplexF32(hᵢ hⱼ), with the
  same multiplication, rounding and passband as the dense coefficients.
  Coefficient storage per drift falls from 8N² to 16N bytes. Float64 fields
  and explicit dense propagation plans retain the dense transfer.
- Keep the original modulation batch. With all 24 points and their weights
  preserved, batches of 24, 12, 8, 6, 4 and 2 gave GPI2 median times of
  52.15, 52.74, 53.66, 54.54, 55.73 and 58.54 ms respectively.

## Final paired replay

The control uses the original dense transfer with a separate inverse scale
or ordinary Proper propagation. The final graph uses the production
methods. The profiler was paused during timing. Each variant ran eight
rotating blocks of eight steps.

| Graph | Control ms | Final ms | Dispatches before → after | Coefficient bytes before → after |
| --- | ---: | ---: | ---: | ---: |
| Classic 960² | 23.294 | 20.708 | 60 → 56 | 29,491,200 → 61,440 |
| Classic 2400² | 79.665 | 69.304 | 60 → 56 | 184,320,000 → 153,600 |
| GPI2 480² | 52.607 | 52.301 | 57 → 55 | 3,686,400 → 15,360 |
| SPIDERS fringed | 128.202 | 75.201 | 1382 → 662 | — |
| SPIDERS unfringed | 108.452 | 62.734 | 1382 → 662 | — |

The [rocprofv3 trace](trace.csv) covers four additional warmed steps per
variant. Each had one HIP graph launch and one stream synchronization.
Classic and GPI2 issued no HIP copy calls. Both SPIDERS variants retained
one asynchronous copy before completion. The [status path](../../../../ext/compiled_paths_node.jl)
returns six UInt32 input validation flags (24 bytes) to the host.
Copy counts use the HIP API trace because the separate memory copy
domain did not emit records for these calls.

AMDGPU recorded zero device allocations in every measured block. Host
observations were either zero or six allocations totaling 96 bytes over
64 steps. A separate experiment forced the AMDGPU 2.13.1 eager GC memory
refresh twice per graph by expiring its timestamp before five steps.
Each refresh cost 96 host bytes and each corresponding fresh interval
cost zero. Calling `AMDGPU.maybe_collect(; blocking=true)` without any
graph reproduced the 96 versus zero result. The runtime leaves the
upstream ten-second refresh policy unchanged.

## Isolated changes

Each row compares warmed, synchronized public graph steps in one process.
Use the [block medians](blocks.csv) to compare paired blocks. Absolute
times varied between runs on this shared host. Do not combine speedups
from different runs.

| Change | Replay | Control ms | Candidate ms |
| --- | --- | ---: | ---: |
| Final axis scaling | Classic 960² | 23.607 | 22.540 |
| Final axis scaling | Classic 2400² | 83.056 | 76.660 |
| Final axis scaling | GPI2 480² | 55.928 | 56.068 |
| Prepared propagation | SPIDERS fringed | 110.756 | 69.214 |
| Prepared propagation | SPIDERS unfringed | 112.525 | 67.993 |
| Separable transfer after scaling | Classic 960² | 19.950 | 18.790 |
| Separable transfer after scaling | Classic 2400² | 69.325 | 66.533 |
| Separable transfer after scaling | GPI2 480² | 53.418 | 53.539 |

Scaling and separable storage each improved Classic in every paired block.
The GPI2 timings for these changes were within the observed run variation.
The [timing data](timing.csv) also include a packed transpose control.
The storage reduction is exact. The available profiler exposed no hardware
counter metrics for gfx1035, so these results cannot establish DRAM
saturation.

## Numerical checks

Classic used the production graph with a 480-sample pupil, Fourier detector
sampling, 800 nm and padding factors 2 and 5. GPI2 used its Pyramid at
750 nm with layers at 0, 4500 and 10000 m and fractions 0.55, 0.20 and
0.25. The benchmark selected layered Fresnel propagation and supplied
the resulting amplitude to the sensor. It staged identical CPU-generated
screens with seed 1 before each run. Frames 1, 6 and 12 checked the
complex pupil A exp(2πi OPD / λ), the photon-rate image and the sums of
squared field magnitudes and image samples. The reset check compared the
first field, photon rate and seeded camera frame exactly within each backend.

SPIDERS used the fitted camera graph without ghosts, in both chopping
states. The input probes were flat and two live DM commands at actuators
100 and 200, with amplitudes (0.01, −0.02) and (−0.015, 0.03). Each
comparison covered the complex channel fields, image and total flux.
Reset reproduced the first camera products exactly. Timings cover a
camera or sensor graph step, excluding validation readback and the RTC.

The [largest errors relative to CPU](accuracy.csv) were below 5 × 10⁻⁶
for both field and image norms and 9 × 10⁻⁷ for total image flux. Gates
were 5 × 10⁻⁴ for norms and 5 × 10⁻⁵ for flux. Classic fields, rates and
seeded frames were byte-identical between control and final. GPI2
seeded frames were identical. Its maximum changes relative to control
were 3.62 × 10⁻⁷ in field norm, 1.62 × 10⁻⁷ in rate norm and
7.55 × 10⁻⁹ in total flux. The isolated scaling variant with dense
coefficients reproduced the final GPI2 outputs byte for byte.

## Checks on the updated stack

All 17 active package, test, benchmark and simulation environments resolved
AMDGPU 2.13.1 with the backend enabled. Temporary environments made
AMDGPU a direct dependency when it was optional. Julia accepted 2.13.1
and 2.14.0 and rejected 2.13.0 and 3.0.0. No application lockfile changed.

The focused tests passed on Julia 1.13.5. These projects require Julia
1.13 or newer, which excluded Julia 1.10 LTS from this run.

| Check | Passes |
| --- | ---: |
| CPU layered fields, graphs and optical trains | 610 |
| Radeon FFT, layered fields, graphs, optical trains and Pyramid | 721 |
| Radeon compiled paths, grouping, capture, input rejection and reset | 7032 |
| AOC gain sensing | 65 |
| Proper prepared propagation | 1623 |
| FilterGraphAlgorithms storage aliases and weighted SCC capture | 504 |
| RTC external optics, seeded exposures and reset | 306 |
| AMDGPU version, extension loading and CUDA isolation | 8 |

The first RTC process terminated with signal 15 before reporting results.
The same selector passed on retry. The early standalone FFT probe exposed
an invalid device access in the benchmark harness. It no longer reproduces
with the plan and device storage retained through replay. A regression now
forces garbage collection between graph capture and replay.

## Reproduction

Julia 1.13.5, AMDGPU 2.13.1, KernelAbstractions 0.10.9,
AcceleratedKernels 0.5.15, Proper 0.4.6, AOC 0.18.1,
PipeWireAORTC 0.9.0 and AdaptiveOpticsSimPipeWireHIL 0.6.1.
The Ryzen 7 6800H integrated GPU used system ROCm 7.2.1 with the local
`HSA_OVERRIDE_GFX_VERSION=10.3.0` override and scalar indexing disabled.
Julia, BLAS and FFT provider thread counts were one. Eager GC stayed on.

All sources started on local `main`. The AOS base was `3ab5b3b1` in
`~/workspaces/codex/AdaptiveOpticsSim.jl`. The instrument inputs came
from the sibling `adaptive-optics-simulations` checkout at `63de441`.
The package resolution checks also used AdaptiveOpticsCalibration
`e91eefd`, Proper `fcc216b`, JuliaFilterGraph `3da163c` and
pipewireao-rtc `fc15fc74`. Existing changes included a separate FFT
results directory, an untracked FilterGraphAlgorithms review, RTC
configuration and test edits, and staged and unstaged simulation work.
The comparison used the local instrument definitions without changing
their optical settings on disk.

The local run directory `amd-680m-20261215` contains the replay drivers,
resolved Julia environments, preferences, raw timing logs and profiler
output. From the AOS checkout, set `RUN` to that directory. With the
system ROCm and PipeWireAO libraries configured, the following commands
recreate the CPU inputs and paired runtime comparison.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export HSA_OVERRIDE_GFX_VERSION=10.3.0 ROCM_PATH=/opt/rocm
julia --startup-file=no -t1 --project="$RUN/instruments" "$RUN/replay.jl" cpu measure
julia --startup-file=no -t1 --project="$RUN/instruments" "$RUN/final.jl" amd measure run
```

Graph creation and capture precede timing. Each variant ran 12 warm-up
steps, one unrecorded timing block and two allocation warm-ups. The
measurement rotated the first variant between blocks. The table gives
the median across individual steps. Allocation counts cover a separate
64-step run of each variant. The benchmark drivers change preparation
only and keep the two executions in separate graphs.

For the trace, prefix the second Julia command with
`rocprofv3 --hip-trace --kernel-trace --memory-copy-trace --marker-trace --selected-regions --output-format csv rocpd --output-directory "$RUN/trace" --output-file device --`
and use `amd trace run` as the script arguments. The profiler used
`LD_LIBRARY_PATH=/opt/rocm/lib` to load the ROCTx library.
