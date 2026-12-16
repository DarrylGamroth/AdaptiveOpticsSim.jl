# Isolated Radeon simulation replay

## Results

Keep the HIP defaults for an isolated worker. Consider a per-process cap
when multiple workers hold queues open. Neither setting here reached the
nine-queue slowdown in the earlier [controlled experiment](../2026-12-16-radeon-residency/README.md).
The default worker held five KFD compute queues throughout all timed blocks.
The capped worker held three. The HIP setting does not give the total
number of queues seen by KFD.

Each time is median / p95 in milliseconds. The change is in median time,
so a negative value means a faster capped run.

| Workload | Captured nodes | Default | Cap 2 | Change |
| --- | ---: | ---: | ---: | ---: |
| Classic | 5 | 6.11 / 6.50 | 6.51 / 6.85 | +6.6% |
| Copper | 5 | 74.51 / 77.67 | 81.85 / 83.56 | +9.9% |
| GPI2 | 12 | 50.91 / 52.23 | 54.51 / 55.94 | +7.1% |
| SPIDERS | 6 | 475.12 / 492.77 | 454.72 / 543.96 | −4.3% |
| CAL2 SCC fringed | 2 | 877.09 / 885.17 | 862.32 / 874.52 | −1.7% |
| CAL2 SCC unfringed | 2 | 879.02 / 889.77 | 867.03 / 874.59 | −1.4% |
| CAL2 low order | 2 | 1351.77 / 1364.61 | 1302.59 / 1349.64 | −3.6% |

Clock and residency varied. The Copper clock dropped from 2200 to
1666.5 MHz between passes. The [SPIDERS telemetry](longest.csv) shows
KFD eviction time increasing by 1092 ms in the capped block containing a
1438.03 ms exposure. GPU busy readings were near zero for most of the first
900 ms of that exposure. The default pass peaked at 520.04 ms. Keep the
outlier in the distribution. These observations limit how much of the
difference we can attribute to queue policy.

Across both passes, all capture, response and reset checks passed.
All 63 [product digests and absolute sums](parity.csv) matched exactly.
The sums give total flux for nonnegative intensity arrays. The 34 overlapping
GPI2 and SPIDERS digests also match the [previous isolated run](../2026-12-16-splitmix-graphs/isolated/amdgpu-after-checks.csv).
Across 504 timed steps or exposures there were zero device allocation
calls or bytes. Of 56 blocks, 47 had zero Julia heap bytes and nine had
128 bytes each, all coinciding with an AMDGPU memory-statistics refresh.
Eager GC stayed enabled.

## Scope

One Julia process at a time on the Radeon 680M. Each process prepares one
plant or branch, measures and checks it, then releases the graph and
reclaims pooled storage before preparing the next one. The first process
uses HIP defaults. The second starts with `GPU_MAX_HW_QUEUES=2`. Both run
the same AOS code, settings and workload order. No queue policy changes in
the package. See the [queue residency controls](../2026-12-16-radeon-residency/README.md)
for the effect of an idle second process.

- Classic and Copper use the configured REVOLT production graphs with
  480 pupil samples and the existing detector models. Copper uses 32
  modulation points. Classic uses configured detector sampling. The
  earlier [Fresnel and Fourier variants](../2026-12-15-radeon-memory/README.md)
  are different workloads.
- GPI2 uses the optical reference graph including the science relay.
  For each of these three plants a sample is one complete graph step.
  Compare rates, frames and pupil OPD for the first two steps and the
  last timed step. Include GPI2 science intensity and detector frames.
  Require changing rates and exact reproduction of the first pair after reset.
- SPIDERS uses fitted broadband propagation without ghosts. One exposure
  covers both cameras, five midpoint samples in 10 ms and the clocked CPU
  source. The SCC alternates fringed and unfringed. Validate command changes
  at 4 and 10 ms, camera order, exposure timestamps, mirror maps, pupils
  and frames with the existing clocked replay. Repeat after reset. The
  capture count covers the optical and detector graphs, including the
  alternative SCC branch. The clocked CPU source is outside that count.
- CAL2 uses the configured C-RED 2 Float32 optical branches. One sample is
  a single branch with camera pixel integration on a fixed tilted pupil.
  Check flat and 400 nm tilt-coefficient inputs with the same circular
  pupil, require a response to tilt and exact output after reset. The SCC
  grids are 3072² and the low-order grid is 4096². These are independent
  optical measurements. They exclude detector acquisition and transport.

There is no external RTC, hardware I/O or pacing sleep. Numerical checks
compare queue policies on the same backend and revision. They do not
replace independent validation against CPU or an optical reference.
All nodes in each measured device graph must report capture. AOS node
counts do not describe the number of native HIP kernel launches.

## Measurement

Calibration, compilation, warmup, validation readback, hashing and report
writing are outside timed steps. Warm two blocks, then measure four blocks
of individual completion times. Frame blocks have 16 steps, SPIDERS blocks
have six exposures and CAL2 blocks have three branch evaluations. [Raw
samples](blocks.csv) are nanoseconds. The [summary](summary.csv) uses pooled
medians, inclusive p95 and maxima. CAL2 has only twelve observations per
branch and SPIDERS has 24. Their upper percentiles describe this sample
only. One run per policy on a shared host cannot resolve small differences
or control for run order.

The Python driver samples KFD and Radeon sysfs counters every 50 ms in a
separate process. The reducer matches monotonic timestamps to each timed
block and verifies a single KFD client with stable compute queue counts.
Block clocks and temperatures are medians of the samples in that interval.
The summary clock is the median of the four block clocks. Short Classic
blocks have sparse samples. The GTT and VRAM columns report maximum sampled
device-wide usage. These counters describe memory residency. The eviction
delta is the change in the KFD client’s cumulative evicted time between
the first and last samples in a block. Each row of the longest-exposure
trace identifies the slowest exposure in its block. The trace covers the
whole block. No counter here measures DRAM bandwidth.
Julia heap bytes and AMDGPU device allocator calls and bytes are per block.
The refresh flag records a change in the AMDGPU memory statistics timestamp.

## Reproduction

AOS main at `cd92f049` in AdaptiveOpticsSim.jl, with an unrelated untracked
FFT-pairs directory. The adjacent adaptive-optics-simulations checkout was
at `63de4419` with local changes. The [input hashes](inputs.sha256) cover
the principal configuration and graph documents used here. These are
local measurements of those inputs.

Use a fresh [AMD-only Julia environment](../2026-12-16-splitmix-graphs/README.md)
under `$run/env`, pointing AOS to this checkout. Resolve afresh with FITSIO,
FFTW, FixedSizeArrays and SHA available. This run used Julia 1.13.5
(AOS requires 1.13, excluding the installed 1.10 LTS), AMDGPU 2.13.1,
local ROCm 7.2.1, KernelAbstractions 0.10.9, Proper 0.4.7,
AdaptiveOpticsCalibration 0.18.1, PipeWireAORTC 0.9.1 and
AdaptiveOpticsSimPipeWireHIL 0.6.1. Set `PIPEWIREAO_PREFIX` to the
PipeWireAO_jll 4.0.13+0 artifact. Warm package caches first.
The sysfs paths and CPU affinity are specific to this machine.
From the AOS root run

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_LOAD_PATH="@:@stdlib"
export HSA_OVERRIDE_GFX_VERSION=10.3.0 ROCM_PATH=/opt/rocm
here=benchmarks/results/platform/2026-12-16-radeon-queues
apps=$(realpath ../adaptive-optics-simulations)
(cd "$apps" && sha256sum -c -) < "$here/inputs.sha256"
python3 -B "$here/worker.py" "$run/env" "$apps" "$run" default
python3 -B "$here/worker.py" "$run/env" "$apps" "$run" capped
python3 -B "$here/reduce.py" "$run" "$run"
cmp "$run/parity.csv" "$here/parity.csv"
```

The AMDGPU selector in the shared clocked-exposure driver runs only HIP.
The worker clears any inherited queue limit for the default run.
Use a fresh output directory for each experiment.
