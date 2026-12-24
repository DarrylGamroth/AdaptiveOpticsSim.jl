# CPU Pyramid final inverse width

[Issue #502](https://github.com/DarrylGamroth/AdaptiveOpticsSim.jl/issues/502)
follows the [direct inverse experiment](../2026-12-24-pyramid-direct/README.md).
The masked axis and its return transpose stay unchanged. The final
inverse can use a narrower view of each worker's tile. This changes
the number of independent output blocks and the amount of data
transformed before detection. The experiment does not separate these
effects.

## Complete CPU steps

The [first process](miss.csv) ran the tuner. A [second process](hit.csv)
restored the same choices and FFTW wisdom in reverse model order.
All three stages selected eight workers. Each step was paired with the
original 64-column final inverse at that same worker count. Times below
are pooled milliseconds per changing-command simulation step. The p95
uses linear interpolation. Timing includes optics and detector readout
and excludes transport, feedback, preparation and comparison.

| Plant | Pairs | Width | Median 64 → tuned | Reduction | p95 64 → tuned | Faster pairs |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| STARLITE S711 | 120 | 32 | 89.127 → 86.960 | 2.43% | 95.793 → 91.532 | 90 |
| GPI2 | 240 | 16 | 16.962 → 16.540 | 2.49% | 18.192 → 17.708 | 178 |
| REVOLT Copper | 240 | 16 | 25.851 → 25.637 | 0.83% | 26.554 → 26.495 | 155 |

Both processes improved every median. Copper's small p95 difference
varied between processes. Its first p95 fell from 26.648 to 26.299 ms
and the second rose from 26.457 to 26.651 ms. The tuner limits p95 on
the synthetic input. It cannot guarantee a lower tail on a live system.

OPD, native intensity, binned photon rate and digitized pixels matched
exactly in every pair. Every timed step allocated zero Julia heap bytes.
The original helper array budget was unchanged. The selected extra plan
per participant borrows the existing tile. The memory limit excludes
FFTW internals and Julia tasks.

## What the tuner measured

The worker search ran first. A separate rotating search compared widths
64, 32 and 16 in that order in the table. Each width warmed once and
ran 21 times with the same probe. Any difference from the original
serial native intensity disqualifies the candidate.

| Plant | Probe medians (ms) | Probe p95 (ms) | Stage search (s) | Stage cache hit (s) |
| --- | --- | --- | ---: | ---: |
| STARLITE S711 | 80.978 / 79.550 / 80.285 | 95.456 / 82.160 / 83.732 | 10.750 | 0.872 |
| GPI2 | 15.475 / 15.490 / 15.107 | 17.621 / 17.239 / 17.390 | 1.964 | 0.144 |
| REVOLT Copper | 25.175 / 25.049 / 25.158 | 25.623 / 27.513 / 25.539 | 3.439 | 0.202 |

For Copper the fastest probe median lost on p95. The 16-column block
passed both checks. Stage preparation was measured separately after each
cached replay with FFTW wisdom available and the front end already
built. Search is one fresh preparation with an empty worker cache.
Hit is the median of three preparations using the original cache.
This includes construction of the selected helpers and optical validation.
The separate log of complete model build time also includes compilation.

## Reproduction

Linux x86-64 on rtc, Ryzen 9 9950X3D, Julia 1.13.5, FFTW.jl 1.10.0,
eight default Julia threads, one BLAS thread and one native FFTW thread
per worker. The AOS checkout is based on b7884f60, with Proper 0.4.11
and HIL 0.6.3. Use the [simulations environment](https://github.com/DarrylGamroth/adaptive-optics-simulations/tree/6a2560acb7cb6fc0ef07cd424a19a96c4140e4e3/benchmarks/cpu-pipelines)
with this AOS checkout developed in a copy of the GPI2 project.
From the simulations root, set `results` to this directory and use
an empty `cache` for the first run. Each case warms both models for 16
steps and alternates execution order. The driver checks the cache status,
optical outputs and allocations. The selected width may vary with host,
load and FFTW planning history.

```bash
export CUDA_VISIBLE_DEVICES='' HIP_VISIBLE_DEVICES='' ROCR_VISIBLE_DEVICES=''
export OPENBLAS_MAIN_FREE=1 OPENBLAS_NUM_THREADS=1 JULIA_KA_CPU_THREADS=1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
taskset -c 8-15 julia -t 8,0 --startup-file=no --project="$project" \
  "$results/paired.jl" miss.csv "$cache" miss starlite gpi2 copper
MEASURE_SETUP=1 taskset -c 8-15 julia -t 8,0 --startup-file=no --project="$project" \
  "$results/paired.jl" hit.csv "$cache" hit copper gpi2 starlite
```
