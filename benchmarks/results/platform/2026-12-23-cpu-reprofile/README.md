# CPU pipeline replay after AOS 0.4.21

The [simulation harness](https://github.com/DarrylGamroth/adaptive-optics-simulations/tree/6a2560acb7cb6fc0ef07cd424a19a96c4140e4e3/benchmarks/cpu-pipelines)
ran on rtc (Ryzen 9 9950X3D, Linux x86-64, CPUs 8–15, Julia 1.13.5,
eight default threads, no interactive pool, one BLAS thread). Reference
packages were AdaptiveOpticsSim 0.4.21, Proper 0.4.9 and HIL 0.6.3.
The [profile driver](../2026-12-23-cpu-pipelines/replay.jl) produced
the FFTW wisdom. Follow the [export and environment instructions](../2026-12-23-cpu-pipelines/README.md)
with these versions. All timings exclude compilation and preparation.
The offline steps use changing commands without a live transport or RTC.

## External pupil intensity validation

For [#493](https://github.com/DarrylGamroth/AdaptiveOpticsSim.jl/issues/493)
the SPIDERS reference median across three 20-tick windows was 27.971 ms.
The profile contained 12 samples in host intensity validation over 420
step samples. Signed FFT propagation and phase products still dominated.

[Paired replay](intensity.jl) alternates execution order each pair. It
selects the original generic predicate or the dense reduction within one
process, with the same FFTW wisdom and eight native FFT threads. From the
simulations root use a project with this AOS revision and run

```sh
taskset -c 8-15 env CUDA_VISIBLE_DEVICES='' ROCR_VISIBLE_DEVICES='' \
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 julia -t 8,0 --startup-file=no \
  --project="$project" "$results/intensity.jl" scan.csv "$wisdom/spiders.wisdom" "$conf"
```

| Work | Pairs | Original median µs | Dense median µs | Faster pairs |
| --- | ---: | ---: | ---: | ---: |
| 512² Float32 valid image | 200 | 148.96 | 6.69 | 200 |
| 512² Float64 valid image | 200 | 77.14 | 14.81 | 200 |
| SPIDERS source tick | 120 | 28,161 | 27,415 | 112 |

The complete tick median fell 2.65%, with p95 moving from 30.253 to
28.605 ms. Both streams emitted identical SCC and LLOWFS images on
every tenth tick with the expected chop sequence. Both paths allocated
zero measured Julia heap bytes per timed call. Invalid dense images
now traverse the entire array. The validation boundary, response overflow
check and generic array predicate are unchanged.

## Partition the last Pyramid inverse by output column

For [#492](https://github.com/DarrylGamroth/AdaptiveOpticsSim.jl/issues/492)
the reference profiles showed work in both final detection and a separate
merge of real intensity images. For example, in the 16-step STARLITE
sample there were 1,518 hits at the tiled detection call and 572 at the
partitioned sum. These are inclusive samples across Julia tasks, so they
do not measure fractions of wall time.

The team now joins after the masked second axis. One worker owns each
output block, transforms it for every point with a private plan and tile,
and accumulates into that block in point order. This avoids writing and
rereading a real image per helper. A separate experiment storing the real
image in a consumed prefix of the complex plane saved capacity but slowed
all three cases by 1.5–5.2% in short paired trials. It was discarded.

The [paired driver](pyramid.jl) restores the original intensity images
and ordered reduction on the reference side only. Both graphs use the
same measured single-thread FFTW plans from wisdom, changing commands
and a 256 MiB helper limit. After 12 warmup steps per graph, the driver
alternates which graph runs first and compares native intensity, photon
rate, pupil OPD and detector pixels outside the timed region.

```sh
taskset -c 8-15 env CUDA_VISIBLE_DEVICES='' ROCR_VISIBLE_DEVICES='' \
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 julia -t 8,0 --startup-file=no \
  --project="$project" "$results/pyramid.jl" paired.csv "$wisdom" \
  gpi2 starlite copper starlite-six
```

| Plant | Pairs | Workers | Helper MiB | Median ms | p95 ms | Median reduction |
| --- | ---: | :---: | ---: | ---: | ---: | ---: |
| GPI2 production | 80 | 8 → 8 | 77.11 → 52.50 | 21.095 → 17.606 | 24.644 → 19.140 | 16.5% |
| STARLITE S711 | 32 | 6 → 8 | 245 → 231 | 117.848 → 91.183 | 120.156 → 94.092 | 22.6% |
| REVOLT Copper | 80 | 8 → 8 | 87.50 → 59.50 | 33.933 → 26.733 | 37.752 → 31.971 | 21.2% |
| STARLITE S711 fixed count | 32 | 6 → 6 | 245 → 165 | 117.957 → 101.292 | 121.199 → 103.776 | 14.1% |

All 224 pairs matched exactly, with zero measured Julia heap allocation
per timed step. The candidate was faster in 223 pairs. Helper storage
counts the extra optical arrays, excluding FFT handles, tasks and shared
storage. Joint tuning still reserves helper intensities for threaded FFT
candidates. The cache key changed so old choices will be measured again.

## Fresh-process verification

The [window statistics and product hashes](runs.csv) use 20 warmup
steps per plant and three timed windows of 48 GPI2, 16 STARLITE,
48 Copper or 20 SPIDERS steps. Each entry below is the median of
three window medians in milliseconds. Run the profile driver with
`spiders gpi2 copper starlite` on 0.4.21. The candidate used the
reverse order. The final run repeated the original order with
`SKIP_PROFILE=1` after the resize check was added. All three processes
read the same per-plant wisdom after initial planning.

| Plant | 0.4.21 | Candidate, reverse | Final, original order |
| --- | ---: | ---: | ---: |
| GPI2 | 20.147 | 17.603 | 17.257 |
| STARLITE | 120.322 | 89.988 | 91.594 |
| Copper | 32.802 | 27.036 | 26.987 |
| SPIDERS | 27.971 | 28.988 | 28.105 |

Both replays matched all 33 reference product hashes over 396 timed
steps each. All windows recorded zero Julia heap bytes per step. These
checks cover deterministic agreement with the previous simulator under
shared FFTW wisdom. They do not establish independent physical accuracy
or closed-loop stability.

The three Pyramid improvements held across processes. Copper had a
67.46 ms outlier in the final run, so the medians do not imply a bound
on jitter. The SPIDERS validation improvement in paired measurements was
smaller than the variation across processes. Treat its overall throughput
as unchanged. The reverse-order profile still showed 261 samples in
Proper propagation over 439 clocked step samples. The quadratic phase
product and the remaining signed FFT normalization merit separate timing.
For STARLITE the masked second axis is now the clearest remaining target.
