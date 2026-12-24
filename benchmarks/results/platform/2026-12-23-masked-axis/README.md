# Masked Pyramid FFT on large CPU tiles

[Issue #497](https://github.com/DarrylGamroth/AdaptiveOpticsSim.jl/issues/497)
follows the [CPU pipeline replay](../2026-12-23-cpu-reprofile/README.md).
The STARLITE S711 profile on AOS 0.4.22 had 307 inclusive samples on
the masked second axis, including 96 in the output transpose, and 91 at
the final inverse call. Simultaneous Julia workers and native FFTW
frames make these counts unsuitable for estimating time fractions.

## Operator experiments

The input gather, FFT signs, sampled mask and inverse stay unchanged.
The transpose writes eight adjacent x frequencies per row. A sweep
over the number of rows before advancing x measured 14.15 ms for the
original eight and 13.74 ms for 48 at 2048². These are medians of
18 repeats of eight concurrent masked transforms. The inputs were
ComplexF32 with 512 active columns. Alternative tile widths, padded
strides, interleaving FFT lanes, non-temporal stores and separate FFT
destinations did not give a consistent improvement. The measurements
do not isolate a specific hardware cause.

In a pilot with 48 rows on all grids, the STARLITE median fell from
90.891 to 89.023 ms, but the p95 rose from 92.310 to 98.069 ms.
Copper and GPI2 medians rose by 0.17% and 0.67%. The selected strategy
uses 48 rows only for tiles of at least 1 MiB. Within the current tiled
CPU path this means a 2048 × 64 complex tile. The final strip covers
32 rows. Smaller tiles retain eight rows. The helper budget, FFT plans
and accumulation order are unchanged. Saved CPU worker choices are
invalidated.

## Paired optical replay

Linux x86-64 on rtc, Ryzen 9 9950X3D, Julia 1.13.5, CPUs 8–15, eight
Julia workers, native FFTW and BLAS each at one thread. Use the
[simulation harness](https://github.com/DarrylGamroth/adaptive-optics-simulations/tree/6a2560acb7cb6fc0ef07cd424a19a96c4140e4e3/benchmarks/cpu-pipelines)
with HIL 0.6.3 and the candidate AOS and Proper (848f09c) checkouts.
Generate wisdom using the [pipeline driver](../2026-12-23-cpu-pipelines/replay.jl)
on AOS 0.4.22. From the simulations root run [paired.jl](paired.jl)
with the same wisdom for both sides.

```sh
taskset -c 8-15 env CUDA_VISIBLE_DEVICES='' ROCR_VISIBLE_DEVICES='' \
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 julia -t 8,0 --startup-file=no \
  --project="$project" "$results/paired.jl" a.csv "$wisdom" starlite gpi2 copper
```

Repeat with `b.csv` and the reverse order. The benchmark selects the
0.4.22 loop or production code between fully joined exposures. It warms
two independent simulations for 12 steps each and alternates execution
order within each pair. Timing covers the changing-command optical
simulation through camera output, excluding compilation, preparation,
comparisons, transport and control.

Pooled [first](a.csv) and [reverse](b.csv) runs, with empirical p95.

| Plant | Pairs | Median ms before → after | p95 ms before → after | Faster pairs |
| --- | ---: | ---: | ---: | ---: |
| STARLITE S711 | 96 | 87.155 → 86.080 | 88.599 → 89.362 | 86 |
| REVOLT Copper | 160 | 25.960 → 25.837 | 27.995 → 27.069 | 95 |
| GPI2 production | 160 | 16.919 → 17.047 | 20.113 → 19.502 | 63 |

STARLITE median reductions were 1.36% and 1.62% in separate processes,
1.23% pooled. The median within-pair saving was 1.31 ms. The pooled
p95 worsened by 0.76 ms. This supports a throughput improvement on
this host, with no evidence of better tail latency. Copper moved less
than 1% in both runs. GPI2 moved in opposite directions (0.81% faster,
1.83% slower). Do not assume a speedup on smaller grids.

All 416 pairs matched exactly in native intensity, pupil OPD, photon
rate and camera pixels with zero Julia heap bytes per timed step.
The independent ComplexF64 transform test covers both aliased and
separate output on 512², 544² and 2048² with an asymmetric sampled
mask and poisoned padding. These checks cover numerical equivalence
of the optical simulation, without a controller or hardware.

## Combined fresh-process check

The [pipeline driver](../2026-12-23-cpu-pipelines/replay.jl) ran
`spiders starlite copper gpi2` on the [registered packages](reference.csv)
(AOS 0.4.22 and Proper 0.4.9) and again on [both changes](candidate.csv)
with `SKIP_PROFILE=1`. All 33 output hashes matched over 396 timed
steps per process with zero Julia heap bytes per step. The medians of
three window medians in ms were SPIDERS 28.034 → 24.437, STARLITE
85.964 → 84.235, Copper 27.064 → 26.033 and GPI2 17.123 → 16.675.
Host load and process differences also affect these times. Use the
paired comparisons above and in [Proper #20](https://github.com/DarrylGamroth/Proper.jl/pull/20)
to estimate individual effects.
