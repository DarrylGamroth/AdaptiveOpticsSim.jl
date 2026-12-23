# CPU optical pipeline profiles, 23 December 2026

[AOS #484](https://github.com/DarrylGamroth/AdaptiveOpticsSim.jl/issues/484)
and [Proper #15](https://github.com/DarrylGamroth/Proper.jl/issues/15)
follow the [offline plant replay](https://github.com/DarrylGamroth/adaptive-optics-simulations/tree/6a2560acb7cb6fc0ef07cd424a19a96c4140e4e3/benchmarks/cpu-pipelines).
The reference used AOS 0.4.19 (8a6a9a53) and Proper 0.4.8 (4334d8f).
The candidate used this AOS change and Proper c030002. The Pyramid cases
exercise the AOS reduction. SPIDERS exercises the Proper transform.

## Complete simulator steps

| Plant | Before ms | After ms | Before p95 ms | After p95 ms | Change in median |
| --- | ---: | ---: | ---: | ---: | ---: |
| GPI2 production | 23.945 | 23.485 | 24.663 | 25.586 | −1.9% |
| REVOLT Copper | 38.868 | 37.733 | 40.225 | 41.174 | −2.9% |
| STARLITE S711 | 129.950 | 130.130 | 130.948 | 131.079 | +0.1% |
| SPIDERS source tick | 29.325 | 27.651 | 30.862 | 28.969 | −5.7% |

Each entry is the median of six [window statistics](runs.csv) across
two fresh processes per revision. Each process ran 20 warmup steps
per model, then three consecutive windows of 48, 48, 16 or 20 steps
respectively. The four measured passes used reference forward, candidate
reverse, reference reverse and candidate forward instrument order.
These unpaced steps include changing commands and host camera products.
Preparation, compilation, control, transport and hashing are outside the
timer. SPIDERS completes both cameras every ten 1 ms model ticks and
alternates SCC states. No model runs at its physical cadence here.

All 33 product digests matched across all four passes. Each window hashes
each camera stream at exposure completion and, for the Pyramid sensors,
every photon rate and pupil OPD. The maximum warmed Julia heap allocation
was zero for every window. This excludes native library storage.
Identical replay is a regression check against the previous implementations.
It cannot establish agreement with independent optical models.

GPI2 and Copper have lower typical times and higher empirical p95s.
STARLITE has no clear full-step gain. On this shared host, occasional
stalls and frequency variation limit conclusions about small differences.
[Process counters](counters.csv) cover one additional window for each
model in the first two passes. Aggregate CPU cycles increased for the
Pyramid cases as more workers participated in the sums. Generic cache
events do not quantify DRAM traffic.

## Where time went

The baseline Julia profile sampled the caller inside the ordered merge
94, 140 and 150 times for GPI2, Copper and STARLITE respectively. Thread
samples overlap and FFTW can run outside Julia. Direct timers around the
merge measured roughly 3.2, 4.3 and 10.8 ms per step. A single serial pass
over seven planes had little effect on the full step. Changing transpose
block order and testing unrolled 2, 4 and 8 square blocks yielded no
consistent improvement across the three grids.

The retained implementation reuses the propagation workers to sum disjoint
pixel ranges after the entire batch completes. With 2, 4 and 8 workers, a
warmed isolated Float32 sum at 128² took 0.8, 1.6 and 2.8 µs on one caller
versus 6.4, 7.1 and 5.0 µs with a second wakeup. At 512² these were
13.0, 35.9 and 74.1 µs versus 10.8, 10.8 and 13.8 µs. The 1 MiB cutoff
counts active helper samples and conservatively avoids small reductions.
No extra optical arrays or workers are needed.

In a separate [instrumented replay](merge.csv) the same prepared team
alternated caller-only and partitioned sums in blocks ordered A B B A,
repeated four times. Each step timed just the reduction after the FFT
workers joined, including any second dispatch and wait. The median of
eight block medians changed from 3.15 to 2.45 ms for GPI2, 4.79 to
3.93 ms for Copper and 11.43 to 10.63 ms for STARLITE. The main remaining
cost is propagation of each tilt, especially the masked second axis and
final inverse FFT. This experiment measures the local contribution of
the sum. Use the separate complete replays above for overall throughput.

In SPIDERS, 160 caller samples landed on signed FFT normalization.
Direct timers measured about 4.3 ms over 28 normalizations per tick,
including 2.3 ms on the 15 transforms immediately followed by quadratic
phase. Proper now scales each field sample before phase multiplication in
one pass. The other 13 transforms retain their normalization pass.

## Reproduction

Run [replay.jl](replay.jl) from the linked simulations checkout with the
offline CPU SPIDERS export described there. Use the same dependency
environment on both passes, switching only AOS and Proper. Julia 1.13.5
on a Ryzen 9 9950X3D used CPUs 8–15, native FFTW, BLAS 1, HIL 0.6.2,
AOC 0.18.9 and PipeWireAORTC 0.10.1. Measured FFT plans share one wisdom
file per model between revisions. SPIDERS uses eight FFTW threads.
The other cases use one FFTW thread and at most eight modulation workers
within 256 MiB of additional arrays. This fits 8, 8 and 6 workers for
the 960², 1024² and 2048² grids with 24, 32 and 24 points.

~~~sh
export CUDA_VISIBLE_DEVICES='' ROCR_VISIBLE_DEVICES='' HIP_VISIBLE_DEVICES=''
export JULIA_NUM_THREADS=8,0 JULIA_KA_CPU_THREADS=1 OPENBLAS_MAIN_FREE=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
driver="$aos/benchmarks/results/platform/2026-12-23-cpu-pipelines/replay.jl"
conf="$work/export/simulation.conf"
taskset -c 8-15 julia --startup-file=no --project="$reference" "$driver" \
    "$work/before" "$work/wisdom" "$conf"
taskset -c 8-15 julia --startup-file=no --project="$candidate" "$driver" \
    "$work/after" "$work/wisdom" "$conf" spiders starlite copper gpi2
~~~

Use a fresh results directory for each invocation. Repeat with reversed
instrument orders and SKIP_PROFILE=1 for the second pair. Set PIPELINE_PERF
to a permitted perf executable for counters. Compare columns 1–4 and 9
of the sorted per-run CSVs. The driver requires zero warmed Julia bytes.
