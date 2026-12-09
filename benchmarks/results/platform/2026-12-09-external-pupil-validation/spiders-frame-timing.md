# SPIDERS frame timing

CUDA warmed frame p50 fell from 4.690 to 4.666 ms. Every pair improved p50 and p95. AMDGPU p50 was about 76 ms for both revisions in the standalone control. The paired AMDGPU run showed a much larger difference with both workers resident. [Per-block timing](spiders-frame-blocks.csv)

| Backend | Residency | Revision | Frames | p50 (ms) | p95 (ms) | p99 (ms) |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| CUDA | Paired | Baseline | 6,000 | 4.690 | 4.739 | 4.779 |
| CUDA | Paired | Candidate | 6,000 | 4.666 | 4.713 | 4.748 |
| AMDGPU | Paired | Baseline | 2,048 | 185.112 | 206.088 | 224.967 |
| AMDGPU | Paired | Candidate | 2,048 | 76.032 | 87.889 | 92.016 |
| AMDGPU | Standalone | Baseline | 256 | 75.963 | 80.787 | 84.081 |
| AMDGPU | Standalone | Candidate | 256 | 75.949 | 80.653 | 81.306 |

## Paired blocks

| Backend | Percentile | Median paired change | Pair range | Faster candidate pairs |
| --- | --- | ---: | ---: | ---: |
| CUDA | p50 | -0.52% | -0.80% to -0.24% | 10/10 |
| CUDA | p95 | -0.60% | -1.08% to -0.01% | 10/10 |
| CUDA | p99 | -0.44% | -2.10% to +0.23% | 9/10 |
| AMDGPU | p50 | -54.02% | -58.38% to -52.61% | 8/8 |
| AMDGPU | p95 | -60.60% | -61.73% to -53.45% | 8/8 |
| AMDGPU | p99 | -60.37% | -62.59% to -51.01% | 8/8 |

## AMDGPU residency and SCC phase

The paired AMDGPU run kept both processes resident, with one worker submitting GPU work at a time. The follow-up ran one fresh process per revision, candidate first, and let each process exit before starting the next. Both standalone blocks used the same pinned CPU, dependencies, application input, and two 64-frame warmup blocks as the first measured block in the paired run. The large paired difference and the baseline difference between SCC phases were absent in the standalone control. The cause of the timing difference between the paired and standalone runs remains unresolved.

| AMDGPU residency | Revision | Fringed p50 (ms) | Unfringed p50 (ms) |
| --- | --- | ---: | ---: |
| Paired | Baseline | 152.170 | 190.062 |
| Paired | Candidate | 76.032 | 76.031 |
| Standalone | Baseline | 75.964 | 75.957 |
| Standalone | Candidate | 75.952 | 75.945 |

## Method

The replay measures one synchronous public `step_external_pupil!` call with a held pupil and matching physical DM optical path differences on all three branches. Each sample advances model time by 10 ms and emits one LLOWFS frame and one SCC frame. The callback counts the frames. The two SCC phases alternate and occur equally often in every block. Each timed step must advance the coordinated graph exactly once. The input and the per-frame checks follow the application replay. [SPIDERS external-pupil replay](simulation-replay.md)

The four-frame numerical replay compares optical relative pixel flux and noiseless detector frames to independently stepped CPU graphs before warmup. It exercises a DM mismatch in frame 3. The timing blocks hold the pupil and matched DM inputs from frame 4 fixed. Graph preparation, independent CPU reference stepping, graph-selection checks, application transport, and profiler collection sit outside the measured interval. A new call starts when the prior call has returned. The measurement describes frame service time in this replay. The 10 ms timestamp increment represents the simulated exposure.

Each GPU uses one persistent Julia process per revision. The two processes take turns running one block at a time. Odd pairs run baseline first and even pairs run candidate first. The driver discards 64 warmup calls at process initialization and before every block. CUDA uses ten 600-frame blocks per revision and AMDGPU uses eight 256-frame blocks. The raw timing files contain integer nanoseconds in call order. Percentiles use the nearest-rank sample, and paired changes use the median of the per-pair percentage changes.

Julia 1.13.4 runs with one Julia thread, one BLAS thread, and one FFT provider thread. The Linux 6.12.117 host has an AMD Ryzen 7 6800H processor. The baseline is `7fdbb8796dfc7e95b15ec52c6b8e9ac68016aff7`. The candidate runtime diff against that revision has SHA-256 `f3fce481b2049e034385957f210a975e3b9ec8c329e239cfc37e03f7b152ea13`. Both revisions on each backend use the same dependency versions and CPU affinity, logical CPU 4 for CUDA and 6 for AMDGPU. CUDA uses an RTX 3080, driver 620.70.06, CUDA.jl 6.6.0, and Proper revision `751164245c157f74d0d8170c16d549e05acc62d4`. AMDGPU uses the Radeon 680M, ROCm 7.2.1, AMDGPU.jl 2.9.2, Proper 0.4.4, and `HSA_OVERRIDE_GFX_VERSION=10.3.0`. The host CPU frequency governor was `powersave` and GPU power policies were left at their existing settings. Empty clock intervals measured 20 ns at p50 and 30 ns at p95. The host had background processes and shared frequency management. Each block contains two to six observations above its p99 rank. The single-resident control gives one block per revision.

## Numerical agreement and native calls

On CPU, CUDA, and AMDGPU, all 19 candidate comparison records per backend matched the baseline records exactly. Each check compared an optical or detector product with an independently stepped CPU graph. The GPU replay also checked the callback’s original stream. Separate native captures counted 17 → 12 CUDA event synchronization calls and 36 → 12 HIP stream synchronization calls in each of four measured frames. [Four-frame native counts](spiders-sync-counts.csv) · [Synchronization call sites](spiders-waits.md)

## Reproduction

To run a single block, use the same projects as the numerical replay and pass `timing` followed by a positive even frame count. The driver verifies the numerical replay, runs 64 warmup frames, and writes raw elapsed nanoseconds and the replay results as TOML.

```bash
taskset -c 4 julia --startup-file=no --project="$cuda_project" \
  test/spiders_external_pupil.jl cuda "$simulations_checkout" timing 600 > cuda-frames.toml
```

The local archive `archives/aos-spiders-waits-20261209` retains the full timing vectors, paired runner, profiling commands, dependency snapshots, and native traces.
