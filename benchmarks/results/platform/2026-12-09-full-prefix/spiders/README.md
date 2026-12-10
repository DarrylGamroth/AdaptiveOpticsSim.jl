# SPIDERS full prepared prefix

The A/B starts from AdaptiveOpticsSim `b226f46a6dddd01939ae729afe5a519da7fa81d1` and uses the monochromatic 1024 × 1024 SPIDERS model at simulations revision `321af0da7231597ce1a279a67e7607f76213a5e4`. The baseline uses the ordinary scalar optical train at the coordinated fork. The candidate benchmark patch dispatches the complete 20-step coordinated prefix through the existing prepared train executor. CUDA uses the execution already admitted by the production device policy. AMDGPU explicitly prepares that prefix cold with the builder’s default 128 MiB retained cache budget. The patch limits the change to the coordinated prefix. [Experiment patch](prepared-prefix.patch)

Each unprofiled run launches a fresh Julia process. After four correctness samples, the driver discards 128 matched frames and measures complete submissions with one frame in flight, through both camera callbacks. It then warms the allocation probes for eight frames before measuring Julia host and backend device allocations on 32 separate frames. Timing uses the final matched pupil and DM data, alternating the active SCC phase every frame. The replay checks coordinated graph admission and graph sequence after each measured submission. It also checks that the prefix uses the prepared execution, binds its live FFT storage, covers the full prescription, keeps the runtime DM at step 9, and retains capture for all four coordinated nodes and the camera response nodes. [Replay](replay.jl) · [Original SPIDERS reference and timing driver](../../2026-12-09-spiders-prefix-phase/replay.jl)

The correctness samples compare the complex field at the shared fork for three pupil and DM samples directly against an independent CPU train. A deliberate DM mismatch compares the two independent branch fields with CPU and checks that the previously computed shared field is untouched. The replay compares eleven optical outputs and eight noiseless detector outputs with independent CPU graphs, including a relative image error and flux sum for each output. Tolerances are 10⁻⁴ relative L2 and 2 × 10⁻⁵ relative energy or flux. [Instrument and CPU reference](../../2026-12-09-external-pupil-validation/simulation-replay.md)

The candidate lowers nine propagation instructions into 17 internal propagations, with ten fixed multipliers across two segments. The runtime DM phase separates the segments. The builder accounts for 60,993,704 retained cache bytes per prepared prefix on each GPU, about 58.17 MiB. Both variants capture the propagation and three pixel integration nodes. The CUDA independent paths remain prepared on both variants and the AMDGPU independent paths use the ordinary train. [Per-process capture and preparation checks](admission.csv)

## Results

| GPU | Timed frames per variant | Median before → after | Median change | p95 before → after | p99 before → after |
| --- | ---: | ---: | ---: | ---: | ---: |
| GeForce RTX 3080 | 1,200 | 4.641 → 4.058 ms | −12.56% | 4.671 → 4.120 ms | 4.700 → 4.205 ms |
| Radeon 680M | 256 | 75.970 → 72.003 ms | −5.22% | 80.914 → 76.593 ms | 83.174 → 80.009 ms |

The candidate ran first in the first pair and second in the next pair. The RTX median fell by 12.42% and 12.69% in the separate pairs. The Radeon median fell by 5.24% and 5.18%. The pooled table uses the sample median and nearest-rank p95 and p99. All 256 separate warmed allocation probes reported zero host and device allocations and zero bytes. [Pooled results](frame-summary.csv) · [Run order and per-process results](frame-blocks.csv) · [Allocation probes](frame-allocations.csv)

| Candidate product against CPU | CUDA relative L2 | CUDA relative energy or flux | AMDGPU relative L2 | AMDGPU relative energy or flux |
| --- | ---: | ---: | ---: | ---: |
| Shared complex field at the fork | 3.139 × 10⁻⁶ | 1.863 × 10⁻⁶ | 2.964 × 10⁻⁶ | 4.334 × 10⁻⁷ |
| Independent fallback fields | 1.432 × 10⁻⁵ | 2.630 × 10⁻⁶ | 1.432 × 10⁻⁵ | 5.846 × 10⁻⁷ |
| Optical images | 3.435 × 10⁻⁶ | 2.684 × 10⁻⁶ | 2.357 × 10⁻⁶ | 5.830 × 10⁻⁷ |
| Detector images | 3.369 × 10⁻⁶ | 2.637 × 10⁻⁶ | 2.364 × 10⁻⁶ | 6.262 × 10⁻⁷ |

On the RTX, the three candidate fork fields differ from the same-device baseline by at most 3.607 × 10⁻⁷ relative L2 and 2.511 × 10⁻⁸ relative energy. Both RTX fallback fields and all five Radeon fields are byte-identical across the first pair. [Per-sample CPU field comparisons](field-comparisons.csv) · [A/B complex field comparisons](field-deltas.csv) · [CPU optical and detector comparisons](image-comparisons.csv)

## Platform

Runs used the AMD Ryzen 7 6800H host on Debian 13.7 with Linux 6.12.117, Julia 1.13.4, PipeWireAORTC 0.7.44, and Proper 0.4.4. The runner fixes one Julia, BLAS, and FFT provider thread. CUDA ran on a GeForce RTX 3080 with driver 620.70.06, CUDA.jl 6.6.0, and KernelAbstractions 0.10.9 on logical CPU 4. AMDGPU ran on the integrated Radeon 680M with ROCm 7.2.1, AMDGPU.jl 2.9.2, and KernelAbstractions 0.10.1 on logical CPU 6. The governors reported `powersave` on both cores. The local archive holds each process’s raw timings, checks, output fields for the first pair, run order, and environment locks at `../archives/aos-full-prefix-20261209/spiders/`.

## Reproduction

Use the existing SPIDERS wait-study environment locks and the same local Proper CUDA source at `751164245c157f74d0d8170c16d549e05acc62d4`. The instrument compiler remains on `JULIA_LOAD_PATH` with its AOS lock aligned to the primary project. The absolute paths used in the runs appear in the archive logs. Match the CPU affinity, package versions, and ROCm override in the runner for platform comparisons.

```bash
study=$(realpath benchmarks/results/platform/2026-12-09-full-prefix/spiders)
mkdir -p ../archives/aos-full-prefix-replay/spiders
archive=$(realpath ../archives/aos-full-prefix-replay/spiders)
wait_archive=$(realpath ../archives/aos-spiders-waits-20261209)
baseline="$archive/baseline"
git worktree add --detach "$baseline" b226f46a
git worktree add --detach "$archive/candidate" b226f46a
git -C "$archive/candidate" apply "$study/prepared-prefix.patch"
git -C ../adaptive-optics-simulations worktree add --detach "$archive/simulations" 321af0da
python3 "$study/prepare.py" "$wait_archive" "$archive" "$baseline"
AOS_SAVE_FIELDS=1 "$study/run.sh" "$archive" "$archive/candidate-instrument-env" cuda candidate cuda-first-candidate timing 600
AOS_SAVE_FIELDS=1 "$study/run.sh" "$archive" "$archive/baseline-instrument-env" cuda baseline cuda-first-baseline timing 600
```

Use `amdgpu` and 128 timed frames for the Radeon. Reverse the A/B order for a second pair with fresh process directory names. Saving fields on one pair per backend enables direct A/B complex field comparisons. Pass the successful process directories in launch order to `summarize.py`, with the output directory first.
