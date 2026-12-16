# SplitMix64 conversion in captured detector graphs

The Float32 conversion retains the high 53 bits and rounds them to Float32 before multiplying by 2⁻⁵³. Even the smallest nonzero scaled input is a normal Float32. Scaling is exact, so the rounding decision agrees with scaling an exact Float64 first. Clamping, draw addressing and the separate rare-event path are unchanged.

## Results

Median of four block medians in µs, baseline → optimized. Percentages are reductions in median completion time.

| Mean signal and other noise | GeForce RTX 3080 | Radeon 680M |
| --- | ---: | ---: |
| 1.75 | 22.49 → 18.56 (17%) | 116.82 → 81.61 (30%) |
| 25 | 59.51 → 39.27 (34%) | 454.81 → 228.11 (50%) |
| 80 | 13.56 → 12.91 (5%) | 71.54 → 60.59 (15%) |
| 7.5 plus dark and clock-induced charge | 46.21 → 34.93 (24%) | 297.99 → 162.64 (45%) |

Each backend matched its own baseline in all 32 sampled frame digests, draw counts and capture counts. Reset reproduced the first frame. All allocation measurements recorded zero Julia host bytes and zero device allocations. See [CUDA before](cuda-before.csv), [CUDA after](cuda-after.csv), [AMDGPU before](amdgpu-before.csv) and [AMDGPU after](amdgpu-after.csv).

The runs were sequential on a shared host. The Radeon had occasional long pauses in both runs, with maxima of 12.12 ms before and 67.50 ms after across these cases. The cause is undetermined. The results support lower typical latency. Worst-case latency and small differences need separate investigation.

The detector and atmosphere suites passed 3,103 CPU checks. The detector hardware target and the graph RNG, detector and atmosphere replay checks passed 347 CUDA and 341 AMDGPU checks, including the Float32 rounding regression. The first attempt to launch the Radeon baseline without a matching compiled cache failed to resolve AMDGPU.KernelState. Precompiling AMDGPU and loading it before AOS resolved the launch error.

## Method

The [driver](run.jl) reuses the [EMCCD graph fixture](../2026-12-09-detector-poisson/frames.jl) at 352 × 352, 10 ms, 75% quantum efficiency and unity gain. The input is a uniform photon rate chosen for the indicated mean signal per pixel after exposure and efficiency. The fourth workload also adds 0.5 dark electrons and 0.1 electrons of clock-induced charge per pixel on average. The high-rate case uses the existing rounded normal approximation.

Each process captures one detector node per graph and checks four distinct frames, draw advancement and reset. Each of four blocks measures 2,000 completed steps after 256 warmups. A separate 256-step replay measures Julia heap bytes and backend allocation counters. The first frame digest column records initial frames 1 through 4. The second records the last timed frame of each block. Array transfers for hashing are outside timing. Results cover detector acquisition and graph completion on resident inputs. Full instrument graphs and host-side random generation are outside this measurement.

## Reproduction

AOS main in AdaptiveOpticsSim.jl, baseline `5280f3da` versus the change in `src/core/random_services.jl`. The existing FFT pairs, portable RNG and cuRANDDx benchmark directories were untracked at the start. The baseline used a temporary archive of Project.toml, src and ext from that commit. The test projects under test/cuda and test/amdgpu were resolved in isolated directories with the AOS path set to the appropriate source tree. Julia 1.13.5, KernelAbstractions 0.10.9, CUDA.jl 6.6.0 and AMDGPU.jl 2.13.1 with local ROCm and a gfx1030 override. Precompile the GPU packages in their respective environments first.

Run from this directory with an environment path per revision and backend. Use a fresh process per run.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_LOAD_PATH="@:@stdlib"
taskset -c 6,8 julia --startup-file=no --compiled-modules=existing --project="$env" run.jl "$backend" "$output"
```
