# FFT normalization and quadratic phase at the SPIDERS bay 4 focus

The experiment starts from the reviewed wait changes at `c382297e`. It changes one propagation in the 20-step shared prefix of the 1024 × 1024 monochromatic SPIDERS replay. Step 4, `bay4_focus`, ends exactly at the waist. Proper selects a spherical-to-waist transform followed by a zero-distance planar propagation. The experiment uses the existing raw-order prepared-train executor for that transform and restores the outgoing geometry from the ordinary solver. Independent propagation still supplies the mismatch case. [Prototype patch](shared-waist.patch) · [Instrument and CPU reference](../2026-12-09-external-pupil-validation/simulation-replay.md)

For this step the outgoing field is `(FFT_d(E) / N) × exp(iπ r² / (λ d))`. Here `d` is the signed propagation distance, `FFT_d` is the unnormalized forward or backward transform selected by its sign, and `r` is measured on the outgoing grid in raw FFT order. The same per-pixel write applies the real scale first and then the complex phase. The FFT, wavelength, sampling, DM inputs, and optical prescription are the same in both versions. For this grid Proper prepares a 513 × 513 ComplexF32 phase table, about 2 MiB of retained device storage per prepared step. Steady-state allocation counters exclude preparation.

The optical prescription stays readable because the prepared executor already expresses scaling followed by phase multiplication. The experiment adds a second place in AOS to recognize a waist transition, carry a prepared step, and restore the outgoing wavefront geometry. Extending this scheme across a train would also need to account for its phase tables alongside the existing preparation cache budget. The patch is kept with the benchmark while the production shared path uses the ordinary solver.

## Warmed frame time and allocations

Each frame is a matched SPIDERS submission through both camera callbacks. Two fresh processes per version discarded 128 frames each before measurement. The baseline ran first in the first pair and the prototype ran first in the second. The table pools equal-size runs within each GPU and uses nearest-rank percentiles. All runs used Julia 1.13.4 and simulations revision `321af0da`. [Per-process timing](frame-blocks.csv) · [Run order and pooled percentiles](frame-summary.csv)

| GPU | Timed frames per version | Median before → after | Median change | p95 before → after |
| --- | ---: | ---: | ---: | ---: |
| RTX 3080, CUDA.jl 6.6.0 | 1,200 | 4.655 → 4.639 ms | −0.34% | 4.694 → 4.678 ms |
| Radeon 680M, AMDGPU.jl 2.9.2 | 256 | 75.944 → 75.981 ms | +0.05% | 80.925 → 80.674 ms |

The two CUDA median reductions were 17.0 and 14.6 µs. CUDA p99 rose by 0.75% and 0.16% in the same runs. The Radeon medians rose by 35.8 and 48.6 µs, so the shorter elementwise operation gave no measurable full-frame speedup there. Both GPUs reported zero Julia host allocations and zero device allocations in every allocation probe, covering 64 separately measured warmed frames per version per GPU. [Allocation counts and bytes](frame-allocations.csv)

## Device trace

In each of four marked frames per GPU, one scaling kernel and the immediately following quadratic-phase kernel became one prepared propagation kernel. The ordered kernel names elsewhere in the frame matched the baseline. The times below cover just these elementwise kernels in the native traces, with the original pair summed for each frame. [Per-frame kernel records and durations](kernel-counts.csv)

| GPU | Kernel records per frame, before → after | Separate scale and phase | Fused write |
| --- | ---: | ---: | ---: |
| RTX 3080 | 212 → 211 | 52.160–52.545 µs | 31.232–31.520 µs |
| Radeon 680M | 286 → 285 | 588.78–624.09 µs | 367.17–389.25 µs |

## Numerical checks

The field comparison uses the complex samples directly, with no phase alignment. Three matched submissions compare the field at the optical fork to an independent CPU train stopped at the same plane. Sample 3 deliberately gives the branches different DM inputs. The replay checks both active branch outputs against CPU and verifies that independent execution leaves the previous shared field untouched. Each replay also checks eleven optical images, eight detector images, and their pixel sums. A quarter-turn phase perturbation and a previous-sample substitution test the sensitivity of the field comparison. [Application driver](replay.jl)

| Product | CUDA relative L2 error | CUDA relative energy or flux error | AMDGPU relative L2 error | AMDGPU relative energy or flux error |
| --- | ---: | ---: | ---: | ---: |
| Shared complex field at the fork | 3.141 × 10⁻⁶ | 1.846 × 10⁻⁶ | 2.964 × 10⁻⁶ | 4.334 × 10⁻⁷ |
| Independent fallback fields | 1.432 × 10⁻⁵ | 2.630 × 10⁻⁶ | 1.432 × 10⁻⁵ | 5.846 × 10⁻⁷ |
| Optical images | 3.443 × 10⁻⁶ | 2.659 × 10⁻⁶ | 2.357 × 10⁻⁶ | 5.830 × 10⁻⁷ |
| Detector images | 3.367 × 10⁻⁶ | 2.612 × 10⁻⁶ | 2.364 × 10⁻⁶ | 6.262 × 10⁻⁷ |

Each entry is the maximum for the fused replay against the CPU reference. Comparing against the unfused run on the same GPU, the maximum relative change in a CUDA fork field was 3.40 × 10⁻⁷. The Radeon fork fields and both GPUs' fallback fields matched their unfused samples byte for byte. [Per-field comparisons](field-comparisons.csv)

A separate CPU check exercises the prepared step itself on 15 × 15 and 16 × 16 fields, with positive and negative propagation distances and Float32 and Float64 components. All eight complex fields matched ordinary spherical-to-waist propagation exactly. The largest relative differences between input and output energy were 2.39 × 10⁻⁷ and 2.23 × 10⁻¹⁶, respectively. [Focused test](check_waist_field.jl)

## Reproduction

Use the same Julia, backend, and instrument compiler projects as the SPIDERS wait study. Run one GPU process at a time. Point the primary project at the baseline checkout, then at a second checkout of the same revision with the prototype patch applied. Run this driver from the checkout containing the report for both versions. [Environment and instrument setup](../2026-12-09-external-pupil-validation/simulation-replay.md#reproduce)

```bash
study=benchmarks/results/platform/2026-12-09-spiders-prefix-phase
git -C "$prototype_checkout" apply "$(realpath "$study/shared-waist.patch")"
export JULIA_NUM_THREADS=1 JULIA_LOAD_PATH="@:$instrument_project:@stdlib"
taskset -c 4 julia --startup-file=no --project="$cuda_project" \
  "$study/replay.jl" cuda "$simulations_checkout" timing 600 > cuda.toml
HSA_OVERRIDE_GFX_VERSION=10.3.0 LD_LIBRARY_PATH=/opt/rocm/lib \
  taskset -c 6 julia --startup-file=no --project="$amdgpu_project" \
  "$study/replay.jl" amdgpu "$simulations_checkout" timing 128 > amdgpu.toml
julia --startup-file=no --project="$prototype_cpu_project" "$study/check_waist_field.jl"
```

Set `AOS_RUN_DIRECTORY` to an existing directory to save the five raw ComplexF32 fields. Each timing process discards 128 warmed frames, times complete `step_external_pupil!` calls including both camera callbacks, and measures 32 further frames for host and device allocation after eight allocation-probe warmups. CPU reference steps, field readbacks, compilation, and graph preparation occur outside those windows.
