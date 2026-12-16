# cuRANDDx and portable random sampling on the RTX 3080

Keep the optimized SplitMix64 conversion as the next detector candidate. It preserves the tested seeded samples. Replacing SplitMix64 with Philox changes them. cuRANDDx is useful as an independent check of the portable Philox implementation.

## Warmed CUDA graph replay

Median elapsed µs per completed 352 × 352 Float32 fill. The first run uses the default group sizes of 256 for KernelAbstractions and 128 for MathDx.

| Draw | Current SplitMix64 | Scaled SplitMix64 | Packed SplitMix64 | Julia Philox | cuRANDDx |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uniform | 10.46 | 9.93 | 9.70 | 9.88 | 9.27 |
| Normal | 12.52 | — | 10.87 | 11.08 | 10.80 |
| Photons λ = 1.75 | 20.34 | 16.39 | — | 17.50 | 17.20 |
| Photons λ = 25 | 64.90 | 41.79 | — | 59.01 | 57.99 |
| Photons λ = 80 | 12.45 | 12.43 | — | 12.29 | 12.83 |

Scaled SplitMix64 converts the same 53 bits using Float32 scaling. It leaves the high-rate normal approximation unchanged. Packed SplitMix64 and both Philox paths produce four samples per thread for uniform and normal fills. All use the same Julia transform in this table. NVIDIA's native four-normal transform took 10.83 µs. The packed layouts change the SplitMix64 sequence.

For photons each thread owns a pixel. Both Philox implementations supply blocks of four raw words to the AOS sampler. The key is the seed, the subsequence is the resident draw number and the offset encodes pixel, distribution and sub-block. No random array is staged between generation and sampling. The benchmark measures MathDx's per-block device API. A persistent state implementation would be a separate experiment.

## Controls and limits

A second process used 128 threads for every captured sampling kernel. At 352 × 352 and λ = 25, scaled SplitMix64 took 42.82 µs, Julia Philox 60.50 µs and cuRANDDx 61.22 µs. At 128 × 128 these medians were 17.44, 18.10 and 18.11 µs respectively. The two Philox implementations switched order between runs on the larger grid. Absolute times moved even for unchanged MathDx launches on this shared host. Compare within each run.

- [Default timings](data/timing.csv) and [matched timings](matched/timing.csv) include p95, maximum and allocation counts. Each sample includes a graph launch, device draw advancement, sampling and a blocking wait. After warmup, five rotating rounds of 21 samples gave 105 observations per case. See [raw samples](data/raw.csv) and [matched samples](matched/raw.csv). All 88 measurements across both runs recorded zero Julia host bytes and zero CUDA.jl device allocations over 64 additional warmed replays each.
- [Statistical checks](data/statistics.csv) were identical in the [matched run](matched/statistics.csv). Two seeds, each with 262,147 outputs, exercised a partial block. The raw-word paths produced equal Float32 outputs for both successive frames across all five operations. Scaled SplitMix64 matched the current sampler wherever tested. Reset reproduced both frames and direct launches matched captured replay. The matched run also checked raw Philox words against Random123 at zero, a mixed-bit pattern and the maximum counter.
- The largest absolute mean and variance z-scores were 2.20 and 1.54. Absolute correlations at lags 1 and 4, between frames and between adjacent seeds stayed below 0.0042. The uniform histogram, Gaussian tail and low-rate photon point probabilities passed the [portable benchmark checks](../2026-12-16-portable-rng/statistics.jl). These are distribution checks on finite samples. No full instrument replay or cold compilation timing was included.

## Reproduction

Run this historical comparison against AOS `5280f3da` so the production baseline still uses Float64 scaling. The [detector follow-up](../2026-12-16-splitmix-detector/README.md) promotes the scaled conversion to production.

AOS main at `5280f3da` in the existing AdaptiveOpticsSim.jl checkout, with the FFT pairs and portable RNG benchmark directories already untracked. The [portable harness](../2026-12-16-portable-rng/run.jl) shares its sampler, statistics and replay checks with this benchmark. The only edits are in benchmark directories. Place MathDx.jl main at `0ac78d7d` alongside AdaptiveOpticsSim.jl. Tested with Julia 1.13.5, CUDA.jl 6.6.0, MathDx.jl 0.1.1, KernelAbstractions 0.10.9 and Random123 1.7.1 on a GeForce RTX 3080. The measured environment used absolute paths to these same local packages.

From this directory run the two processes serially.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_LOAD_PATH="@:@stdlib"
julia --startup-file=no --project=. -e 'using Pkg; Pkg.instantiate()'
mkdir -p rerun/data rerun/matched
taskset -c 6,8 julia --startup-file=no --compiled-modules=existing --project=. run.jl cuda rerun/data
taskset -c 6,8 julia --startup-file=no --compiled-modules=existing --project=. run.jl cuda rerun/matched matched
```
