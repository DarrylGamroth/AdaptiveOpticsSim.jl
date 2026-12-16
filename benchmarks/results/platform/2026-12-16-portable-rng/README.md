# Portable random sampling on CPU, CUDA and AMDGPU

**Keep the current host stream. Test the 53-bit conversion in the real GPU detector next.** The benchmark shows no consistent reason to add per-pixel hashing or change the default generator.

- In the main 352 × 352 run the native CPU stream took 7.91 ms for a photon mean of 25. The indexed SplitMix64 and Philox kernels in a serial CPU loop took 11.59 and 14.01 ms respectively. The native path uses different scalar sampling conventions.
- In the conversion run at the same rate the current CUDA sampler took 65.39 µs, Philox took 59.28 µs and the scaled SplitMix64 sampler took 42.15 µs. The corresponding Radeon medians were 443.45, 189.51 and 207.07 µs. Changing conversion alone recovered much of the apparent Philox advantage. Philox remained competitive on the Radeon. Neither the new stream nor an RNG speedup has been tested in a full instrument.
- For normal draws, both generators benefited from four outputs at once on the larger GPU grid. The packed versions use a different transform and stream layout. Differences on the smaller grid were often close to measurement variation.
- In the first Radeon run, one 21-frame block of the paired-word Philox control at 25 photons contained 11 frames over 1 ms, reaching 57.34 ms. Its overall p95 was 13.48 ms. The follow-up measured 505.05 µs p95. Both runs are retained. The cause of the stall is unknown.

## Stream policy

For a future Philox option, assign each stochastic owner a distinct persistent seed. If the application starts from one master seed, SplitMix64 can derive a key once from a stable, explicitly assigned stream identifier. Validate the identifier mapping for uniqueness. A hash of arbitrary tuples does not establish disjoint streams. Never seed from the physical block and thread tuple. Retuning workgroup sizes or tiling would then risk changing the simulated noise. Reserve the counter for logical sample addresses and keep draw advancement on the device.

Both hybrid experiments use the same Philox round count. No consistent timing or statistical benefit justified adding a per-pixel key mix. Hashing once is useful for organizing independent streams. Any adoption of a different generator, counter layout or word grouping needs an explicit reproducibility decision.


## Checks and results

All 178 main cases and 78 conversion cases passed. Across 26,880 recorded frames and separate 64-frame allocation checks, every allocation check reported zero warmed host bytes and zero GPU allocator calls or bytes. Both GPUs passed capture, advancing draw, exact reset and workgroup checks. The CPU passed direct replay and reset. The fixes in the preceding commit passed the CPU quality, atmosphere and detector suites (3,159 checks), Radeon sampling and ownership (223), captured replay (56), Radeon detector hardware (271) and CUDA regression tests (351). Some of these tests overlap.

The largest absolute standardized mean and variance errors were 2.20 and 2.23. The largest absolute measured correlation was 0.00510, below the 0.01172 threshold. Both criteria use the primary and follow-up runs. Uniform histograms, Gaussian tails and low-rate Poisson point masses all passed. These tests cannot establish quality across every stream or certify arbitrary parallel seed mappings.

Per backend, the scaled conversion agreed with all 1,048,588 uniforms and 2,097,176 counts checked at means 1.75 and 25. The high-word conversion changed 10,913 uniforms (1.04%) on each backend. The sampled counts happened to agree, which does not guarantee identical counts for other rates or seeds.

The [main measurements](data) and [conversion follow-up](conversion) contain separate wall-time summaries, raw timing blocks and statistical rows for each backend. The follow-up also contains the exact mismatch counts. A preliminary run with only scalar and hybrid candidates informed the choice of controls. Its raw timings are retained separately in [pilot](pilot). No samples were dropped from the reported runs.


## Generator and hybrid comparison

Entries are median / p95 in µs for a 352 × 352 fill. The indexed columns use the same addressable stream model on all three devices. Native CPU uses the sequential AOS generator. The two hybrid columns both generate Philox samples.

| Device | Operation | Native CPU | SplitMix64 | Philox | Hash once | Hash per pixel |
|---|---|---:|---:|---:|---:|---:|
| CPU | Uniform | 78.82 / 85.80 | 340.17 / 375.36 | 506.72 / 527.92 | 507.48 / 524.73 | 677.32 / 705.90 |
| CPU | Normal | 556.24 / 576.29 | 5,732.97 / 6,180.14 | 5,847.64 / 6,158.12 | 5,785.84 / 9,380.78 | 6,124.16 / 8,519.01 |
| CPU | λ = 1.75 | 4,052.74 / 4,560.34 | 4,762.26 / 11,077.37 | 5,631.17 / 8,989.75 | 5,587.00 / 6,501.18 | 6,565.93 / 7,479.76 |
| CPU | λ = 25 | 7,911.30 / 16,009.96 | 11,593.29 / 16,752.07 | 14,013.32 / 29,427.25 | 13,400.90 / 25,433.10 | 14,529.88 / 21,605.20 |
| CPU | λ = 80 | 1,550.83 / 1,589.18 | 5,591.34 / 5,737.95 | 6,111.67 / 6,308.53 | 6,107.05 / 6,340.15 | 6,659.81 / 6,886.47 |
| CUDA | Uniform | — | 10.77 / 12.77 | 12.19 / 13.44 | 11.47 / 13.19 | 12.30 / 13.94 |
| CUDA | Normal | — | 12.34 / 12.76 | 11.94 / 12.64 | 11.99 / 12.45 | 12.54 / 13.78 |
| CUDA | λ = 1.75 | — | 20.55 / 23.24 | 17.69 / 20.13 | 19.02 / 20.69 | 19.03 / 21.12 |
| CUDA | λ = 25 | — | 65.17 / 66.25 | 59.05 / 60.36 | 59.01 / 60.09 | 58.38 / 59.67 |
| CUDA | λ = 80 | — | 12.39 / 12.64 | 12.35 / 12.84 | 12.32 / 12.71 | 12.63 / 13.02 |
| AMDGPU | Uniform | — | 42.15 / 54.93 | 44.59 / 52.39 | 49.35 / 59.10 | 53.08 / 69.98 |
| AMDGPU | Normal | — | 61.49 / 71.79 | 60.96 / 72.25 | 63.26 / 84.64 | 76.68 / 84.31 |
| AMDGPU | λ = 1.75 | — | 105.52 / 145.97 | 54.74 / 62.35 | 54.10 / 58.92 | 67.47 / 76.99 |
| AMDGPU | λ = 25 | — | 453.30 / 631.02 | 220.28 / 299.06 | 235.67 / 287.71 | 205.97 / 292.02 |
| AMDGPU | λ = 80 | — | 69.49 / 119.80 | 61.34 / 116.63 | 63.94 / 103.77 | 71.42 / 119.34 |

## Four outputs per work item

| Device | Operation | SplitMix64 | Philox | Packed SplitMix64 | Packed Philox |
|---|---|---:|---:|---:|---:|
| CPU | Uniform | 340.17 / 375.36 | 506.72 / 527.92 | 344.24 / 362.03 | 449.46 / 506.61 |
| CPU | Normal | 5,732.97 / 6,180.14 | 5,847.64 / 6,158.12 | 2,133.67 / 2,211.30 | 2,502.82 / 2,657.12 |
| CUDA | Uniform | 10.77 / 12.77 | 12.19 / 13.44 | 11.30 / 12.54 | 11.40 / 12.74 |
| CUDA | Normal | 12.34 / 12.76 | 11.94 / 12.64 | 10.31 / 10.63 | 10.38 / 11.04 |
| AMDGPU | Uniform | 42.15 / 54.93 | 44.59 / 52.39 | 32.82 / 42.78 | 32.10 / 41.87 |
| AMDGPU | Normal | 61.49 / 71.79 | 60.96 / 72.25 | 45.72 / 52.52 | 43.46 / 49.56 |

## Photon conversion control

In this second run, scaled SplitMix64 keeps the upper 53 bits used by AOS and converts directly to Float32 before multiplication by 2⁻⁵³. The power of two changes the exponent exactly over this range. The 32-bit variant drops additional bits. Both use the existing endpoint clamp.

| Device | Operation | SplitMix64 | Scaled SplitMix64 | SplitMix64 high word | Philox | Philox paired words |
|---|---|---:|---:|---:|---:|---:|
| CPU | λ = 1.75 | 8,172.21 / 8,464.66 | 7,668.37 / 7,879.13 | 7,659.55 / 7,895.49 | 8,060.83 / 8,313.16 | 8,989.35 / 13,213.42 |
| CPU | λ = 25 | 11,515.86 / 23,479.73 | 7,973.31 / 16,008.58 | 7,974.77 / 15,786.63 | 12,874.77 / 28,503.44 | 24,323.16 / 48,131.79 |
| CUDA | λ = 1.75 | 20.62 / 22.13 | 16.48 / 17.35 | 16.54 / 17.85 | 17.59 / 18.34 | 20.74 / 21.85 |
| CUDA | λ = 25 | 65.39 / 66.45 | 42.15 / 44.16 | 42.28 / 44.03 | 59.28 / 61.30 | 65.86 / 68.44 |
| AMDGPU | λ = 1.75 | 98.86 / 114.24 | 61.55 / 78.64 | 59.62 / 67.39 | 54.05 / 63.21 | 107.83 / 113.68 |
| AMDGPU | λ = 25 | 443.45 / 480.50 | 207.07 / 232.13 | 184.94 / 208.28 | 189.51 / 203.02 | 467.76 / 505.05 |


## CPU scheduling check

The host was busy. In a supplemental Linux run, five rotating rounds of five 352 × 352 fills each measured both monotonic wall time and CPU time charged to the Julia thread. The table shows median thread time / median wall time in ms. Thread time excludes descheduling but still includes shared-resource and frequency effects. The [paired samples](data/thread-time.csv) are separate from the principal run.

| Operation | Native CPU | Indexed SplitMix64 | Philox | Hash once | Hash per pixel |
|---|---:|---:|---:|---:|---:|
| uniform | 0.070 / 0.071 | 0.281 / 0.282 | 0.415 / 0.416 | 0.432 / 0.433 | 0.627 / 0.627 |
| normal | 0.314 / 0.315 | 4.715 / 4.717 | 4.628 / 4.629 | 4.541 / 4.549 | 4.807 / 4.808 |
| λ = 1.75 | 3.296 / 3.297 | 4.162 / 4.163 | 4.219 / 4.220 | 4.262 / 4.263 | 4.912 / 4.913 |
| λ = 25.0 | 7.652 / 7.654 | 11.055 / 11.056 | 12.877 / 12.879 | 12.691 / 12.691 | 14.120 / 14.122 |
| λ = 80.0 | 0.761 / 0.762 | 4.523 / 4.523 | 4.678 / 4.679 | 4.667 / 4.668 | 5.095 / 5.096 |

## What was measured

This is a sampling benchmark on AOS `5280f3da`. It times one completed Float32 fill, with no application I/O, detector conversion, FFT or downstream consumer. It measures closed-loop service time. It cannot predict fixed-rate deadline misses or the speedup of a full simulation. No production RNG changed.

The question was whether sharing Philox4x32-10 output words across samples or successive photon arrivals reduces completed frame time while preserving the sampling law, deterministic replay and allocation budget. The controls separate key preparation, word conversion and grouping.

- `native` uses one retained host `runtime_rng` and scalar Julia draws or the AOS host photon sampler. This is the CPU baseline. `splitmix` uses the indexed AOS accelerator calculation, also run on the CPU for comparison.
- `philox` uses [Random123.jl](https://github.com/JuliaRandom/Random123.jl) and the supplied UInt64 seed as key. Its four-word counter encodes a logical pixel, a distribution tag plus sub-block, and a 64-bit frame draw number. The tag reserves eight high bits in the second word. A separate sub-block serves the bounded Poisson fallback. This experiment uses fewer than 2³² pixels. Repeated use of an address repeats its output.
- `stream_key` applies SplitMix64 to the owner seed once during preparation. It then uses the identical Philox specialization. Differences in replay timing between these two include ordinary timing variation and seed-dependent Poisson work. `pixel_key` instead hashes the seed XOR the zero-based logical pixel index once per pixel per frame. All retain the logical pixel in the counter. GPU launch geometry is absent from all three addresses.
- For ordinary Poisson inversion, `splitmix` uses the production 64-bit word conversion. `splitmix32` uses its high word with direct Float32 scaling. `philox` consumes four 32-bit uniforms per block. `philox64` pairs the words into two 64-bit inputs with the AOS conversion. The latter control changes both conversion and available samples per block. All use AOS's photon-count algorithm and a separate 64-bit tiny-rate path. At 80 the sampler uses the existing rounded normal approximation. Shorter conversions and alternate streams can change seeded frames.
- Scalar Philox uniform and normal generation use one block per logical pixel with AOS-style UInt64 conversion and cosine Box–Muller for normals. `packed_splitmix` and `packed_philox` instead produce four contiguous Float32 outputs per work item. Both share the same UInt32 conversion and use both sine and cosine for normals. Packing is a separate change to the mapping. Do not interchange these layouts within a replay.

## Validation and timing

The host checks two [Random123 known-answer vectors](https://github.com/DEShawResearch/random123/blob/main/tests/kat_vectors). Each GPU uniform result must agree bit for bit with portable CPU code. Within a backend, two captured replays must differ, reset must reproduce both exactly, and direct kernels with workgroups of 64 and 128 must agree with the corresponding captures at 256. CPU uses direct execution and reset. The captured GPU graph queues a device draw increment and the sampling kernel. Graph launch and blocking completion are timed together. Preparation, capture, reset, validation and host downloads are excluded.

Each statistical row uses 262,147 samples, deliberately leaving a partial workgroup. Both zero and 0xfedcba9876543210 are tested. The checks cover means and variances within six standard errors, uniform range and a 64-bin Pearson statistic below 140, Gaussian two-sided 3σ tails and the Poisson mass at floor(λ) within six standard errors. At 80 the reference variance includes 1/12 for rounding. The lag-one, lag-four, next-frame and adjacent-seed correlations must stay below 6/√n in magnitude. The last column is the Pearson statistic, tail or point-mass z-score, or NaN for the high-rate approximation. These are targeted tests, with no claim of comprehensive generator certification.

For each case the benchmark checks replay, resets, warms 12 frames, exercises the timer for 21 frames and probes allocation accounting for two frames. Five rounds of 21 timed frames rotate the starting candidate and include three untimed frames before each block. Raw rows preserve all 105 latencies per case in nanoseconds. Summary columns are median, p95 and maximum in microseconds. An additional 64 consecutive warmed calls must allocate zero Julia heap bytes and, on GPUs, zero calls and bytes in the backend allocation counters. This gate covers replay only. It does not measure device registers, compiler spills or driver-private memory.

## Reproduction

Run this historical comparison against AOS `5280f3da` so the production baseline still uses Float64 scaling. The [detector follow-up](../2026-12-16-splitmix-detector/README.md) promotes the scaled conversion to production.

Linux 6.12.117, Ryzen 7 6800H, 8 cores with SMT, amd-pstate-epp powersave, Radeon 680M (gfx1030 override) and GeForce RTX 3080. Julia 1.13.5, one Julia compute thread and one BLAS thread, affinity CPUs 6 and 8. KernelAbstractions 0.10.9, Random123 1.7.1, AMDGPU 2.13.1 with local ROCm and CUDA.jl 6.6.0. Backends ran serially on a shared host. Frequency, competing activity and scheduling were not isolated. Small differences can change sign.

The [benchmark project](Project.toml) lists both GPU packages. Measurements used separate local environments with the same source path and respective GPU package, retaining the host's local ROCm preference. One AMDGPU environment still listed AOS version 0.4.4 in its manifest metadata. Its path resolved to the same 0.4.5 checkout at the commit above. The CPU process loaded neither GPU package. On a machine with a local ROCm installation, configure the ROCm_Runtime local preference before loading AMDGPU.

From this directory after resolving the project, use an empty output directory and run each process serially.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_LOAD_PATH="@:@stdlib"
julia --startup-file=no --project=. -e 'using Pkg; Pkg.instantiate()'
mkdir -p rerun/data rerun/conversion
for backend in amdgpu cuda cpu
do
    taskset -c 6,8 julia --startup-file=no --compiled-modules=existing --project=. run.jl "$backend" rerun/data
done
for backend in cuda amdgpu cpu
do
    taskset -c 6,8 julia --startup-file=no --compiled-modules=existing --project=. run.jl "$backend" rerun/conversion conversion
done
taskset -c 6,8 julia --startup-file=no --compiled-modules=existing --project=. thread_time.jl cpu rerun/data
```
