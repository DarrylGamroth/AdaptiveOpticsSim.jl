# Captured EMCCD constant-rate Poisson stages

## Results

On both backends, each active constant-rate stage went from four native kernel nodes to two. The complete frame with dark current and clock-induced charge (CIC) went from 12 kernels to eight, while the zero-stage control stayed at four. All native nodes were kernels.

| Backend | Active constant-rate stages | Native kernels, baseline → optimized | Frame p50, µs | Frame p99, µs |
| --- | --- | ---: | ---: | ---: |
| CUDA | Neither | 4 → 4 | 34.845 → 37.721 | 39.925 → 42.190 |
| CUDA | Dark only | 8 → 6 | 52.478 → 53.260 | 54.633 → 58.810 |
| CUDA | CIC only | 8 → 6 | 51.437 → 51.647 | 53.451 → 56.466 |
| CUDA | Both | 12 → 8 | 69.320 → 67.867 | 73.147 → 74.029 |
| AMDGPU | Neither | 4 → 4 | 238.643 → 235.862 | 358.923 → 283.702 |
| AMDGPU | Dark only | 8 → 6 | 378.420 → 322.500 | 397.305 → 460.343 |
| AMDGPU | CIC only | 8 → 6 | 378.970 → 315.882 | 397.685 → 358.723 |
| AMDGPU | Both | 12 → 8 | 521.478 → 403.666 | 791.173 → 455.224 |

Times pool the 8,000 frame samples per row and revision. On AMDGPU, the both-stage median fell by 22.6%, with per-block medians spanning 520.466–534.648 µs at baseline and 403.101–415.083 µs after the change. The CUDA both-stage median decreased by 2.1% while the zero-stage median increased by 8.3%. CUDA zero-stage block medians spanned 34.524–38.943 µs at baseline and 37.119–39.043 µs after the change. The control shift motivated a paired CUDA run. The raw samples include all outliers.

The allocation probes alongside the timing runs measured zero Julia host bytes and no change in device memory use over 256 frames. Separate checks read the CUDA.jl and AMDGPU.jl cumulative allocator counters. Each backend and revision completed 64 probes of 256 frames with zero device allocation calls and zero device bytes. All CUDA host probes recorded zero bytes. On AMDGPU, 63 of 64 optimized host probes recorded zero bytes and one recorded 112 bytes. All 64 baseline probes recorded zero. [Allocation probes](allocation-probes.csv)

An AMDGPU allocation profile located the intermittent 112 bytes in the blocking stream wait. AMDGPU.jl 2.9.2 periodically queries the HIP memory pool from `maybe_collect` to refresh its estimate of memory pressure. Over 48,000 frames, the Julia heap counter recorded 224 bytes with both constant-rate stages disabled and 336 bytes with CIC enabled. The profile traced those allocations to the pool query. Device byte counts here cover the Julia GPU package allocators. [AOS blocking wait](../../../../ext/AdaptiveOpticsSimAMDGPUExt.jl)

Within each backend and case, all four successive frame hashes and draw counters matched exactly between revisions. The reset replay matched the original first frame and draw counter. The counter advances once for photon noise and once for each enabled constant-rate stage per frame.

The detector tests also ran Float32 and Float64 EMCCD and InGaAs frames against a separate RNG that sampled each active rate into its own image. They compared every pixel, the draw sequence and the next normal draw, then repeated after reset. The cases covered dark current, CIC and glow, including zero rates and both branches of the Poisson sampler. The detector hardware suites passed 269 checks on CUDA and 263 on AMDGPU. [Detector regression](../../../../test/runtests_gpu_target_common.jl)

The per-run TOMLs contain the native node types, allocation counters, and frame hashes. The corresponding compressed CSVs retain each latency sample and its block order. For the cumulative allocation checks, each configuration ran 256 warmup frames and one discarded probe followed by 16 calls to `replay_allocations(graph)` in the benchmark fixture.

## Paired CUDA timing

Baseline and optimized CUDA captures ran in the same process for the zero-stage control and the both-stage frame. The benchmark captured the optimized graphs first, restored the baseline photon kernel and constant-rate stage from Git in the benchmark process, then captured the baseline graphs through the same public entry point. Both sets of native node counts, consecutive frame hashes, draw counters, and reset replay matched their archived captures.

Each of four blocks starts both graphs from the same RNG seed and warms each with 256 completed frames. Each block has 100 pairs of 64-frame batches. The baseline and optimized batches in each pair start at the same draw sequence, and the first variant alternates by pair. The benchmark reports 25,600 samples per variant and case.

| Active constant-rate stages | Frame p50, µs | Frame p99, µs | Median paired difference, µs |
| --- | ---: | ---: | ---: |
| Neither | 34.905 → 34.936 | 39.544 → 39.595 | +0.040 |
| Both | 69.911 → 65.382 | 73.177 → 68.429 | −4.529 |

The paired control median changed by 0.09%, compared with 8.3% across separate processes. With both stages active, median frame time fell 6.5%. Median paired savings ranged from 4.528 to 4.539 µs across the four blocks and were 4.518 µs with baseline first and 4.548 µs with optimized first.

Use the CUDA reproduction command below from the optimized checkout with `cuda-paired.jl` in place of `frames.jl` and a separate output prefix. This run needs the baseline Git commit and the archived CUDA TOMLs alongside the script. [Paired benchmark](cuda-paired.jl) · [Raw timing pairs](cuda-paired.csv.gz) · [Capture validation](cuda-paired.toml)

## Workload

The benchmark runs one complete `CapturedGraphExecution` frame at a time through the public EMCCD acquisition graph node on a 352 × 352 `Float32` photon-rate input. The source varies deterministically from 900 to 1,100 photons per pixel per second. The 10 ms exposure uses quantum efficiency 0.75, unity multiplication gain, photon shot noise, and seed `0x1810`. Four configurations enable neither of the constant-rate stages, dark current only (50 electrons per pixel per second, yielding 0.5 per exposure), clock-induced charge (CIC) only (0.1 electrons per pixel per frame), or both. Each configuration keeps the rest of the detector pipeline the same. [Benchmark fixture](frames.jl)

An unprofiled host monotonic timer brackets one `step_graph_async!` plus `wait_graph_step!`, including device completion. Each process measures four blocks of 2,000 frames per configuration, rotating configuration order and warming each block with 256 completed frames plus one timing preflight. It excludes graph preparation, compilation, frame readback, and disk writes. The closed-loop sample has one frame in flight and measures completed frame service time. Julia host heap bytes are counted in a separate 256-frame replay per block. Device allocator used bytes are sampled before and after another 256-frame replay per block.

Device APIs enumerate the native graph nodes and classify every recorded node by type. Each extra kernel in the dark-only or CIC-only graph counts one additional device kernel per frame. Both backends use the same fixtures and keep photon noise enabled for the zero-stage control. The frame hashes and draw counters come from the first four complete frames after reset, plus the first frame after a second reset.

## Reproduction

Use Julia 1.13.4. The archived projects and manifests reproduce the measured package versions and refer to the AOS checkout with a relative path. The baseline was `0040738fe8a1bde541533d2dc04107088c1b82fc`. The optimized run used the following source blobs on that revision. [CUDA environment](../2026-12-09-gpu-launch-review/cuda-environment.tar.gz) · [AMDGPU environment](../2026-12-09-gpu-launch-review/amdgpu-environment.tar.gz)

| Production file | Optimized blob ID |
| --- | --- |
| `src/backends/random.jl` | `b6b6c57b070a35137bde051f329f87b2a358c22d` |
| `src/detectors/detectors.jl` | `10ee0260e0829e645019393d49d7e521a4f326bf` |
| `src/detectors/frame_enqueue.jl` | `76d0cf12bf4ba90188458151649a4bb8e50eb416` |

Run from the checkout containing this benchmark. Set `checkout` to an absolute path to the revision under test and `backend` to `cuda` or `amdgpu`.

```sh
backend=cuda
checkout="$PWD"
results="$PWD/benchmarks/results/platform"
project=$(mktemp -d "$checkout/test/poisson-bench-XXXXXXXX")
tar -xzf "$results/2026-12-09-gpu-launch-review/$backend-environment.tar.gz" -C "$project"
julia --project="$project" -e 'import Pkg; Pkg.instantiate()'
taskset -c 6 julia --project="$project" --startup-file=no \
    --compiled-modules=existing --threads=1 --gcthreads=1 \
    "$results/2026-12-09-detector-poisson/frames.jl" "$backend" "$project/frames"
```

The script writes TOML and a CSV of raw nanosecond samples. The runs used one backend at a time, baseline followed by optimized. The test host ran Debian 13 and Linux 6.12.117+deb13-amd64 on an AMD Ryzen 7 6800H. Each benchmark process was pinned to logical CPU 6 with the `powersave` governor. GPU clocks were left at their normal dynamic settings. The devices were an RTX 3080 (sm_86, driver 620.70.06, CUDA 13.5.0, CUDA.jl 6.6.0, KernelAbstractions 0.10.9) and the integrated AMD Radeon GPU (gfx1035 reported by AMD SMI, gfx1030 selected with `HSA_OVERRIDE_GFX_VERSION=10.3.0`, ROCm 7.2.1, AMDGPU.jl 2.9.2, KernelAbstractions 0.10.1). [CUDA runtime](cuda-runtime.txt) · [AMDGPU runtime](amdgpu-runtime.txt)
