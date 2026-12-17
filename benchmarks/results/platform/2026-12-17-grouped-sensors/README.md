# Grouped sensor validation and instrument replay

Local main at `666cac17` in the AdaptiveOpticsSim.jl workspace with ES-05
and the prepared atmosphere RNG change. The existing review draft and
unrelated untracked FFT-pair results were present at the start. No simulation
configuration changed. The sibling adaptive-optics-simulations checkout at
`63de4419` had local changes. The existing [input checksums](../2026-12-16-radeon-queues/inputs.sha256)
identify the workloads.

## Results

Median completed step or exposure in milliseconds, with worst relative
image and total flux errors across both GPUs and the saved optical products.
The reference is the single-threaded CPU. All GPU nodes reported capture
and all same-backend reset checks passed.

| Workload | CPU | CUDA | AMDGPU | Image L₂ error | Flux error |
| --- | ---: | ---: | ---: | ---: | ---: |
| Classic | 30.03 | 0.397 | 5.66 | 1.21e-6 | 2.71e-8 |
| Copper | 369.73 | 4.95 | 55.04 | 4.55e-7 | 3.04e-7 |
| GPI2 | 278.77 | 4.01 | 39.66 | 3.00e-6 | 1.76e-6 |
| SPIDERS | 2742.55 | 25.47 | 426.06 | 5.22e-6 | 2.62e-6 |
| CAL2 SCC fringed | 9521.18 | 58.25 | 841.78 | 1.06e-5 | 9.99e-6 |
| CAL2 SCC unfringed | 9441.27 | 58.16 | 840.20 | 1.06e-5 | 1.00e-5 |
| CAL2 LLOWFS | 12610.79 | 88.46 | 1272.25 | 5.80e-6 | 5.85e-6 |

Across 252 timed samples per backend, CPU and CUDA recorded zero host
bytes. Neither GPU recorded a device allocation. On AMDGPU nine of 28
blocks reported 128 host bytes each. All nine coincided with a memory
statistics refresh. Other blocks reported zero. The Radeon therefore
outperformed this CPU configuration on every workload, while CUDA had
the shortest median throughout. Outliers matter for pacing. For example,
CUDA Classic reached 23.05 ms and Radeon Classic reached 67.05 ms.
These maxima include the first sample after each worker's untimed wait.

## What the tests exercise

[Grouped rendering](../../../../src/wfs/grouped.jl) dispatches on how a
sensor can write each plane. CPU and CUDA render directly into stack slices.
Pyramid and Bi-O-edge on Radeon retain the two-dimensional staging buffer.
The CPU reduction traverses one contiguous plane at a time. A GPU thread
sums one pixel across the active planes. Both retain source order.

[Focused tests](../../../../test/grouped_sources.jl) compare two-source
Pyramid and Bi-O-edge images and flux with independently rendered CPU
planes. A second, exact test uses an asymmetric image and unequal source
weights. It poisons the output and stack, checks each plane, leaves an
unused plane poisoned and restores the input after changing it. Accelerator
capture covers that fixed-address render and reduction with a simple
pointwise renderer. The standalone FFT-based calls complete synchronously.
Prepared application nodes use their own capture and reset contracts.
The instrument timings establish application behavior, not an isolated
speedup from consolidating the grouped loops.

## Seeded phase screens

The original CPU graph advanced a scalar SplitMix64 stream while the
GPU graph used a SplitMix64 key per plane and linear sample index. The
same seed selected different realizations. The prepared CPU atmosphere
now uses the same indexed normal generator as the GPUs, including the
allocation of one draw per real or imaginary plane. Low-frequency planes
follow the native planes. The GPU tests compare both Gaussian arrays
before the FFT, phase in radians, moving off-axis pupil OPD and replay
after reset. Detector noise has its own stream and is excluded from
cross-device image comparisons. Same-backend reset still checks detector
frames exactly.

The maximum [relative pupil OPD errors](parity.csv) across both GPUs and
the first, second and last sampled steps fell from 0.9995 to 1.34e-6 for
Classic, 1.9195 to 4.66e-7 for Copper and 2.1023 to 2.44e-7 for GPI2.
SPIDERS uses the CPU clocked source on all targets. Its ten pupil maps and
ten mirror maps agreed byte for byte. CAL2 has no atmospheric node here.
Image errors use ‖GPU − CPU‖₂ / ‖CPU‖₂ and flux errors use
|Σ GPU / Σ CPU − 1|, with Float64 accumulation. The image and flux limits
were 1e-4 and 2e-5 respectively.

## Protocol

The [driver](compare.py) lets the three workers prepare concurrently,
then grants one worker at a time permission to time its complete steps.
The [workload](../2026-12-16-radeon-queues/replay.jl) warms twice and
measures four blocks. Individual samples include completion. The CPU
uses ordinary Julia arrays and stream execution. CUDA and AMDGPU require
all AOS GPU nodes to be captured. Node counts exclude the CPU clocked
source and do not count individual kernels or graph launches.

- Classic and Copper use their production REVOLT configurations. GPI2
  includes the optical reference science relay. Each uses 64 steps.
  Save the first two and last pupil OPDs and photon rates, plus GPI2
  science intensity. Reset must reproduce the first two steps exactly.
- SPIDERS uses the fitted main beam without ghosts, both cameras and
  alternating SCC chop phases. Each of 24 exposures contains five
  midpoint samples. Verify timestamps, command adoption, pupil and
  mirror maps and four emitted frames before and after timing.
- Each CAL2 camera uses a fixed circular aperture and tilted OPD.
  Verify both flat and tilted images, repeatability and reset.
  Each branch has 12 timed samples.

The [summary](summary.csv) uses the median, inclusive p95 and maximum.
Allocation counts are block totals. Julia counts include background tasks.
GPU allocator counters exclude provider-internal allocations. A changed
AMDGPU memory statistics timestamp flags a refresh during a block.
This is a shared workstation with one process per backend. There is no
RTC transport and these are not real-time deadline tests.

## Reproduction

Julia 1.13.5 on Linux x86-64. AOS requires Julia 1.13, excluding the
1.10 LTS. Ryzen 7 6800H, GeForce RTX 3080 with CUDA.jl 6.6.0 and driver
620.70.06, Radeon 680M with AMDGPU.jl 2.13.1 and local ROCm 7.2.1.
Use the [ES-04 environments](../2026-12-17-detector-residency/README.md#reproduction)
with Proper at `9df4ed4b`, PipeWireAORTC 0.9.1 and AdaptiveOpticsSimPipeWireHIL
0.6.1. The CPU worker uses the application project without importing CUDA.
Set PIPEWIREAO_PREFIX to the local artifact. Set `run` to a fresh writable
directory. Use Python 3.13 with NumPy.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_LOAD_PATH="@:@stdlib"
export HSA_OVERRIDE_GFX_VERSION=10.3.0 ROCM_PATH=/opt/rocm
unset GPU_MAX_HW_QUEUES
here=benchmarks/results/platform/2026-12-17-grouped-sensors
apps=$(realpath ../adaptive-optics-simulations)
(cd "$apps" && sha256sum -c -) < "$here/../2026-12-16-radeon-queues/inputs.sha256"
taskset -c 2,4,6,8,10,12 python3 -B "$here/compare.py" "$run" "$apps" "$app" "$app" "$amd"
python3 -B "$here/summarize.py" "$run"
```

For the before/after OPD comparison the first run used the original graph
RNG. A second run with `CASES=classic,copper,gpi2,spiders` used the matched
RNG. Pass the second and first output directories in that order to
[summarize.py](summarize.py) to include the earlier OPD errors and the
unchanged CAL2 workloads. The script verifies product hashes, shapes,
sample counts and nonoverlapping timing intervals.
The second run used CPUs 2,4,6,8,10 and held the first timing block until
the regression suites exited. CAL2 used the earlier binary with the same
camera operations, before the grouped staging copy changed.

## Focused validation

The Radeon staging test failed in all four sensor and precision combinations.
The stack went through `copyto!` to `hipMemcpyWithStream` with error 900
(unsupported stream capture), followed by error 901 (capture invalidated).
Switching to the existing `copyto_backend_async!` queues a packed copy
before the next render on the same stream. CUDA retains direct slice writes.

CPU passed 694 strategy, spatial AO and sensor checks and 3,999 KA CPU
and algorithm graph checks. Both GPUs passed 284 phase-screen and
grouped-source checks plus 28 captured
WFS and grouped graph checks each. Tests include Float32 and Float64,
two altitudes, low-frequency completion on and off, three moving epochs
and reset. Each sensor and precision also ran 16 warmed fixed-storage
grouped replays with zero Julia bytes and zero device allocator calls.
The CPU runs the same storage test synchronously. Native command graph
capture is an accelerator capability.

```bash
j=(julia --startup-file=no --compiled-modules=existing)
JULIA_LOAD_PATH="@:$app:@stdlib" "${j[@]}" --project=. test/runtests.jl \
    execution-strategies spatial-ao-residual wfs-pyramid-bi-o-edge
JULIA_LOAD_PATH="@:$app:@stdlib" "${j[@]}" --project=. test/runtests.jl ka-cpu algorithm-graphs
for env in "$cu" "$amd"
do
    "${j[@]}" --project="$env" -e '
        radeon = Base.find_package("AMDGPU") !== nothing
        if radeon
            import AMDGPU
        else
            import CUDA
        end
        include("test/runtests_gpu_target_common.jl")
        B = radeon ? Backends.AMDGPUBackendTag : Backends.CUDABackendTag
        require_backend_target!(B)
        @testset "Matched atmosphere and grouped sources" begin
            run_captured_atmosphere_replay_smoke(B)
            test_grouped_sources(backend_selector(B), grouped_allocation_stats(B))
        end
        @testset "Captured WFS and grouped execution" begin
            run_captured_wfs_replay_smoke(B)
            run_grouped_graph_execution_smoke(B)
        end'
done
```
