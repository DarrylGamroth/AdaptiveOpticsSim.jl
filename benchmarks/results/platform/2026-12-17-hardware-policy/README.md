# ES-06 · Pyramid execution preferences

Local main at `0f67ab97` in the AdaptiveOpticsSim.jl checkout with the
ES-06 working changes. The review draft and unrelated untracked FFT-pair
results were already present. No instrument configuration changed.

## What was measured

The [driver](paired.jl) builds two one-node Float32 Pyramid photon-rate
graphs per GPU shape. Both use the same device and production FFT
implementations. The ordinary graph hides the measured L2 size during
preparation to disable only device-specific preferences. Provider work-area
checks and callback eligibility still apply. The selected graph uses the
real device facts. This comparison measures the value of the existing
preferences on these devices. It cannot isolate the cost of refactoring
the selector.

The pupil side is half the FFT side. Each detector pixel covers 2 × 2
samples. Modulation radius is 2 λ/D at 750 nm. CPU uses native arrays and
stream execution. Both GPU graphs explicitly require native capture and
report one captured node. A standalone Pyramid node defaults to stream
execution. The initial capture assertion caught that in the driver before
any GPU timing. Each graph sees flat OPD, an asymmetric sinusoid and flat
OPD again after reset. Checks run before and after timing. All restored
frames were exact. Across the GPU cases the largest relative image L₂ error
was 2.47 × 10⁻⁷ and the largest relative total flux error was 1.72 × 10⁻⁷
against the CPU, with Float64 comparisons.

We warmed one build per configuration and recorded a single subsequent
build including capture. Preparation times can include compilation and GC.
The host was shared. Another Julia process was active over the measurement
interval. Treat absolute times and especially outliers as workstation
observations. Both graphs stayed resident. Six pairs alternate execution order, each
block timing six completed steps per GPU or two on CPU. The paired change
is the median of the six ratios of block medians, minus one. All 624
timed steps recorded zero Julia host bytes and both GPU allocator counters
recorded zero allocation calls. This does not measure library-internal
allocations.

## Results

All times are milliseconds. Replay columns show median / p95 / maximum.
Preparation shows ordinary / selected. See [CPU](cpu.csv), [CUDA](cu.csv)
and [AMDGPU](amd.csv) for every sample and the batch memory estimates.

| Device | Side × points | Preparation | Ordinary replay | Selected replay | Paired change |
| --- | --- | ---: | ---: | ---: | ---: |
| CPU | 256 × 32 | 26.60 | — | 19.30 / 25.36 / 27.99 | — |
| CPU | 264 × 32 | 8.36 | — | 24.72 / 25.58 / 26.24 | — |
| CPU | 272 × 32 | 8.17 | — | 67.39 / 67.78 / 67.83 | — |
| CPU | 512 × 96 | 69.86 | — | 244.75 / 252.84 / 252.87 | — |
| CUDA | 256 × 32 | 5.36 / 4.56 | 0.321 / 0.324 / 0.326 | 0.209 / 0.214 / 0.258 | −34.89% |
| CUDA | 264 × 32 | 4.49 / 4.71 | 0.363 / 0.366 / 0.367 | 0.363 / 0.365 / 0.367 | same policy |
| CUDA | 272 × 32 | 4.98 / 4.85 | 0.368 / 0.371 / 0.371 | 0.276 / 0.277 / 0.277 | −25.06% |
| CUDA | 512 × 96 | 12.81 / 13.32 | 3.622 / 3.631 / 3.638 | 2.500 / 2.514 / 2.528 | −30.97% |
| Radeon | 256 × 32 | 31.13 / 75.44 | 3.73 / 3.81 / 24.22 | 3.63 / 3.77 / 4.84 | same policy |
| Radeon | 264 × 32 | 57.13 / 51.92 | 3.40 / 15.81 / 65.43 | 3.32 / 6.50 / 21.03 | −0.28% |
| Radeon | 272 × 32 | 110.23 / 81.81 | 3.57 / 3.59 / 3.59 | 3.38 / 3.43 / 3.48 | −5.16% |
| Radeon | 512 × 96 | 82.44 / 379.59 | 53.63 / 55.33 / 57.76 | 37.32 / 38.52 / 38.92 | −30.35% |

CUDA used eight planes at 256 and 272, two at 512 and the ordinary 32
at 264. At 512, batch-owned arrays fell from 67,633,536 to 4,718,976
bytes. Provider work bytes are unknown for cuFFT and shown as `nothing`.
The CPU has no modulation batch. Memory columns exclude the rest of the
sensor, driver metadata, compilation, pool rounding and transient storage.

Radeon used native plans at 256. At 264 and 272 the rocFFT work-area
check selected packed transforms for both variants. The direct intensity
store won only three of six pairs at 264 and all six at 272. At 512 the
selected implementation replaced 32 native planes with two packed stacks
of 16 and enabled direct intensity storage. Both versions owned 67,633,536
batch bytes with zero rocFFT work bytes. The combined change won all six
pairs but cost more to prepare in this sample. No single optimization
can claim the combined gain.

No threshold was expanded. The measured Radeon preferences require the
integrated gfx1030 class below, including its reported processor count
and L2 size. Other devices keep ordinary sizing and provider work-area
selection. Tests vary the device facts and adjacent sizes separately.
No second physical card from either vendor was qualified.

## Reproduction

Julia 1.13.5 on Ryzen 7 6800H, Linux x86-64. The project excludes Julia
1.10 LTS. GeForce RTX 3080, sm86 with 5 MiB L2, CUDA.jl 6.6.0 and cuFFT
12.5.0. Radeon 680M, HIP reports integrated gfx1030 with 6 processors and
2 MiB L2 under the override below, AMDGPU.jl 2.13.1, ROCm 7.2.1 and rocFFT
1.0.36. Use the [existing projects](../2026-12-17-detector-residency/README.md#reproduction)
and a fresh writable output directory. Use one process at a time.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_LOAD_PATH="@:@stdlib"
export HSA_OVERRIDE_GFX_VERSION=10.3.0 ROCM_PATH=/opt/rocm
unset GPU_MAX_HW_QUEUES
here=benchmarks/results/platform/2026-12-17-hardware-policy
run=$(mktemp -d)
j=(julia --startup-file=no --compiled-modules=existing)
"${j[@]}" --project="$app" "$here/paired.jl" cpu "$run"
"${j[@]}" --project="$cu" "$here/paired.jl" cu "$run"
"${j[@]}" --project="$amd" "$here/paired.jl" amd "$run"
python3 -B "$here/summary.py" "$run"
```

Focused validation passed 1,797 CPU, 1,138 CUDA and 383 AMDGPU checks.
The suites include neighboring grids, nonqualifying device facts, resize,
asymmetric masked complex FFTs, grouped source images, Float32 and Float64
seeded screens, captured sensor replay, reset and allocation assertions.

```bash
JULIA_LOAD_PATH="@:$app:@stdlib" "${j[@]}" --project=. test/runtests.jl \
    execution-strategies wfs-common wfs-pyramid-bi-o-edge spatial-ao-residual
for target in cu amd
do
    env="$cu"
    if [ "$target" = amd ]; then env="$amd"; fi
    "${j[@]}" --project="$env" -e '
        if ARGS[1] == "cu"
            import CUDA
        else
            import AMDGPU
        end
        include("test/runtests_gpu_target_common.jl")
        B = ARGS[1] == "cu" ? Backends.CUDABackendTag : Backends.AMDGPUBackendTag
        require_backend_target!(B)
        include(ARGS[1] == "cu" ? "test/cuda/modulation_batch_policy.jl" : "test/amdgpu/pyramid_fft.jl")
        @testset "Pyramid, grouped rendering and seeded atmosphere" begin
            run_pyramid_fft_checks(Backends.gpu_backend_array_type(B))
            run_captured_wfs_replay_smoke(B)
            test_grouped_sources(backend_selector(B), grouped_allocation_stats(B))
            run_captured_atmosphere_replay_smoke(B)
        end' "$target"
done
```

## Shared CUDA device checks and lazy phase reuse

Ran `test/cuda/fft_layout.jl` in the CUDA test project (964 checks)
and `test/cuda_compiled_paths.jl` in the application project (7,142 checks).
The benchmark-only FFT layout override also selected a native workspace
when passed the transposed preference on a 16² × 2 CUDA stack.

The additional application-project run of `test/cuda_proper_optical_train.jl`
with Proper `9df4ed4b` passed the train capture, relay and runtime OPD checks.
All six lazy phase comparisons in the final prepared-train fixture failed
an exact field equality check. That fixture explicitly selects axis storage,
bypassing the device selector. The isolated reproduction used Proper directly.

For the [17² and 18² fixtures](../../../../test/proper/prepared_train.jl),
the eager and expanded lazy coefficients were exactly equal on CUDA. With
zero-based folded indices i and j, the Float64 reference coefficient is
`scale * cispi(c * h² * (i² + j²))`. For a plane-to-plane transfer use
`c = −λd`, `h = 1/(n Δx)` and `scale = 1/n`. For a spatial phase use
`c = 1/(λd)`, `scale = 1` and the input pitch Δx before propagation or
`λ|d|/(n Δx)` after propagation. The largest relative coefficient L₂
error was 4.81 × 10⁻⁸. The two CUDA fields differed by at most
1.10 × 10⁻⁷ relative L₂. Against CPU ComplexF64 propagation of the
same rounded input the worst error was 1.81 × 10⁻⁷ for eager storage
and 1.97 × 10⁻⁷ for axes. Each lazy field repeated exactly after
poisoning scratch.

The regression now separately checks exact materialized coefficients,
field agreement within four Float32 epsilons and exact lazy replay after
workspace reuse. No propagation arithmetic changed.

The affected CUDA prepared-train suite passed all 339 checks on rerun.
The isolated reuse test passed 30 checks each on CPU and AMDGPU. The
earlier passing sections of the outer CUDA integration script were not
rerun after this test-only change.

```bash
"${j[@]}" --project="$app" -e '
    using CUDA
    include("test/proper/prepared_train.jl")
    const B = AdaptiveOpticsSim.Backends
    CUDA.allowscalar(false)
    B.set_fft_provider_threads!(1)
    @testset "CUDA prepared train" begin
        check_prepared_train(CuArray, B.AcceleratorComputeDevice(B.CUDABackend(), 0); captured=true)
    end'
"${j[@]}" --project="$amd" -e '
    import AMDGPU
    include("test/proper/prepared_train.jl")
    check_lazy_phase_reuse(Array)
    check_lazy_phase_reuse(AMDGPU.ROCArray)'
```
