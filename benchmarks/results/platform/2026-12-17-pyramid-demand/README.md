# Pyramid modulation, storage and graph preparation

Measured on local main in AdaptiveOpticsSim.jl at `b5c5f232` plus the
changes in this directory and the accompanying source edits. The review
draft and the 2026-12-14 FFT-pair directory were present before this work.
The measurements cover one-node photon-rate graphs, without instrument
configuration, RTC or detector acquisition.

## Pupil propagation on CPU

At pupil coordinates (x, y) and wavelength λ the common phase is
P = exp(2πi OPD/λ). Point k of the modulation path has weight wₖ and a
separable tilt Xₖ(x) Yₖ(y). For incident photon rate F per cell and
relative amplitude A, the pupil field is

```text
Eₖ = √F √wₖ A P Xₖ Yₖ
I  = Σₖ |ifft(M ⋅ fft(Eₖ))|²
```

M is the complex focal-plane mask. The transforms use the sensor's
centering convention. Pixel integration follows the incoherent intensity
sum. A supplied complex field already carries its phase. The OPD path
evaluates P once per sample and wavelength per frame. For a 256 × 256
pupil with 96 tilts, the two ComplexF32 axis tables occupy 384 KiB.
The dense cube occupied 48 MiB. The cached OPD phase fits in existing
scratch. No modulation points or transforms were removed.

The [paired driver](paired.jl) reinstates the dense table and per-point
OPD calculation in the CPU control only. Both arms use the smaller
graph workspace. The [initial CPU experiment](cpu-phase.csv) used the
full sensor workspace in both arms before the graph storage change.
The experiments ran separately, so compare times within each pair.

| FFT side × points | Dense CPU ms | Separable CPU ms | Paired change |
| --- | ---: | ---: | ---: |
| 64 × 4 | 0.0795 | 0.0583 | −26.8% |
| 256 × 32 | 14.67 | 11.05 | −24.8% |
| 264 × 32 | 21.54 | 17.68 | −17.8% |
| 512 × 96 | 232.40 | 177.46 | −23.5% |

The selected path was faster in all 24 pairs. A [repeat](cpu-repeat.csv)
also improved in all 24 pairs, by 16.8–27.3% across sizes.
At 512 × 96 the initial CPU
experiment recorded 64,722,064 and 14,779,920 host bytes during preparation.
With the smaller graph workspace these counts were 60,721,848 and 10,779,800.

## What the graph prepares

The rate node skips camera acquisition, two temporary real planes and the
single-plane asterism stack. Batched propagation also skips three complex
planes and their single-point FFT plans. At 512² the removed plane payload
is 3 MiB on CPU or 9 MiB on a batched GPU, plus the camera frame. These
are array sizes, independent of provider work areas and allocator pools.
Standalone sensors keep their acquisition, LGS, grouping and resize paths.

The existing `reuse` argument allows another graph to borrow the fixed
mask and centering phases from an idle graph on the same device. The plan,
pupil resolution and padded dimensions must match. The mask also requires
the same FFT orientation. Modulation updates, scratch, outputs, FFT plans
and captures stay independent.

| 512 × 96 preparation | Fresh ms | Reused ms | Host bytes, fresh → reused¹ | Device calls |
| --- | ---: | ---: | ---: | ---: |
| CPU | 5.99 | 1.01 | 10,779,800 → 8,679,768 | — |
| CUDA | 12.50 | 6.57 | 2,373,072 → 262,968 | 16 → 14 |
| AMDGPU | 80.09 | 79.71 | 4,256,504 → 50,200 | 23 → 21 |

¹ Medians after compilation, with four alternating pairs on CPU and CUDA
and sixteen on AMDGPU. Preparation includes the graph definition and GPU
capture. The preparation driver runs in a fresh process with no experimental
methods loaded. This corrects an earlier comparison that retained the
experimental fused GPU write in both arms.

All four CPU and CUDA pairs improved at 512 × 96. On the Radeon, the
[initial four pairs](amd-reuse-initial.csv) showed a large spread and a
possible slowdown at 256 × 32. A [sixteen-pair repeat](amd-reuse.csv)
favored reuse in 10 of 16 pairs there and 9 of 16 pairs at 512 × 96.
The Radeon results show lower preparation allocations. The timing
evidence is inconclusive.

## GPU experiment

The [experimental kernel](fusion.jl) finishes the last batch's intensity sum
and bins it directly into a detector pixel. Each pixel still sums the same
planes in the same order before binning. This saves one native image write
and read and one launch. The work per output thread rises as it visits
each native pixel in the bin. The following percentages compare the
experiment with ordinary captured GPU propagation. Positive values mean
the experiment took longer.

| FFT side × points | CUDA | AMDGPU |
| --- | ---: | ---: |
| 64 × 4 | −1.6% | −3.3% |
| 256 × 32 | −0.1% | +5.5% |
| 264 × 32 | +6.1% | +6.5% |
| 512 × 96 | +1.8% | +0.6% |

Keep the separate production kernels. Both GPUs slowed down in every pair
at 264 × 32. The results establish no general performance benefit from
this fusion.

## Measurement and numerical checks

Float32, 750 nm, modulation radius 2 λ/D, pupil width half the FFT side,
2 × 2 integration. The CPU used native arrays and stream execution. GPU
preparation required exactly one captured graph. Frame timings include
completion. Each size ran six alternating pairs with two frames per block
on CPU and six per block on GPU. Reported times are medians of block
medians. Paired percentages are medians of within-pair ratios.

The driver poisoned the output, applied flat and sinusoidal OPD, then reset
and reproduced the flat frame exactly. Errors are maxima relative to the
dense CPU control. Images use relative L₂ error, flux uses relative absolute
error and both reductions use Float64. The two GPU paths also agreed
bit-for-bit with each other on the changed OPD on each device.

| Backend | Image | Total flux |
| --- | ---: | ---: |
| CPU | 9.13 × 10⁻⁸ | 6.07 × 10⁻⁹ |
| CUDA | 2.41 × 10⁻⁷ | 1.66 × 10⁻⁷ |
| AMDGPU | 1.29 × 10⁻⁷ | 8.06 × 10⁻⁸ |

All 144 recorded replay blocks had zero Julia host bytes and zero device
allocation calls. The Radeon statistics timestamp did not advance in these
blocks. Device counters cover the Julia GPU allocators and exclude library
internals.

### Long CUDA replay

The separate 512 × 96 check excludes the experimental kernel entirely.
The first CUDA trial had tripped the allocation assertion. In a fresh
process, forcing Julia GC after preparation and then measuring 2,000
steps reproduced 151,536 Julia bytes and no GPU allocation calls.
All 2,952 allocations in a [sample-rate-one profile](cuda-allocations.txt)
passed through CUDACore's resource lifecycle code during graph completion.
The first stack shows `CUDA.synchronize` draining resources retired by GC.
The trace also contains first-use compiler work. The profiler emitted two
address-range warnings while reading debug symbols. Julia source locations
were available for the resource drain and graph completion path.

A separate 288-byte event recurred even after explicit CUDA reclamation.
The [preallocated diagnostic](replay.jl) profiled ten further blocks of
2,000 steps each after one post-GC block. Eight reported zero bytes.
Blocks five and ten each reported 288 host bytes. A repeat reproduced
both events in the same blocks. The only two sampled
allocations were Julia libuv handle-table rehashes in the CUDA.jl
`drain_retired_periodically` timer task. The profiler reported a 272-byte
payload for each event. No sampled allocation came from the graph task,
and all device counters were zero. The diagnostic checks the stack of
every event, retaining the process totals. Any allocation outside that
timer registration fails the diagnostic.

The distinction matters for real-time use. The warmed optical replay
allocated zero bytes in this trace. The whole Julia process can still
allocate during replay, and the first synchronization after GC can pay
for retired resources. Production keeps normal GC, cooperative waits,
resource reclamation and exception checks.

## Reproduction

Julia 1.13.5 on Ryzen 7 6800H, GeForce RTX 3080 with CUDA.jl 6.6.0
and cuFFT 12.5.0, Radeon 680M with AMDGPU.jl 2.13.1, ROCm 7.2.1 and
rocFFT 1.0.36. The project excludes Julia 1.10 LTS. Use the
[existing environments](../2026-12-17-detector-residency/README.md#reproduction).
Run CPU first to write the reference images. The benchmark installs
process-local method overrides, so each invocation needs a fresh process.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_LOAD_PATH="@:@stdlib"
export HSA_OVERRIDE_GFX_VERSION=10.3.0 ROCM_PATH=/opt/rocm
unset GPU_MAX_HW_QUEUES
here=benchmarks/results/platform/2026-12-17-pyramid-demand
run=$(mktemp -d)
j=(julia --startup-file=no --compiled-modules=existing)
"${j[@]}" --project="$app" "$here/paired.jl" cpu "$run"
"${j[@]}" --project="$cu" "$here/paired.jl" cu "$run"
"${j[@]}" --project="$amd" "$here/paired.jl" amd "$run"
"${j[@]}" --project="$app" "$here/paired.jl" cpu "$run" --prepare
"${j[@]}" --project="$cu" "$here/paired.jl" cu "$run" --prepare
"${j[@]}" --project="$amd" "$here/paired.jl" amd "$run" --prepare 16
python3 -B "$here/summary.py" "$run"
"${j[@]}" --project="$cu" "$here/paired.jl" cu "$run" --replay-only
```

Focused suites passed 5,712 CPU checks, 2,013 CUDA checks and 302 AMDGPU
checks. They cover physical sensor propagation and weighting, masks,
fractional registration, changed and unchanged geometry, reset, in-place
modulation updates, capture, FFT resize, grouped sources and allocation
checks. The earlier CPU FFT benchmark also passed a 48² four-point OPD
smoke test with exact field, image and flux agreement.

```bash
JULIA_LOAD_PATH="@:$app:@stdlib" "${j[@]}" --project=. test/runtests.jl \
    ka-cpu algorithm-graphs wfs-acquisition-ownership wfs-common wfs-pyramid-bi-o-edge
"${j[@]}" --project="$cu" test/cuda/modulation_storage.jl
for target in cu amd; do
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
        @testset "Pyramid replay and geometry" begin
            check_pyramid_reuse(Backends.gpu_backend_array_type(B))
            run_optional_pyramid_fractional_shift_checks(B, Backends.gpu_backend_array_type(B))
            run_pyramid_fft_checks(Backends.gpu_backend_array_type(B))
            run_captured_wfs_replay_smoke(B)
            test_grouped_sources(backend_selector(B), grouped_allocation_stats(B))
        end' "$target"
done
```
