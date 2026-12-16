# Loading a focal-plane mask inside rocFFT

This benchmark isolates a modulated Pyramid propagation batch. It exercises
the AOS transposed FFT implementation with synthetic inputs, including a
960² grid, 240 active columns and 24 modulation points. It excludes other
simulation graph nodes, readback, preparation and controller work.

## Results

Two sequential fresh Julia processes completed all cases with five KFD
compute queues. The table pools the [first run](timing.csv) and [repeat](repeat.csv).
Each cell gives the median and inclusive p95 of 128 warmed synchronized
replays in milliseconds. Wins count paired blocks with lower callback
medians. Raw samples are in nanoseconds.

| Side × planes | Type | Separate median / p95 | Callback median / p95 | Wins |
| --- | --- | ---: | ---: | ---: |
| 960 × 24 | Float32 | 40.475 / 41.106 | 37.443 / 39.066 | 16/16 |
| 960 × 24 | Float64 | 89.267 / 92.630 | 83.668 / 86.710 | 16/16 |
| 63 × 3 | Float32 | 0.052 / 0.151 | 0.056 / 0.291 | 8/16 |
| 63 × 3 | Float64 | 0.089 / 0.205 | 0.083 / 0.182 | 14/16 |

For 960² the median fell 7.49% in Float32 and 6.27% in Float64.
The small Float32 case had no consistent advantage. These measurements
apply to the isolated batch. Full instrument speedups remain unmeasured.

All eight captured graphs per process replayed successfully. Each control
had nine kernel nodes and each callback had eight. The two methods produced
exactly equal AMDGPU fields and images. Both processes produced identical
accuracy tables. Relative errors against CPU across the two grids stayed
below 2.57 × 10⁻⁷ in Float32 and 8.81 × 10⁻¹⁶ in Float64 for all products.

Across 1,024 timed replays there were zero device allocator calls and bytes.
Of 128 eight-replay blocks, 124 had zero Julia heap bytes. Three callback
blocks and one control block each recorded 128 host bytes alongside an
AMDGPU memory-statistics refresh. Eager GC stayed enabled. The results
do not establish unconditional zero host allocation.

## Operation

For each modulated pupil Uₖ, the re-imaged field is
Vₖ = IFFT₂(M × FFT₂(Uₖ)). The image is ∑ₖ |Vₖ|². The input already
includes the square root of the point weight. Both paths use the same
pupil modulation, packed first transform, zero restoration, tiled transposes,
unscaled backward transforms and intensity kernel with amplitude scale 1/n².

The [control](replay.jl) calls the package's separate mask implementation.
The [candidate](masked_inverse.jl) binds the mask to private rocFFT execution
info for the first inverse axis. Its [HIP callback](load_mask.cpp)
multiplies each spectral value by the corresponding complex transmission.
A plane offset modulo the mask area works for any number of contiguous
planes. Preparation stores the mask in the transposed spectrum's order.
The benchmark keeps both mask layouts for comparison. The callback reuses
one device mask across all planes but loads its coefficient for each plane.
Avoiding a complete field read/write removes 337.5 MiB of logical accesses
per 960² × 24 ComplexF32 batch before accounting for the extra coefficient
loads. No physical memory traffic counters were measured.

## Capture and limitations

The installed rocFFT 1.0.36 header marks callbacks experimental. A load-only
probe failed at rocfft_execute during capture with HIP error 901. The prototype
also binds an identity store callback, with both function addresses resolved
during preparation. The plan, callback descriptor, device mask and buffers
remain live through replay. Loading the library and copying callback pointers
are outside capture.

The first uncaptured callback execution on a separate HIP stream sometimes
failed with hipErrorIllegalAddress. Warming on the preparation stream and
resubmitting on the execution stream passed once but failed in a fresh Julia
process. That failure occurred in the pre-capture synchronization. It
prevented capture from starting in the failing configuration.

The current prototype retains both callback pointer tables and their data
for the graph lifetime. It warms and captures on the preparation stream,
synchronizes once, then launches the instantiated graphs on the dedicated
AOS execution stream. These changes were tested together. They do not
identify the cause of the original error. This is a benchmark-only path.
Direct callback submission on arbitrary streams needs investigation before
production use.

## Checks

The CPU reference uses FFTW ComplexF64 normalized two-dimensional transforms
on explicit zero padding. It shares the input samples, tilt factors, phasor
and mask, while evaluating each plane separately with no axis interchange.
The pupil phase and mask are asymmetric, with zero transmission in one corner.
[Relative errors](accuracy.csv) are maximum per-plane field L₂ error, image
L₂ error and absolute fractional total flux error. Acceptance limits are
5 × 10⁻⁶ for Float32 and 5 × 10⁻¹³ for Float64.

Both graphs share scratch and output. The test poisons them before each
validation replay, saves independent readbacks and requires exact equality
between the two AMDGPU methods. Halving pupil amplitude after capture must
halve the fields and quarter the intensity. Restoring input must reproduce
the original output. HIP graph inspection counts every node and requires
all of them to be kernels. A final comparison follows timing.

## Reproduction

AOS main at `76c95384` in AdaptiveOpticsSim.jl. The unrelated FFT-pairs
directory was untracked. The only changes here are benchmark files. This
uses Julia 1.13.5, AMDGPU.jl 2.13.1, FFTW.jl 1.10.0, KernelAbstractions.jl
0.10.9 and local ROCm 7.2.1 on Radeon 680M. The AOS Julia minimum excludes
the installed 1.10 LTS. Use a Julia environment with those packages, AOS
pointing to the checkout and local ROCm enabled in ROCm_Runtime preferences.
Warm package caches first. Set `env` to its path and `run` to a fresh
writable directory outside the checkout. From the repository root run

```bash
here=benchmarks/results/platform/2026-12-16-rocfft-mask
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_LOAD_PATH="@:@stdlib"
export ROCM_PATH=/opt/rocm HSA_OVERRIDE_GFX_VERSION=10.3.0
export MASK_LIBRARY="$run/load_mask.so"
mkdir -p "$run/first" "$run/repeat"
/opt/rocm/bin/hipcc --offload-arch=gfx1030 -O3 -ffp-contract=off -fPIC \
    -shared "$here/load_mask.cpp" -o "$MASK_LIBRARY"
for output in first repeat
do
    taskset -c 2,4,6,8 julia --startup-file=no --compiled-modules=existing \
        --project="$env" "$here/replay.jl" "$run/$output"
done
cmp "$run/first/accuracy.csv" "$run/repeat/accuracy.csv"
```

The target override and compiler architecture reflect the test host.
Cold compilation and warmups precede timing. Each block contains eight
individually synchronized graph launches. The first method alternates
each block pair. The benchmark records Julia heap bytes, AMDGPU allocator
calls and bytes, and a change in the memory-statistics timestamp per block.
It checks the system-wide KFD type-0 queue total immediately before and
after each block against the count after warming.
