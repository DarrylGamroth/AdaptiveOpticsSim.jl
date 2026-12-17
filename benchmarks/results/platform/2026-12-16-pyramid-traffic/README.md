# Pyramid propagation on CPU and Radeon 680M

See the [review resolutions](review.md#resolution-of-the-five-findings) for the CPU allocation fix and follow-up tests.
Measurements started on local main at `4d77f566` in AdaptiveOpticsSim.jl.
The unrelated FFT-pairs directory was untracked. The adjacent simulation
checkout at `63de4419` had local edits. Its inputs matched the
[configuration hashes](../2026-12-16-radeon-queues/inputs.sha256).
Julia 1.13.5, FFTW.jl 1.10.0, AMDGPU 2.13.1, ROCm 7.2.1, Proper 0.4.7
and PipeWireAORTC 0.9.1 ran on a Ryzen 7 6800H with integrated Radeon
680M. AOS requires Julia 1.13, excluding the installed 1.10 LTS.
The host was shared. Treat absolute times from different processes as
indicative. No physical bandwidth counters were measured.

## CPU

The [driver](cpu.jl) loads each fitted graph with CPU arrays, single-threaded
FFTW, zero mirror commands and a time-varying atmosphere. It saves the
first four frames on the baseline and compares every graph output, the
unbinned detector-plane image, total flux and last complex pupil field
with the saved arrays in separate processes. Relative tolerance is
5 × 10⁻⁶. Reset must reproduce the first frame exactly within each run.
After reset, one verification step and 12 warmup steps, each run measures
12 complete synchronous graph steps, excluding configuration and validation.

| Full graph | [Before](before.csv) | [Fused passes and active columns](columns.csv) | [With compact phases](compact.csv) | Reduction |
| --- | ---: | ---: | ---: | ---: |
| GPI2 | 404.68 ms | 330.47 ms | 319.80 ms | 21.0% |
| Copper | 575.34 ms | 427.66 ms | 449.75 ms | 21.8% |

These are median times. The ordering of the two optimized versions
varied by graph. Separate processes can select different FFTW plans.
The final GPI2 maximum relative errors were 2.65 × 10⁻⁷ for the field,
9.07 × 10⁻⁸ for the native image and 3.04 × 10⁻⁸ for flux. The other
graph outputs apart from photon rate were equal. Copper matched exactly.
Both resets passed.

Both native Pyramid calculations allocated zero warmed host bytes.
Copper also allocated zero bytes per full step. GPI2 allocated 24,624
bytes per step in all three runs. One full-sampling Julia allocation
profile after timing found all 59 recorded allocations under
`_step_train_optics!` in the Proper extension, including 29 samples
of 816 bytes and 29 of 24 bytes. The [traversal change](review.md#cpu-graph-measurements) subsequently eliminated these allocations.

The CPU forward transform first visits only the active columns. Its second
axis and inverse remain full size. Modulation writes the centered pupil
into cleared FFT storage. Multiplication by the focal mask writes directly
to the inverse buffer. Intensity accumulates without a temporary image.
The full 2-D forward plan remains available for LGS convolution. See the
[isolated CPU experiment](../2026-12-16-rocfft-mask/cpu/README.md) for
the contribution from each change.

## Radeon inverse stores

The [driver](amd.jl) reuses the [isolated inputs and CPU oracle](../2026-12-16-rocfft-mask/README.md)
with two independent [store callbacks](store.hip). Each case uses one
captured Float32 Pyramid modulation batch. One callback writes the first
inverse transform directly into the final axis input in transposed order.
The other keeps the tiled transpose and writes real per-plane intensities
from the final inverse into the consumed spectrum buffer. It applies 1/n²
before squaring and sums planes in the original order without atomics.
The logical traffic savings for a batch of b planes are respectively
16n²b and 8n²b bytes. Neither prototype reduces allocated scratch capacity.

The [first experiment](store.csv) rotated all six method orders, each with
eight synchronized replays per method. The small grid checks odd padding.
All methods used five compute queues. Times are pooled medians in ms.

| Side × planes | Integrated loads | Transposed store | Intensity store | HIP kernel counts |
| --- | ---: | ---: | ---: | --- |
| 96 × 3 | 0.082 | 0.065 | 0.103 | 7 / 6 / 7 |
| 960 × 24 | 34.409 | 33.786 | 32.174 | 7 / 6 / 7 |
| 1024 × 32 | 66.164 | 150.675 | 61.534 | 7 / 6 / 7 |

The transposed store lost all six pairs on the 1024² grid despite eliminating
one kernel. The intensity store won all six pairs on both large grids.
These results do not identify the hardware cause. The transpose remains
benchmark-only. The [integrated intensity store](#integrated-store) is
restricted to consumers that can discard the complex field.

Before and after timing the driver halves and restores the input, poisons
destinations and checks the result. The transpose preserves complex fields
exactly. The intensity variant compares every real plane against the scaled
squared magnitude of the control field. Both images and flux had zero
measured difference from control. The largest relative field, image and flux
errors of the control against explicit ComplexF64 FFTW were 2.99 × 10⁻⁷,
2.87 × 10⁻⁷ and 2.59 × 10⁻⁷. All 432 replays had zero device allocations.
One of 54 blocks recorded 128 host bytes during an AMDGPU statistics refresh.

## Compact centering

For zero-based index sum s = i + j the centering phase is
cispi(−(n+1)s/n) = (−1)ˢ cispi(−s/n). The latter is the existing
Fraunhofer coefficient with the optical axis at (n−1)/2. A lazy matrix
indexes 2n−1 values, preserving both logical dimensions and the single
multiply per sample. The 960² table drops from 7,372,800 to 15,352 bytes.
The 1024² table drops from 8,388,608 to 16,376 bytes.

The [captured full graph run](compact-graphs.csv) repeated the
[production vs tiled comparison](../2026-12-16-rocfft-mask/full/README.md)
with compact phases on both paths. Production medians were 44.57 ms
for GPI2 and 66.08 ms for Copper. Each graph kept one launch, with
241 and 27 kernel nodes respectively. All 308 product digests matched
the prior dense run, including both complex field stacks. Reset was exact.
All 512 frames recorded zero device allocator calls and bytes. One of
32 production blocks and two control blocks each recorded 128 host bytes
during a memory-statistics refresh. This comparison checks integration.
It does not isolate the timing effect of compact storage.

A [second isolated run](repeat.csv) added compact centering as a fourth
method. Four orders balanced method position and immediate predecessors.
All methods used the same FFTs and mask. Only the compact variant changed
the centering table. The CPU sensor tests were running during part of
the first isolated and full GPU runs. This repeat ran separately.

| Side × planes | Dense | Transposed store | Intensity store | Compact phases |
| --- | ---: | ---: | ---: | ---: |
| 96 × 3 | 0.062 | 0.105 | 0.101 | 0.100 |
| 960 × 24 | 33.307 | 32.803 | 31.047 | 33.086 |
| 1024 × 32 | 63.879 | 141.377 | 59.746 | 63.475 |

All 384 replays were device-allocation free. Two blocks had 128 host
bytes each during refreshes. Compact phases won two and three of four
pairs on the large grids. The small case is sensitive to launch latency
and showed a slowdown. The rationale for compact storage is the reduction
in resident coefficients and reuse of one centering equation. The intensity
store won all ten paired blocks per large grid across both experiments.

## Reproduction and checks

Use the [local offline environment and device setup](../2026-12-16-radeon-queues/README.md#reproduction)
with the AOS checkout as a path dependency. Set `run` to a scratch directory
and `env` to the Julia project. Use this copy of the CPU driver against
the baseline checkout first, then against the integrated source with the
same serialized baseline files. The intermediate columns run predates
the phase change. The profile runs after timing. Use only locally
generated baseline files.

```bash
here=benchmarks/results/platform/2026-12-16-pyramid-traffic
apps=$(realpath ../adaptive-optics-simulations)
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_LOAD_PATH="@:@stdlib"
export HSA_OVERRIDE_GFX_VERSION=10.3.0 ROCM_PATH=/opt/rocm
unset GPU_MAX_HW_QUEUES
# Set mode=before for 4d77f566 and mode=compact for the integrated checkout.
taskset -c 2,4,6,8 julia --startup-file=no --compiled-modules=existing \
    --project="$env" "$here/cpu.jl" "$run" "$mode" "$apps/gpi2" "$apps/revolt-copper"
taskset -c 2,4,6,8 julia --startup-file=no --compiled-modules=existing \
    --project="$env" "$here/amd.jl" "$run/store.csv"
taskset -c 2,4,6,8 julia --startup-file=no --compiled-modules=existing \
    --project="$env" "$here/amd.jl" "$run/repeat.csv" --compact
previous=benchmarks/results/platform/2026-12-16-rocfft-mask/full
python3 -B "$previous/run.py" "$env" "$run/graphs" "$apps/gpi2" "$apps/revolt-copper"
python3 -B "$previous/report.py" "$run" "$run/graphs"
cmp "$run/parity.csv" "$previous/parity.csv"
julia --startup-file=no --compiled-modules=existing --project=. \
    test/runtests.jl wfs-pyramid-bi-o-edge wfs-common ka-cpu
julia --startup-file=no --compiled-modules=existing --project="$env" \
    test/testsets/pyramid_field_graph.jl
```

The three CPU selectors passed 2,862 checks. The separate field graph
test needs YAML, absent from the root project. All 58 checks passed in
the benchmark environment. The AMDGPU harness passed 163 checks across
Pyramid callback lifetime, FFTs, fractional shifts, gain camera, captured
sensor replay and Fresnel FFTs. CUDA was reviewed from source only.


## Full-graph intensity store

The prototype at `a044b8fc` used the integrated mask and lazy padding
callbacks on both sides. The candidate binds an intensity store on the last
inverse transform, writing real planes into the consumed transposed
spectrum. The reduction visits the same planes in the same order. The
original complex output no longer survives this transform. No additional
plane storage or launch is needed.

| Graph | Control median / p95 | Direct store median / p95 | Median reduction | HIP kernels per frame |
| --- | ---: | ---: | ---: | ---: |
| GPI2, 960² × 24 | 42.58 / 43.75 ms | 40.39 / 41.80 ms | 5.16% | 241 → 241 |
| Copper, 1024² × 32 | 63.41 / 64.58 ms | 59.32 / 61.44 ms | 6.46% | 27 → 27 |

Each graph used five compute queues. The direct store won all 16 alternating
pairs of eight warmed steps per graph. [Block data](store-graphs.csv) uses
`control` for ordinary propagation and `combined` for direct intensity.
All 512 measured replays recorded zero device allocations. Of 64 blocks,
61 recorded zero host bytes. One direct-store GPI2 block and two control
Copper blocks recorded 128 bytes each during AMDGPU statistics refreshes
with eager GC enabled. These measurements include synchronization.

Each graph captured every logical node (12 and 5). The two methods produced
byte-identical public outputs and native images at steps 1, 2 and every
eighth step from 34 to 162. At steps 1 and 162 the test compared every
real plane with the squared magnitude of the normalized complex control
field. The comparison was exact. All 308 [reference hashes](../2026-12-16-rocfft-mask/full/parity.csv)
matched, including the control's complex fields. Reset reproduced both
initial frames. Against an independent ComplexF64 FFTW calculation at step
162 the largest relative errors across graphs were 4.87 × 10⁻⁷ for the
control field, 2.54 × 10⁻⁷ for the common image and 1.29 × 10⁻⁸ for flux.

## Integrated store

The follow-up started on local main at `a044b8fc` in the original checkout.
Only the unrelated FFT-pairs directory was untracked. The application
revision, input hashes, Julia environment and device settings above were
unchanged. No CUDA runtime was loaded.

The [size sweep](sizes.csv) compared the prototype to the complex control.
At 128² × 8 the candidate won one of six pairs (0.166 vs 0.158 ms).
At 256² × 16 it won every pair (1.491 vs 1.661 ms), as it did at 384²,
512², 640² and 768² with 16 planes. The [shape sweep](shapes.csv)
compared 128² × 64, 192² × 32, 256² × 16, 512² × 4 and 1024² × 1.
The store won 29 of 30 pairs. Both sweeps use the isolated driver and
the same six orders as the original experiment.

The production threshold is 8 MiB per complex stack, or 2²⁰ ComplexF32
samples. This is the smallest tested winning stack size. Performance
between 1 and 8 MiB is unmeasured. The criterion uses total bytes and
the existing callback eligibility checks. It does not identify an
instrument. The planner chooses an exact divisor of the point count,
so later batches contain as many planes as the first.

The [integrated replay](full.jl) recaptures the complex control alone.
The package prepares, captures and resets the ordinary candidate. The
same 308 hashes, individual intensity checks, independent FFTW reference
and alternating timing protocol apply.

| Graph | Control median / p95 | Integrated median / p95 | Median reduction | Paired wins |
| --- | ---: | ---: | ---: | ---: |
| GPI2 | 42.72 / 44.25 ms | 40.61 / 42.59 ms | 4.95% | 16/16 |
| Copper | 63.99 / 68.33 ms | 59.96 / 63.76 ms | 6.30% | 16/16 |

The [first integrated timing blocks](integrated.csv) recorded five queues and
zero device allocations across 512 measured replays. 62 of 64 eight-step
blocks allocated zero host bytes. Two integrated blocks, GPI2 block 11
and Copper block 7, each recorded 128 host bytes coincident with a driver
statistics refresh. Eager GC remained enabled. The evidence does not
establish zero host allocations across refreshes.

The complete captures retained all logical nodes and the kernel counts
above. Both resets passed. All graph products and native images were
byte-identical to the complex control. Every stored plane matched its
normalized squared magnitude exactly at steps 1 and 162. The complete
hash file matched the previous reference and the CPU relative errors
were unchanged. The quoted timing improvements are local Radeon 680M
results. No physical bandwidth counters were used.

### Streamed execution

An [isolated check](allocations.jl) used 16 planes, 97 active columns, a
unit input and a transparent mask. Each 64-batch block included a final
synchronization. Before preparing the outer FFT axes, the 128² complex
path allocated 8,192 host bytes per streamed block. The 256² intensity
path allocated 4,096. Sampled allocation stacks identified
`AMDGPU.rocFFT.unsafe_execute!` constructing a pointer vector once per
ordinary FFT call. The direct store already used a private prepared plan
for its final axis.

Both outer axes now reuse the existing prepared execution wrapper, including
after resize. At each size, 64 streamed submissions and 64 captured
replays each measured zero host and device bytes. Total flux agreed with
the illuminated area times the number of points. This probe saw no
statistics refresh.

### Full graphs with prepared outer axes

The [final run](prepared.csv) compared the control and direct store with
both using prepared outer axes. It repeated the same 16 pairs per graph.

| Graph | Control median / p95 | Direct store median / p95 | Median reduction | Paired wins |
| --- | ---: | ---: | ---: | ---: |
| GPI2 | 44.54 / 46.37 ms | 43.32 / 45.23 ms | 2.74% | 16/16 |
| Copper | 69.21 / 73.89 ms | 65.57 / 70.83 ms | 5.26% | 16/16 |

Both paths were slower than in the first run. Minimum block clock readings
were 1,544 MHz here and 2,183 MHz previously. The shared host and clock
variation limit comparisons between runs. Copper had isolated long frames,
with maxima of 121.64 ms for the control and 138.53 ms for the direct
store. The median improvement does not imply a worst-case latency bound.

All 308 hashes, normalized planes, reset checks and CPU errors were unchanged.
The complete captures still had 241 and 27 HIP kernels. All 512 timed
steps allocated zero device bytes. Of 64 blocks, 61 allocated zero host
bytes. The remaining three direct-store blocks (GPI2 block 10 and Copper
blocks 1 and 10) recorded 128 host bytes each during statistics refreshes.

The final CPU selectors above passed 2,873 checks. On AMDGPU the
[callback tests](../../../../test/amdgpu/pyramid_fft.jl), Pyramid FFT
checks, fractional shifts, gain camera and captured WFS replay passed
89 checks. The new cases exercise resize across the threshold, a changed
asymmetric mask after capture, high gain where squaring before scaling
would overflow, first-write and later-batch accumulation, complex-field
preservation and warmed streamed allocations. The allocation check uses
qualified module calls. A local module alias captured in the test closure
caused dynamic dispatch and 320 bytes of boxing in the test harness.

Use the same environment and paths as above with a fresh run directory.
The isolated sweeps used this version of the driver against the extension
at `a044b8fc`. Use the integrated checkout for the graph comparison.

```bash
taskset -c 2,4,6,8 julia --startup-file=no --compiled-modules=existing \
    --project="$env" "$here/amd.jl" "$run/sizes.csv" --sizes
taskset -c 2,4,6,8 julia --startup-file=no --compiled-modules=existing \
    --project="$env" "$here/amd.jl" "$run/shapes.csv" --shapes
taskset -c 2,4,6,8 julia --startup-file=no --compiled-modules=existing \
    --project="$env" "$here/allocations.jl"
python3 -B "$previous/run.py" "$env" "$run/store" --intensity "$apps/gpi2" "$apps/revolt-copper"
python3 -B "$previous/report.py" "$run" "$run/store"
cmp "$run/parity.csv" "$previous/parity.csv"
```
