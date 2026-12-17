# Combined rocFFT callbacks in captured simulation graphs

## Integrated AMDGPU extension on Radeon 680M

The package selects the combined callbacks during preparation of eligible
padded, transposed Float32 Pyramid FFTs. The [integrated samples](integrated.csv)
cover two fresh processes with opposite instrument order. Each timing cell
gives the median / inclusive p95 of 256 completed frames in milliseconds.

| Graph | Tiled control | Integrated | Median reduction | Pairs won | HIP kernels |
| --- | ---: | ---: | ---: | ---: | ---: |
| GPI2 | 50.914 / 52.748 | 44.278 / 46.091 | 13.03% | 32/32 | 243 → 241 |
| Copper | 74.316 / 76.974 | 65.965 / 68.083 | 11.24% | 32/32 | 29 → 27 |

The two passes gave GPI2 medians of 51.09 → 44.78 and 50.73 → 43.71 ms.
Copper medians were 74.14 → 65.52 and 74.70 → 66.20 ms. Each timed
block had five compute queues, one KFD client and zero sampled eviction
time increase. Median block clocks were 2200 MHz for both methods and
instruments in each pass.

All 1,024 frames had zero device allocations. On the integrated path
62 of 64 eight-frame blocks had zero Julia heap allocations. Two integrated
blocks and four control blocks each recorded 128 host bytes, all with
an AMDGPU memory-statistics refresh. Eager GC remained enabled.

### Numerical and ownership checks

The integrated runs reproduced all 308 [product digests](parity.csv) from
the original experiment. Both graph pairs reset exactly and matched the
CPU errors reported below. Every GPI2 and Copper node was captured. Each
executable contained only kernel nodes and replayed with one HIP graph
launch per frame.

Two design decisions mattered during integration.

- On rocFFT 1.0.36 a callback could affect subsequent ordinary execution
  on the same native handle even with separate execution info. The first
  GPI2 comparison failed at the photon-rate map. In a 96² three-plane
  reproducer the tiled path after a callback differed from the original
  tiled output by 1.42 in relative L₂ norm. It matched a twice-masked
  reference to 1.83 × 10⁻⁷. With private native handles the difference
  was zero, including captured execution. These handles bypass the
  ordinary plan cache. The [regression](../../../../../test/amdgpu/pyramid_fft.jl)
  exercises this sequence, GC, live mask updates and unpadded resizing.
- A [first implementation](strided.csv) loaded the mask in its original
  physical order. The strided inverse loads gave 55.53 vs 51.40 ms on
  GPI2 and 85.36 vs 75.09 ms on Copper, losing all 16 pairs for each.
  The extension now stores the single mask in spectrum order. A lazy
  transpose exposes the original logical coordinates. The callback reads
  the underlying device storage, so changing mask values in place remains
  visible to captured replay. There is no second mask plane or per-frame
  transpose of the mask.

Julia 1.13.5 passed 396 checks in `wfs-pyramid-bi-o-edge`. The AMDGPU
Pyramid FFT, captured WFS and Fresnel selectors reported 131 passing
checks. A fresh process with the HIPRTC discovery result set to an empty
path passed the 11 applicable fallback checks.

During review the standalone mask and padding drivers also switched to
private native handles. All six callback lifetime checks passed. Fresh
runs reproduced both [mask](../accuracy.csv) and [padding](../padding-accuracy.csv)
accuracy tables byte for byte, including Float64. Across 1,280 replays
there were zero device allocations. Four of 160 blocks each recorded
128 host bytes alongside a memory-statistics refresh.

## Original prototype on Radeon 680M

Both callbacks together reduced warmed frame time in every paired block
on both graphs. Each timing cell gives pooled median / inclusive p95 in
milliseconds for 256 completed frames. [Block data](blocks.csv) include
individual frame times in nanoseconds and sampled device telemetry.

| Graph | Original | Combined | Median reduction | Pairs won | HIP kernels |
| --- | ---: | ---: | ---: | ---: | ---: |
| GPI2 | 51.072 / 52.950 | 44.589 / 46.626 | 12.69% | 32/32 | 243 → 241 |
| Copper | 74.358 / 77.309 | 65.061 / 68.718 | 12.50% | 32/32 | 29 → 27 |

GPI2 medians changed from 51.76 to 45.47 ms in the first process and
50.33 to 43.73 ms in the second. Copper went from 73.63 to 64.30 ms and
75.26 to 66.22 ms respectively. All timed blocks had one KFD client
with five compute queues and zero sampled eviction-time increase.
The median block clock was 2200 MHz for each graph and method in both
processes.

Each frame replayed a single HIP graph with all 12 GPI2 or five Copper
AOS nodes captured. HIP inspection found only kernel nodes. Both cases
used a single modulation batch. GPI2 used 24 planes of 960² with 240
active columns and Copper used 32 planes of 1024² with 480 active columns.
The two removed kernels performed explicit forward padding and transpose,
and separate focal-plane masking.

All 1,024 timed frames had zero device allocator calls and bytes. Of 128
blocks, 121 had zero Julia heap bytes. Three control blocks and four
combined blocks each recorded 128 host bytes coinciding with an AMDGPU
memory-statistics refresh. Eager GC remained enabled.

All 308 product comparisons were byte-identical between the two methods
and repeated across processes. The 24 overlapping checksums at steps 1,
2 and 98 matched the earlier isolated queue benchmark. Both reset checks
passed in both processes.

| Graph | Maximum per-plane field L₂ error | Image L₂ error | Total flux error |
| --- | ---: | ---: | ---: |
| GPI2 | 4.866 × 10⁻⁷ | 2.535 × 10⁻⁷ | 1.284 × 10⁻⁸ |
| Copper | 2.644 × 10⁻⁷ | 1.349 × 10⁻⁷ | 4.404 × 10⁻⁹ |

These are relative errors against the CPU reference described below.
The timings measure the two callbacks together. They do not measure
individual contributions, preparation cost or physical DRAM traffic.
Commit `33770765` contains this original prototype and its reproduction commands.

## Method

Each pair uses two independently prepared systems with separate device
buffers. For the integrated comparison, the candidate is the package's
ordinary captured graph. The [control adapter](capture.jl) records the
same ordered owners and delayed links again on its prepared HIP stream,
selecting the tiled transpose and separate mask kernel. It retains the
same physical mask layout, modulation, input scaling, intensity summation,
binning and detector path. Both run the ordinary synchronous `step_graph!`
interface. The extension owns all callback code and pointer tables.
The original prototype used the opposite arrangement, with a custom
candidate adapter and the unmodified package as control.

Since the [intensity store](../../2026-12-16-pyramid-traffic/README.md#integrated-store)
was added, the default driver explicitly selects complex output on both
sides to isolate the two load callbacks. Pass `--intensity` before the
application roots to compare the complex control against ordinary captured
execution with the integrated store.

The [driver](replay.jl) reads the configured GPI2 optical reference graph
including its science relay and the REVOLT Copper production graph. Both
use Float32, a time-varying atmosphere and zero mirror commands. There is
no external RTC, transport or pacing delay. Each pair runs alone. The first
process runs GPI2 then Copper. The second reverses instrument order. Both
use HIP defaults. The [queue controls](../../2026-12-16-radeon-queues/README.md)
describe the telemetry and memory-statistics refresh checks.

After checking steps 1 and 2, warm 32 more steps per graph. Force full GC
and time 16 paired blocks of eight steps per method, alternating the first
method each block. Each measurement ends at graph completion. Configuration,
capture, readback, comparison and reset stay outside timing. Readback between
blocks can influence cache residency. The experiment measures completed
frames in paired blocks, without continuous streaming or concurrent clients.

## Validation

The driver requires distinct addresses and equal shapes, types and bytes
for every graph output and the native unbinned intensity at steps 1, 2, 34
and the end of every paired block through step 162. It also compares the
entire unnormalized complex field stack at steps 1 and 162. The first two
pupil OPDs must differ. After reset the first two frames must reproduce the
original graph outputs and both methods must agree again. The [product
table](parity.csv) retains one copy of each common checksum and sum of
absolute values. For intensity this sum is the total flux.

The driver also checks step 162 against the ComplexF64 FFTW reference
from the [isolated experiment](../reference.jl). The CPU constructs the field
from the graph's pupil amplitude, OPD, wavelength, photon irradiance and
pixel area, then uses explicit padding and normalized 2-D transforms. It
shares the prepared modulation factors, weights, phasor and mask. This
checks propagation through the native Pyramid image. The full detector
and science outputs use the tiled AMDGPU graph as their reference.
The relative error limit is 5 × 10⁻⁶.

## Reproduction

AOS main at `33770765` plus the integration in AdaptiveOpticsSim.jl. The
unrelated FFT-pairs directory was already untracked. The adjacent
adaptive-optics-simulations checkout was at `63de4419` with existing local
edits. Verify the [configuration hashes](../../2026-12-16-radeon-queues/inputs.sha256).
Use the [queue benchmark environment](../../2026-12-16-radeon-queues/README.md#reproduction)
including `PIPEWIREAO_PREFIX`, local ROCm and warmed caches. This run used
Julia 1.13.5, AMDGPU 2.13.1 and ROCm 7.2.1 on the Radeon 680M. AOS requires
Julia 1.13, excluding the installed 1.10 LTS. Set `run` to a scratch
directory containing that environment in `env`. From the AOS root run

```bash
here=benchmarks/results/platform/2026-12-16-rocfft-mask
apps=$(realpath ../adaptive-optics-simulations)
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_LOAD_PATH="@:@stdlib"
export ROCM_PATH=/opt/rocm HSA_OVERRIDE_GFX_VERSION=10.3.0
python3 -B "$here/full/run.py" "$run/env" "$run/first" "$apps/gpi2" "$apps/revolt-copper"
python3 -B "$here/full/run.py" "$run/env" "$run/second" "$apps/revolt-copper" "$apps/gpi2"
python3 -B "$here/full/report.py" "$run" "$run/first" "$run/second"
cmp "$run/parity.csv" "$here/full/parity.csv"
# Compare timings with integrated.csv. Wall times will vary.
```
