# Rectangular pixel integration in captured camera graphs

The [instrument inventory](../2026-12-17-lazy-optics/README.md) identified
a second full-plane read between the Proper intensity write and detector
integration. In a captured camera with private, directly linked intensity
outputs, the producer now checks each value as it writes it. Each detector
retains its own status word, completion check and error reporting. Checking
the squared magnitude catches overflow of a finite amplitude. A check only
in the overlap loop would miss bad pixels outside the detector.

The CPU uses a vectorizable reduction over validity bits before writing any
output. Both implementations share the sum of input flux times the row
and column overlap fractions. The input row varies fastest. The order of
multiplications and additions is unchanged. Standalone integration, exposed
intensity outputs and stream execution keep independent validation.

## Measurement

[replay.jl](replay.jl) loads each named Float32 camera graph through the RTC
configuration loader. SPIDERS uses the supplied 102² pupil. CAL2 uses a unit
disk on its 240² entrance grid. The two inputs are a flat wavefront and
400 nm × (u − 0.4v) in normalized pupil coordinates. These are single camera
graphs, excluding input staging, readback, detector electronics and the RTC
loop. The CPU runs an ordinary stream graph. GPU timings include synchronization.

Each process warms the exact call before four measurement blocks. Each block
has four SPIDERS or one CAL2 full step, then in a separate series five CPU
or 24 GPU repetitions of the terminal stage. The latter measures the centered
intensity write through integration on the last tilted field. It uses its
own native capture on the same stream and excludes graph status readback.
Full steps include completion and status handling. Before and after ran
in separate processes on one host. With only four CAL2 full steps per case,
small differences in total frame time are inconclusive.

## Results

Both GPU backends captured both camera nodes before and after. The isolated
terminal capture went from four native graph nodes to three on every path.
The table gives median elapsed time and its change, with negative values
indicating shorter times.

| Backend | Path | Terminal µs before → after | Change | Full camera ms before → after | Change |
| --- | --- | ---: | ---: | ---: | ---: |
| CPU | SPIDERS LLOWFS | 2,993.447 → 1,464.839 | -51.1% | 209.107 → 177.285 | -15.2% |
| CPU | CAL2 SCC | 23,094.304 → 18,629.339 | -19.3% | 10,094.480 → 9,574.885 | -5.1% |
| CPU | CAL2 unfringed SCC | 21,537.527 → 17,790.738 | -17.4% | 9,861.359 → 9,630.656 | -2.3% |
| CPU | CAL2 LLOWFS | 39,785.479 → 31,908.356 | -19.8% | 14,391.319 → 12,548.188 | -12.8% |
| CUDA | SPIDERS LLOWFS | 41.192 → 34.314 | -16.7% | 1.759 → 1.752 | -0.4% |
| CUDA | CAL2 SCC | 235.376 → 178.625 | -24.1% | 58.264 → 58.187 | -0.1% |
| CUDA | CAL2 unfringed SCC | 235.726 → 178.685 | -24.2% | 59.879 → 58.198 | -2.8% |
| CUDA | CAL2 LLOWFS | 406.902 → 303.440 | -25.4% | 88.622 → 88.412 | -0.2% |
| AMDGPU | SPIDERS LLOWFS | 353.697 → 269.385 | -23.8% | 31.944 → 31.576 | -1.2% |
| AMDGPU | CAL2 SCC | 2,569.805 → 1,869.367 | -27.3% | 849.514 → 837.965 | -1.4% |
| AMDGPU | CAL2 unfringed SCC | 2,552.721 → 1,857.409 | -27.2% | 842.259 → 836.350 | -0.7% |
| AMDGPU | CAL2 LLOWFS | 4,986.826 → 3,751.291 | -24.8% | 1,291.049 → 1,270.363 | -1.6% |

The terminal stage improved consistently. It accounted for less than 1%
of each CAL2 frame before the change. Some whole-frame differences, especially
on CPU, exceed the entire cost of the old stage. They cannot be attributed to
the code change alone. The timing CSVs give nanoseconds per call and allocation
totals per block.

All 24 backend, camera and illumination combinations matched their own
baseline images exactly. After reset every detector was zero and replay
recovered the original flat frame. Poisoning the detector before the isolated
stage also recovered the tilted image. The maximum [errors against CPU](parity.csv)
were 1.061 × 10⁻⁵ in relative image norm and 1.001 × 10⁻⁵ in relative flux
on CUDA, and 2.581 × 10⁻⁶ and 2.583 × 10⁻⁶ on AMDGPU. Comparisons use
Float64 reductions. A 3 × 10⁻⁵ bound covers all samples. The baseline
comparisons were checked from the recorded metrics and the updated driver
also asserts the bound.

Each revision measured 28 full calls per backend, plus 80 CPU and 384 calls
per GPU in the isolated stage. All terminal blocks recorded zero host bytes
and zero device allocation calls. CPU and CUDA also recorded zero throughout
full replay. On the Radeon every full step recorded zero device allocations.
Two baseline steps and three updated steps each recorded 128 host bytes,
all coincident with an AMDGPU memory-statistics refresh. All other blocks
were zero. The [forced refresh experiment](../2026-12-17-lazy-optics/README.md#amdgpu-refresh-control)
reproduced that allocation independently with eager GC enabled.

## Traffic and sampling

Each prepared row or column table lists the source indices touched by
each detector interval. The product of the two unique index counts gives
the number of contributing cells. The product of table lengths counts
visits including reuse at pixel boundaries.

| Camera | Source → detector | Contributing cells | Cropped cells | Visits | GPU read removed |
| --- | --- | ---: | ---: | ---: | ---: |
| SPIDERS LLOWFS | 1024² → 256 × 320 | 249,873 | 798,703 | 616,356 | 4 MiB |
| CAL2 SCC, either path | 3072² → 256² | 134,689 | 9,302,495 | 386,884 | 36 MiB |
| CAL2 LLOWFS | 4096² → 224² | 81,225 | 16,695,991 | 258,064 | 64 MiB |

Read sizes are logical bytes from one Float32 validation scan. Cache
effects determine physical traffic. The producer still writes the full
plane so shared camera paths can publish it, and the integration stencil
still reuses intensities where neighboring detector pixels overlap.

## Reproduction

Compared local main `175881ec9041156b8d6387b55cd08ed0a28c98b2` with the
pixel integration changes in this checkout. The baseline came from Git
archive. Unrelated edits in REVIEW.md and an untracked FFT benchmark were
excluded. The simulation checkout was at
`63de4419a92e09246ae6fc34b3be38e4d4f11139` with unrelated local edits.
The selected camera definitions and generated optics were unchanged.

Julia 1.13.5, FFTW.jl 1.10.0, Proper.jl 0.4.7 at `9df4ed4b`,
PipeWireAORTC 0.9.1 and AdaptiveOpticsSimPipeWireHIL 0.6.1. The package
requires Julia 1.13, excluding the 1.10 LTS channel. Hardware was a Ryzen
7 6800H, RTX 3080 with CUDA.jl 6.6.0 and Radeon 680M with AMDGPU.jl 2.13.1
and local ROCm 7.2.1. Use an application environment with those dependencies,
YAML, FITSIO and the appropriate GPU package. Point AOS at the indicated
revision. Set the local PipeWire prefix as required by the application.

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_LOAD_PATH="@:@stdlib"
export HSA_OVERRIDE_GFX_VERSION=10.3.0 ROCM_PATH=/opt/rocm
unset GPU_MAX_HW_QUEUES
here=benchmarks/results/platform/2026-12-17-pixel-integration
work=$(mktemp -d)
sim=$(realpath ../adaptive-optics-simulations)
# Run before then after, in cpu, cu, amd order, sharing the reference directory.
# Set envdir to the corresponding Julia project for each call.
julia --startup-file=no --compiled-modules=existing --project="$envdir" \
    "$here/replay.jl" "$device" "$revision" "$sim" "$work"
```

## Focused regression checks

From the AOS root, with the corresponding application environment and
`julia --startup-file=no --compiled-modules=existing --project="$envdir"`,
run the relevant Julia includes below. Use a fresh process for each backend.

```julia
# CPU
include("test/proper/camera_pixels.jl")
check_camera_pixels(Array)
include("test/testsets/pixel_integration.jl")
include("test/proper/camera_graph.jl")
include("test/proper/shared_prefix.jl")
```

```julia
# CUDA
import CUDA
CUDA.allowscalar(false)
include("test/proper/camera_pixels.jl")
check_camera_pixels(CUDA.CuArray)
include("test/cuda_proper_runtime_opd.jl")
```

```julia
# AMDGPU
import AMDGPU
AMDGPU.allowscalar(false)
include("test/proper/camera_pixels.jl")
check_camera_pixels(AMDGPU.ROCArray)
include("test/amdgpu_pixel_integration.jl")
include("test/amdgpu_proper_runtime_opd.jl")
```

CPU passed 32 camera checks, 85 rectangular pixel checks, 52 camera
composition checks and 343 shared-prefix checks. The KernelAbstractions
CPU matrix passed 1,401 checks with `JULIA_LOAD_PATH="@:$app:@stdlib"
julia --startup-file=no --compiled-modules=existing --project=. test/runtests.jl ka-cpu`.
CUDA passed 421 checks including conditional exposure and detector commit.
AMDGPU passed 202 checks including invalid inputs and coordinated prefix
validation. The new Float32 and Float64 cases compare an observable raw
plane to the private path and check out-of-crop overflow, NaN, failure
sequencing and reset. A shared two-camera test overflows only the first
branch and checks that the second write preserves the first failure.
