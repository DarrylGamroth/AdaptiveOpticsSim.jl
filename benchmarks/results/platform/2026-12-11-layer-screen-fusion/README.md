# Fused Fresnel screen sampling on AMDGPU

The [layer kernel](../../../../src/atmosphere/layered_fresnel.jl) interpolates
the native screen and its optional low-frequency companion. It adds their
optical path differences in metres before evaluating one complex phasor.
The same kernel updates the unwrapped geometric OPD on the receiver crop.
The first layer initializes both products, even when altitude ordering puts
that layer at a nonzero offset in the screen list.

One Float32 plane disappears from each prepared GPU wave. The storage
reduction is 4 × (padding × pupil resolution)² bytes. The scalar CPU path
retains a separately rendered OPD plane.

## Device work

| Graph | Launches per step | Median screen time per step (ms) | Device storage saved |
| --- | ---: | ---: | ---: |
| Classic, padding 2 | 73 → 68 | 2.725 → 1.794 | 3,686,400 bytes |
| Classic, padding 5 | 73 → 68 | 17.504 → 10.959 | 23,040,000 bytes |
| GPI2, padding 2 | 64 → 61 | 0.372 → 0.274 | 921,600 bytes |

The separate interpolation launches disappeared. All 24 marked steps had
one completion wait and no host transfers. Each Classic frame retained
four Fresnel transfer multiplications and GPI2 retained two.

## Warmed frame time

Both pairs show the baseline and fused median in milliseconds. The
second pair ran in reverse order.

| Graph | First pair (ms) | Second pair (ms) |
| --- | ---: | ---: |
| Classic, padding 2 | 24.00 → 24.00 | 24.00 → 21.54 |
| Classic, padding 5 | 95.99 → 83.55 | 91.32 → 81.97 |
| GPI2, padding 2 | 55.48 → 50.85 | 51.84 → 51.87 |

Classic at padding 5 took 10–13% less time in both comparisons. The
other cases showed no consistent frame-time improvement. For GPI2 the
traced screen work saved about 0.10 ms per frame, much smaller than the
variation between runs.

All 12 allocation windows recorded zero device bytes. Each 128-step
Classic padding-5 window recorded 112 host bytes in seven allocations,
both before and after fusion. The first GPI2 baseline also recorded 112
host bytes. All other windows recorded zero host bytes.

## What limits frame time

The larger FFTs and transposes appear limited primarily by memory bandwidth
on this Radeon 680M. The [fused timelines](timeline.csv) show one HIP graph
launch per frame. The GPU spent little time between kernels. The time inside
the host launch call overlaps device execution, so adding it to kernel times
would double-count work.

| Graph | Frame covered by kernels | FFTs and transposes as a fraction of frame | FFT / transpose throughput (GB/s) | Copy (GB/s) |
| --- | ---: | ---: | ---: | ---: |
| Classic, padding 2 | 97.7% | 41.0% | 57.9 / 55.3 | 56.2 |
| Classic, padding 5 | 99.6% | 59.7% | 59.6 / 57.7 | 59.1 |
| GPI2, padding 2 | 97.5% | 70.3% | 59.9 / 59.4 | 59.9 |

The graph measurements are medians across four profiled frames. The copy
column comes from a separate throughput test. Kernel coverage uses all
nonoverlapping device intervals within each frame. For the FFT columns
we isolate the largest spatial grid in each graph. Classic uses 16 one-axis
FFTs and 16 transposes for atmospheric propagation. GPI2 uses four one-axis FFTs
and two transposes for its 960 × 960 × 24 pyramid modulation stack.
The remaining work includes the sensor in Classic and the atmosphere in GPI2.

Throughput counts one read and one write per ComplexF32 sample per pass
(16 bytes). It measures logical data movement. Caches and extra traffic
can change physical DRAM traffic. ROCprofiler reported no supported
hardware counters for gfx1035, so the bandwidth diagnosis is an inference.

The [same-size control](bandwidth.jl) uses HIP events over seven warmed
samples, alternating pass order. [Copy and arithmetic timings](bandwidth.csv)
show that raising the work from one to 64 fused multiply-adds per real and
imaginary component changed the median in-place time by less than 4%.
At 256 operations per component the pass took over twice as long. This
checks that the benchmark can expose a shift toward arithmetic cost.

A separate [screen-only control](screen-control.csv) replaced the phasor
with the nonphysical expression 1 + i (2 OPD / λ) in a diagnostic kernel.
It retained interpolation, complex multiplication and the same geometric
OPD, checked for exact equality. Both runs used the saved screen arrays,
fixed fractional offsets, no FFTs and nine alternating timing samples.
The control still took 80–99.4% of the production screen time. This result
includes any changes in compiler scheduling and register use. It gives
little reason to approximate the phase for speed. No control output entered
the image or parity results.

For Classic, a candidate experiment is to keep the spectrum transposed
across the Fresnel transfer, as the [pyramid path](../2026-12-09-gpi2/README.md)
already does across its mask. Two fewer transposes per drift would remove
eight full-grid passes, or 737,280,000 logical bytes at padding 5.
The savings depend on the FFT plans and workspace. This remains untested.

## Numerical checks

The Float32 production plant graphs used zero mirror commands and the same
13 phase screens generated on CPU with seed 1. Classic used a 480 × 480
pupil, layers at 0, 1, 5, 10 and 12 km with low-frequency completion, and
an 800 nm Shack–Hartmann sensor with Fourier pixel integration. GPI2 used
a 240 × 240 pupil, layers at 0, 4.5 and 10 km, and a 750 nm pyramid sensor.
The three-layer profile is an override of the GPI2 application settings.

[Frame comparisons](parity.csv) use frames 1, 6 and 12. Reconstruct the
pupil field as amplitude × exp(i 2π OPD / λ) in Float64 and compare it and
the pre-noise photon-rate image using ‖GPU − CPU‖₂ / ‖CPU‖₂. Power is the
sum of squared field magnitudes over the receiver. Flux is the sum of the
photon-rate image. Both scalar errors are absolute relative differences.
The table rounds maxima up to three significant figures.

| Maximum relative difference from CPU | Field | Pupil power | Image | Flux |
| --- | ---: | ---: | ---: | ---: |
| Classic, padding 2 | 7.60 × 10⁻⁷ | 3.25 × 10⁻⁷ | 4.78 × 10⁻⁷ | 3.46 × 10⁻⁷ |
| Classic, padding 5 | 4.95 × 10⁻⁶ | 8.05 × 10⁻⁷ | 2.26 × 10⁻⁶ | 7.93 × 10⁻⁷ |
| GPI2, padding 2 | 5.24 × 10⁻⁷ | 2.10 × 10⁻⁷ | 2.80 × 10⁻⁷ | 1.29 × 10⁻⁷ |

The baseline and candidate CPU replays produced identical screens, fields
and rates. On AMDGPU the sampled complex fields, rates and seeded camera
frames matched the original AMDGPU replay byte for byte. Each graph
reproduced its first field, image and camera frame after reset and restaging
the same screens. Noise streams differ across backends, so camera bytes
are compared only within a backend.

## Measurement method

[Complete-step timings](performance.csv) cover captured plant execution
through completion, including the detector. Setup, host staging, validation
reads, external controllers and profiling are excluded. Each process used
16 warmup steps, two allocation warmups, 128 steps for Julia and AMDGPU
allocation totals and 64 individually timed steps per graph. The run order
was baseline, fused, fused, baseline. These are observations on a shared
host with an integrated GPU.

[ROCprofiler traces](traces.csv) cover four separate warmed steps per
configuration. Screen time sums the device durations of interpolation and
phase multiplication within each marked step. It excludes the wind update,
Fresnel FFTs and receiver kernel.

The CPU suites covered `atmosphere`, `core-optics`, `algorithm-graphs`,
`execution-strategies`, `spatial-ao-residual`, `ka-cpu` and `quality`
(5,063 checks). AMDGPU passed 314 focused atmospheric checks and 16
plane-wave checks. These include Float32 and Float64, separate scalar and
kernel paths, wind, off-axis geometry, reversed altitude order, phase-branch
selection and periodic grids wider than a native screen.

## Reproduction

AOS baseline `128d23cba6581ef29c7aeaab6dc0e723a22796b8`, simulations
`321af0da7231597ce1a279a67e7607f76213a5e4`. Julia 1.13.4, AMDGPU.jl 2.9.2,
ROCm 7.2.1, Ryzen 7 6800H with Radeon 680M and
`HSA_OVERRIDE_GFX_VERSION=10.3.0`. One thread each for Julia, BLAS and
FFT execution. GPU scalar indexing was disabled. CUDA shares the kernel
and was left unexecuted.

The sibling local archive `aos-layer-fusion-20261211-ib4t4P` retains
the frozen baseline, candidate diff, resolved environments,
`job.sh`, `replay.jl`, `check_amd.jl`, `analyze.py`, `timeline.py`,
`screen-probe.jl`, CPU and GPU outputs, per-frame timings, test logs and
raw ROCprofiler records. Run `bandwidth.jl` with the AMDGPU benchmark
environment to repeat the independent throughput test.
