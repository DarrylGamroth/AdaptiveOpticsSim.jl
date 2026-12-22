# Padded 2048² Pyramid exposures on CUDA

[AOS #455](https://github.com/DarrylGamroth/AdaptiveOpticsSim.jl/issues/455)
targets a ComplexF32 field, 512² pupil, 2048² FFT and 24 modulation points.
The qualification uses geometry, default math mode and SM 8.6 with 5 MiB
L2 on a callback-capable CUDA stack. Explicit FFT tuning retains the
eight-point batch and its existing keys. Other profiles keep their defaults.

## Captured sensor replay

The [benchmark](../../../cuda/pyramid_2048.jl) alternates 33 warmed,
synchronized replays of each candidate with the native eight-point batch.
Each replay produces the photon rate map including binning. For accuracy
it overwrites the destination with NaNs before replay on a flat and two
asymmetric OPD maps. Error is the largest relative 2-norm difference
from native. The first row in each CSV uses ordinary preparation.
Subsequent rows force an FFT strategy and batch size in the benchmark process.

| Preparation | Native ms | Candidate ms | Owned MiB | Relative error |
| --- | ---: | ---: | ---: | ---: |
| [MathDx loaded](replay.csv), four tilts | 15.646 | 8.949 | 258 | 7.23 × 10⁻⁸ |
| [cuFFT alone](cufft.csv), four tilts | 15.626 | 11.586 | 226 | 7.36 × 10⁻⁸ |
| Forced cuFFTDx, eight tilts | 15.643 | 8.722 | 514 | 6.89 × 10⁻⁸ |

The native batch owns 270,532,704 bytes. The four-tilt cuFFTDx batch owns
270,532,768 bytes, including 64 bytes for load bindings. The packed columns
share the stack. Once the return transpose finishes, the inverse FFT reads
the stack and its callback writes real intensities into the consumed
spectrum. This saves 64 MiB at four tilts and 128 MiB at eight. Four tilts
cost 2.6% more replay time than eight with cuFFTDx while staying close to
native storage. Counts exclude opaque provider scratch, allocator overhead
and the rest of the camera. The timing excludes initial compilation and
plan preparation.

## Paired nonlinear tracking

[Tracking](tracking.jl) uses the segmented STARLITE pupil and compares native
eight-tilt optics with the new cuFFTDx default. The CPU computes atmosphere,
mirror and control on housekeeping cores. The RTX 3080 computes the optical
exposure and the same matrix-free reconstruction in both runs. Times include
transfers through command queuing and exclude scoring. We reverse the order
on the second seed. Each trajectory has 256 steps after initialization by a
single ideal phase fit. Statistics use steps 129–256 without detector noise.

| Seed | FFT | Median ms | p95 ms | Mean residual RMS (nm OPD) |
| --- | --- | ---: | ---: | ---: |
| 92102 | Native | 24.245 | 27.443 | 89.30886636 |
| 92102 | cuFFTDx | 17.618 | 18.977 | 89.30886672 |
| 92103 | Native | 24.243 | 27.687 | 94.48231392 |
| 92103 | cuFFTDx | 17.611 | 20.868 | 94.48231465 |

Elapsed time fell about 27% on each seed. On four independent atmospheric
inputs shared between the two cameras, the maximum relative rate error
was 6.64 × 10⁻⁸ or less. The extra digits above show numerical agreement
when changing the FFT and intensity summation order. They carry no
implication of physical accuracy or long-term controller stability.

## Reproduce

Use the [paired study environment](https://github.com/DarrylGamroth/adaptive-optics-simulations/tree/5bfcff752ce45162723f78b051fcad561aba30cd/benchmarks/starlite-elt-scao/reconstruction#reproduce)
with this AOS checkout in place of its earlier revision. The study uses
AdaptiveOpticsCalibration 8ab9395 and simulations 5bfcff75. Measurements used
Julia 1.13.5, CUDA.jl 6.6.0, MathDx 0.1.2 with libMathDx 0.5.0, NVIDIA
driver 620.70.10, runtime and compiler 13.5, and Ryzen 9 9950X3D.
Run from AOS with the study's disposable project in `$work`.

```bash
export JULIA_NUM_THREADS=1 JULIA_KA_CPU_THREADS=1 OPENBLAS_NUM_THREADS=1
j=(taskset -c 8-15 julia --startup-file=no --project="$work")
"${j[@]}" benchmarks/cuda/pyramid_2048.jl
"${j[@]}" benchmarks/cuda/pyramid_2048.jl --mathdx
"${j[@]}" benchmarks/results/platform/2026-12-22-pyramid-2048/tracking.jl \
    ../adaptive-optics-simulations
```
