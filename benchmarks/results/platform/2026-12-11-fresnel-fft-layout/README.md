# Transposed Fresnel FFTs on AMDGPU

The [pyramid sensor and Fresnel propagator](../../../../src/backends/fft_transpose.jl)
now share a tiled transpose between two contiguous one-axis FFTs. The
[Fresnel drift](../../../../src/optics/propagation.jl) computes
IFFT(FFT(U) ⊙ H). In the transposed spectrum it reads H in (fᵧ, fₓ)
order without conjugation, then returns the field to (x, y). The inverse
applies one factor of 1/(nₓnᵧ) after the last axis. The CPU reference keeps
its native 2-D FFT. On AMDGPU, preparation selects the transposed layout
only when both native plans require a full plane of scratch or more and
the one-axis plans require none.

## Device work

| Captured graph | Padded side | Dispatches per frame | Fresnel transposes per frame | All Fresnel drifts, ms | Resident FFT bytes saved |
| --- | ---: | ---: | ---: | ---: | ---: |
| Classic, padding 2 | 960 | 68 → 60 | 16 → 8 | 10.62 → 9.44 | 8,354,816 |
| Classic, padding 5 | 2400 | 68 → 60 | 16 → 8 | 64.40 → 53.80 | 46,080,000 |
| GPI2, padding 2 | 480 | 61 → 57 | 8 → 4 | 1.10 → 0.97 | 1,843,200 |

[ROCprofiler](traces.csv) recorded four marked frames per graph and
layout. Drift time is the median of the summed device durations for
the axis FFTs, transposes, transfer multiplies and inverse scales. Each
nonzero drift kept four axis FFTs, one transfer multiply and one scale.
Every marked frame had one graph submission, one completion wait and
no host/device copies. The two pyramid sensor transposes remained in
each GPI2 frame. The separate [storage measurements](storage.csv) count
the prepared Fresnel plans' actual work buffers and the explicit
transposed spectrum. They exclude the shared field, transfer functions
and the rest of the graph.

## Warmed full-frame timing

Each fresh process ran 16 warmup frames, two allocation warmups, a
128-frame allocation window and 64 individually timed, completed frames
per graph. Runs alternated native, transposed, transposed, native. The
table gives paired median frame times on the same shared integrated GPU.
The [per-run measurements](performance.csv) also give p95 and allocations.

| Graph | First pair, native → transposed (ms) | Reverse pair, native → transposed (ms) |
| --- | ---: | ---: |
| Classic, padding 2 | 21.79 → 20.78 | 21.66 → 20.19 |
| Classic, padding 5 | 84.92 → 72.49 | 82.66 → 70.50 |
| GPI2, padding 2 | 49.12 → 50.74 | 49.05 → 49.44 |

Classic's full-frame median fell by 4.6–6.8% at padding 2 and by
14.6–14.7% at padding 5. GPI2 took 0.8–3.3% longer in the two process
pairs even though the traced drifts saved 0.13 ms. Its complete frame
takes about 50 ms.

A [same-process GPI2 control](gpi-interleaved.csv) kept one captured graph
of each layout resident. After warming both for 16 frames, it alternated
16-frame blocks in the order A–B–B–A–B–A–A–B for three cycles (192
measured frames per layout). Only the Fresnel matrix layout was forced.
The median of the block medians was 49.75 ms native and 49.56 ms
transposed, a 0.37% reduction. The traces establish less drift work.
The full-frame timing difference is small enough to change sign between
these two measurement designs.

All twelve 128-frame windows recorded zero device allocations. Five
windows recorded zero host bytes and seven recorded 112 host bytes in
seven allocations. Both layouts exhibited those intermittent allocations.

## Numerical checks

Both layouts used the same 13 CPU-generated phase screens, including the
low-frequency companions in Classic. At frames 1, 6 and 12 we compared
the complex pupil field reconstructed as amplitude × cispi(2 OPD / λ),
the sensor's photon-rate image, pupil power and total photon rate with
the current CPU replay. The [relative errors](parity.csv) stayed within
the established 5 × 10⁻⁴ L2 and 5 × 10⁻⁵ integrated-power limits.
Across the three graphs, maximum errors with the transposed layout were
4.96 × 10⁻⁶ for the field, 2.26 × 10⁻⁶ for the image, 7.85 × 10⁻⁷ for
pupil power and 7.75 × 10⁻⁷ for total photon rate, rounded up.

Reset and replay reproduced the first field, rate and camera frame exactly
within each backend. All nine sampled [noisy camera frames](camera.csv)
were bit-for-bit identical between the native and transposed AMDGPU
runs, including Classic's Float32 frame and GPI2's UInt16 frame.
CPU and GPU use different detector noise streams. Their noisy realizations
differed by 10.8–12.8% in relative L2 with either layout. The photon-rate
image above is the deterministic cross-backend comparison.

The [layout tests](../../../../test/amdgpu/fresnel_fft.jl) force both FFT
layouts through asymmetric complex masks at sides 7, 35 and 480, with
Float32 and Float64 and amplitudes spanning 2⁻⁸⁰ to 2⁸⁰ and 2⁻⁶⁰⁰ to
2⁶⁰⁰ respectively. This distinguishes an axis swap or conjugation that a
symmetric physical Fresnel transfer could hide. The AMDGPU run passed 78
layout assertions, 16 analytical plane-wave assertions, 314 atmospheric
checks and three pyramid masked-FFT checks. CPU coverage included optics,
layered atmosphere, graph execution, pyramid sensing, workspace ownership,
the KernelAbstractions CPU matrix and package quality.

## Reproduction

The production declarations came from `adaptive-optics-simulations` at
`321af0da7231597ce1a279a67e7607f76213a5e4`. Classic used a 480² pupil,
Fourier pixel integration and five altitudes at 0, 1, 5, 10 and 12 km
at 800 nm. GPI2 used its 240² pupil, 24-point modulation and three
altitudes at 0, 4.5 and 10 km at 750 nm. Both used seed 1 and zero mirror
commands. AOS baseline was `4f921e40e5c89289708b4599198660c8a77e6df9`.
Julia 1.13.4, KernelAbstractions 0.10.1, AMDGPU.jl 2.9.2, ROCm 7.2.1,
Ryzen 7 6800H with Radeon 680M and `HSA_OVERRIDE_GFX_VERSION=10.3.0`.
Julia, BLAS and the host FFT provider each used one thread. GPU scalar
indexing was disabled. No CUDA execution was performed.

The sibling local archive `aos-fresnel-layout-20261211-gsKsr0` retains
the replay and analysis scripts, frozen baseline, patch, resolved Julia
environments, phase screens, reference products, raw per-frame timings,
test logs and ROCprofiler records. From the package root, with `D` set
to that archive, the following commands repeat one CPU oracle and one
candidate run. Results are written to the archive.

```sh
bash "$D/job.sh" oracle-repeat cpu before "$D/replay.jl" cpu measure
bash "$D/job.sh" repeat amd candidate "$D/replay.jl" amd measure repeat
```
