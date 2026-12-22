# CPU Pyramid propagation

[Issue #461](https://github.com/DarrylGamroth/AdaptiveOpticsSim.jl/issues/461)
targets the transform of the padded second axis. On 24-point Float32
Pyramid exposures with 240² and 512² pupils, Julia's sampling profiler
attributed 385 of 1,260 and 469 of 2,183 samples to the second forward
axis. The inverse including detection took 705 and 1,080 samples.
These profiles use circular pupils to isolate propagation.

The first axis already skips unlit columns. Each tile gathers 32
frequencies from those columns, pads the other samples with zeros,
transforms the contiguous second axis, multiplies by the original
sampled mask and immediately runs the inverse along that axis.
The work buffer costs 240 KiB at 960² and 512 KiB at 2048² plus FFTW
plan storage. The mask changes physical storage order without conjugation
or changing its logical axes. A trial with two one-dimensional mask
factors changed the sampled Float32 mask by 5.5 × 10⁻⁵ and 1.1 × 10⁻⁴
in relative norm, so these runs retain every mask sample.

Selection on preparation requires a centered dense Float32 pupil, a
single-threaded native FFTW provider and a grid side divisible by 32
from 512 to 2048 with at least twofold padding. Other plans use the
existing path. The tile is private to each workspace. The full focal
spectrum remains available through the separate modulation diagnostic.

## Measurements

Times are warmed medians in ms on a Ryzen 9 9950X3D, CPUs 8–15.
The host is shared. Results exclude compilation and preparation,
including FFTW plan search. There is no live transport, controller,
reconstruction, pacing or GPU workload in these runs.

| Workload | Grid | AOS 052b7c4c | Tiled | Relative rate error |
| --- | ---: | ---: | ---: | ---: |
| GPI2 production frame | 960² | 96.23 | 71.96 | 1.02 × 10⁻⁷ |
| STARLITE camera | 2048² | 746.66 | 580.57 | ≤ 8.41 × 10⁻⁸ |

Each warmed call allocated zero Julia heap bytes. The GPI2 detector
frame matched exactly. STARLITE relative integrated flux error was at
most 2.18 × 10⁻⁸. A separate GPI2 run overlapping Julia compilation
took 97.48 ms. It is excluded from the timing comparison.

GPI2 uses [the existing replay](../2026-12-22-gpi2/README.md) with
changing mirror commands. The frame metric is the median of three
12-frame medians. It includes atmosphere, optics and detector. The
seventh photon-rate map and UInt16 frame are compared after checking
reset. STARLITE uses the segmented pupil of the SCAO study. Its metric
covers OPD staging through photon rates for three frozen-flow residuals
after a common mirror fit, repeated five times. Atmosphere and mirror
preparation are outside this camera timing.
Relative errors compare photon-rate maps at matching samples using the
Euclidean norm. Tests also check normalized complex fields, intensity and
energy against a full ComplexF64 transform with an asymmetric input and
rotated mask.

## Reproduction

Use Julia 1.13.5, FFTW.jl 1.10.0, PipeWireAORTC 0.10.0,
AdaptiveOpticsSimPipeWireHIL 0.6.2, YAML and the gpi2 project from
[adaptive-optics-simulations 41a768d](https://github.com/DarrylGamroth/adaptive-optics-simulations/tree/41a768d).
Develop AOC 8ab9395, Proper 68169ce and the corresponding AOS revision
in separate temporary environments. Set the PipeWire prefix as for the
GPI2 replay. From this directory, run the same scripts against both
environments, keeping reference files in a private temporary directory.

```bash
export JULIA_NUM_THREADS=1 JULIA_KA_CPU_THREADS=1 OPENBLAS_NUM_THREADS=1
export CUDA_VISIBLE_DEVICES=""
work=$(mktemp -d)
sed 's/^for mode in .*/for mode in ("production",)/' \
    ../2026-12-22-gpi2/replay.jl >"$work/gpi.jl"
mode=record
for env in "$baseline" "$candidate"; do
    j=(taskset -c 8-15 julia --startup-file=no --project="$env")
    "${j[@]}" "$work/gpi.jl" cpu "$simulations" "$work" "$mode"
    "${j[@]}" starlite.jl "$simulations" "$work/star" "$mode"
    mode=compare
done
```
