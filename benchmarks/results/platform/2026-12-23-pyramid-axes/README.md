# CPU Pyramid FFT axes

## Final inverse

[Issue #488](https://github.com/DarrylGamroth/AdaptiveOpticsSim.jl/issues/488)
compares the in-place inverse from 9a0ef96a to a separate FFTW output
using the existing tile. In the [pipeline replay](../2026-12-23-cpu-pipelines/replay.jl)
the baseline Julia CPU profiles attributed 132, 231 and 1,976 samples to the
last FFT call for GPI2, Copper and STARLITE. The corresponding counts for
the entire masked axis were 69, 206 and 2,709. These are inclusive samples
from different workloads. FFTW native frames and simultaneous workers
make them unsuitable for estimating time fractions.

In a single-worker pilot, the median final inverse plus detection time per
tilt fell from 735 to 654 µs at 960², 643 to 551 µs at 1024² and 4,289
to 3,729 µs at 2048² (14 repetitions, 32 columns). Each worker now writes
successive inverse blocks into the same 240, 256 or 512 KiB tile. This
avoids writing the full complex plane for a rate-only stage. FFTW can
also choose a different plan. These measurements do not separate the
two effects. Preparation adds one measured plan per workspace. There
are no extra optical arrays.

## Complete simulator replays

[Paired replay](paired.jl) uses the [simulations driver at 6a2560a](https://github.com/DarrylGamroth/adaptive-optics-simulations/blob/6a2560acb7cb6fc0ef07cd424a19a96c4140e4e3/benchmarks/cpu-pipelines/measure.jl)
with independent simulations and matched changing commands. The reference
runs the original final inverse in the benchmark process. Both sides use
the same measured FFTW wisdom. Each pair runs the same model step in
alternating order. Times include atmosphere, mirror, optical propagation
and camera production. They exclude setup, compilation, comparison,
control, transport and pacing.

Two fresh processes reversed the plant order. After 12 warmups per side,
each measured 80 pairs for GPI2 and Copper and 32 for STARLITE. Results
below pool the [first](inverse-a.csv) and [second](inverse-b.csv) samples
for each model. The p95 is an empirical quantile on a shared host.

| Plant | Workers | Median ms before → after | p95 ms before → after | Faster pairs |
| --- | ---: | ---: | ---: | ---: |
| STARLITE S711 | 6 | 135.601 → 121.225 | 144.645 → 130.109 | 64/64 |
| GPI2 production | 8 | 24.425 → 21.165 | 27.506 → 22.861 | 159/160 |
| REVOLT Copper | 8 | 40.804 → 34.908 | 46.313 → 38.969 | 156/160 |

Median reductions in the separate processes were 10.7% and 10.5%,
13.2% and 13.4%, and 13.9% and 14.7%, respectively. All steps allocated
zero Julia heap bytes. Pupil OPD matched exactly. Both GPI2 and Copper
matched in photon rate and camera output. For STARLITE the maximum
relative rate 2-norm error was 6.47 × 10⁻⁸ and the largest relative
integrated flux difference was 3.75 × 10⁻⁹. In the first run 13 pixel
samples changed by one count, at most two per image. In the second run
all samples matched. FFTW can select different out-of-place plans in
fresh processes. Independent ComplexF64 tests check the normalized
field, asymmetric mask orientation, energy and ordered accumulation.

## Reproduction

Linux x86_64, Ryzen 9 9950X3D, Julia 1.13.5, FFTW.jl 1.10.0,
AOC 0.18.9, HIL 0.6.3, Proper 0.4.9 and PipeWireAORTC 0.10.1.
Use the simulations gpi2 project in a temporary directory with this AOS
checkout developed. Follow the [pipeline instructions](../2026-12-23-cpu-pipelines/README.md)
for the PipeWireAO prefix. Run the following from the simulations checkout
with a fresh working directory. The dash fills the unused SPIDERS path.
The worker budget is 256 MiB and FFTW uses one thread per worker.

~~~bash
export CUDA_VISIBLE_DEVICES='' HIP_VISIBLE_DEVICES='' ROCR_VISIBLE_DEVICES=''
export JULIA_NUM_THREADS=8,0 JULIA_KA_CPU_THREADS=1 OPENBLAS_MAIN_FREE=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
root="$aos/benchmarks/results/platform"
j=(taskset -c 8-15 julia --startup-file=no --project="$project")
"${j[@]}" "$root/2026-12-23-cpu-pipelines/replay.jl" \
    "$work/profile" "$work/wisdom" - gpi2 copper starlite
driver="$root/2026-12-23-pyramid-axes/paired.jl"
"${j[@]}" "$driver" "$work/a.csv" "$work/wisdom" starlite gpi2 copper
"${j[@]}" "$driver" "$work/b.csv" "$work/wisdom" copper gpi2 starlite
~~~
