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

## Complete simulator replays of the final inverse

[Paired replay](paired.jl) uses the [simulations driver at 6a2560a](https://github.com/DarrylGamroth/adaptive-optics-simulations/blob/6a2560acb7cb6fc0ef07cd424a19a96c4140e4e3/benchmarks/cpu-pipelines/measure.jl)
with independent simulations and matched changing commands. The reference
runs the original final inverse in the benchmark process. Both sides use
the same measured FFTW wisdom. Each pair runs the same model step in
alternating order. Times include atmosphere, mirror, optical propagation
and camera production. They exclude setup, compilation, comparison,
control, transport and pacing.

Two fresh processes used opposite plant orders. After 12 warmups per side,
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

## Masked second axis

[Issue #487](https://github.com/DarrylGamroth/AdaptiveOpticsSim.jl/issues/487)
uses bd92fba8 as its reference, including the separate final inverse
destination. A pilot compared 32 and 64 columns, paired input loads,
8 × 8 output transposes and separate FFT destinations for the masked
pass. Using a second scratch tile for the masked transforms produced
mixed results across grids. Reordering the copies alone with 32 columns
was slightly slower for STARLITE in a follow-up trial. We retained
paired loads and eight adjacent writes with 64 columns on divisible
grids and 32 elsewhere. The final inverse consumes the same tile width.
The transform signs, zero padding and mask samples are unchanged.

| Plant | Median ms before → after | p95 ms before → after | Faster pairs | Helper MiB before → after |
| --- | ---: | ---: | ---: | ---: |
| STARLITE S711 | 121.662 → 117.543 | 134.060 → 133.804 | 58/64 | 242.5 → 245 |
| GPI2 production | 21.614 → 21.045 | 25.848 → 23.252 | 116/160 | 75.47 → 77.11 |
| REVOLT Copper | 35.545 → 33.669 | 39.168 → 36.832 | 146/160 | 85.75 → 87.5 |

All 384 pairs in the [first](masked-a.csv) and [second](masked-b.csv)
processes matched in OPD, rates, integrated flux and camera values.
Median gains in separate processes ranged from 2.5 to 3.4% on STARLITE,
2.0 to 2.5% on GPI2 and 5.2 to 5.7% on Copper. The helper totals count
one complex plane, one intensity plane and one tile per helper. They
exclude the main worker and FFTW plan storage. Each worker, including
the caller, used an extra 512, 240 or 256 KiB respectively. A narrower
budget could change worker counts. The change invalidates saved CPU
worker choices.

## Combined replay

These [forward](both-a.csv) and [reverse](both-b.csv) runs directly
compare both original loops from 9a0ef96a against the new pair of loops.
The same harness, worker counts and optical inputs were used. Do not add
percentages from the separate comparisons. Host load, planning and
the choice of tile for the final inverse can affect the timings.

| Plant | Grid | Median ms before → after | p95 ms before → after | Faster pairs |
| --- | ---: | ---: | ---: | ---: |
| STARLITE S711 | 2048² | 129.613 → 111.050 | 131.095 → 112.230 | 64/64 |
| GPI2 production | 960² | 23.897 → 19.965 | 25.485 → 22.295 | 157/160 |
| REVOLT Copper | 1024² | 39.140 → 32.035 | 41.991 → 33.596 | 158/160 |

Median reductions across the two processes were 14.2–14.6%, 15.0–17.6%
and 18.0–18.3%, respectively. All warmed steps allocated zero Julia heap
bytes. Every OPD map matched. Across all 384 pairs the maximum relative
photon rate 2-norm error was 7.25 × 10⁻⁸ or less and the maximum relative
integrated flux difference was below 2.23 × 10⁻⁸.

The GPI2 products matched exactly. STARLITE had 13 changed pixel samples
in the second process, each by one count. The [Copper Float32 camera](https://github.com/DarrylGamroth/adaptive-optics-simulations/blob/6a2560acb7cb6fc0ef07cd424a19a96c4140e4e3/revolt-copper/simulation/definition.yaml#L110-L130)
has both photon and readout noise enabled. In each run a single sample
differed by 1.02394 frame units in pair 29. Those differences are in
detector products. The rate and flux checks use the optical maps before
detection.

## Reproduction

Linux x86_64, Ryzen 9 9950X3D, Julia 1.13.5, FFTW.jl 1.10.0,
AOC 0.18.9, HIL 0.6.3, Proper 0.4.9 and PipeWireAORTC 0.10.1.
Use the simulations gpi2 project in a temporary directory with this AOS
checkout developed. Follow the [pipeline instructions](../2026-12-23-cpu-pipelines/README.md)
for the PipeWireAO prefix. Run the following from the simulations checkout
with a fresh working directory. The dash fills the unused SPIDERS path.
The worker budget is 256 MiB and FFTW uses one thread per worker.
The inverse-only comparison keeps both tile widths at 32. The masked
comparison uses the separate inverse destination on both sides.
The combined comparison changes both stages together. Regenerating FFTW
wisdom can change the final rounding. The original baseline profiles used
the registered 0.4.20 environment for the first command.

~~~bash
export CUDA_VISIBLE_DEVICES='' HIP_VISIBLE_DEVICES='' ROCR_VISIBLE_DEVICES=''
export JULIA_NUM_THREADS=8,0 JULIA_KA_CPU_THREADS=1 OPENBLAS_MAIN_FREE=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
root="$aos/benchmarks/results/platform"
j=(taskset -c 8-15 julia --startup-file=no --project="$project")
"${j[@]}" "$root/2026-12-23-cpu-pipelines/replay.jl" \
    "$work/profile" "$work/wisdom" - gpi2 copper starlite
driver="$root/2026-12-23-pyramid-axes/paired.jl"
for mode in inverse masked both; do
    export COMPARE_AXIS="$mode"
    "${j[@]}" "$driver" "$work/$mode-a.csv" "$work/wisdom" starlite gpi2 copper
    "${j[@]}" "$driver" "$work/$mode-b.csv" "$work/wisdom" copper gpi2 starlite
done
~~~
