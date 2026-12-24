# CPU Pyramid register transpose

[Issue #505](https://github.com/DarrylGamroth/AdaptiveOpticsSim.jl/issues/505).
The baseline is AOS 0.4.24 at 92f57c27. The candidate uses an 8 × 8
register transpose after the masked inverse. The original two-frequency
gather stays in place. FFT signs, plans, mask samples, accumulation and
the scratch budget are unchanged. The CPU tuning key advances to v11
so worker choices can be measured again.

## Complete optical steps

Times in ms pool [run A](a.csv) and [run B](b.csv). The p95 uses linear
interpolation. All 1,000 pairs matched exactly for OPD, native Pyramid
intensity, binned photon rate and detector pixels. Both sides allocated
zero Julia heap bytes during every timed step.

| Plant | Pairs | Final width | Median old → new | Change | p95 old → new | Faster pairs |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| STARLITE S711 | 200 | 16 | 83.085 → 82.297 | −0.95% | 85.068 → 84.831 | 143 |
| GPI2 | 400 | 64 | 16.366 → 16.048 | −1.95% | 18.187 → 17.598 | 267 |
| REVOLT Copper | 400 | 16 | 24.628 → 24.645 | +0.07% | 25.885 → 25.528 | 194 |

| Plant | Median change A / B | p95 change A / B (ms) | Maximum old → new (ms) |
| --- | ---: | ---: | ---: |
| STARLITE | −1.25% / −0.06% | −1.688 / −0.110 | 102.290 → 92.907 |
| GPI2 | −2.28% / −1.70% | −0.328 / −0.591 | 37.674 → 41.554 |
| Copper | −0.22% / +0.42% | −1.045 / +0.215 | 74.590 → 60.037 |

GPI2 showed the most consistent benefit. STARLITE's improvement was
smaller in the repeat. Copper's median was essentially unchanged and
its p95 moved in both directions. No samples were discarded. These
synchronous timings include changing commands through camera readout
and exclude preparation, transport, feedback and result comparison.
They do not measure fixed-rate deadlines.

## Why only the return transpose changed

For eight concurrent masked transforms, 28 randomized rounds compared
the previous implementation, an 8 × 8 register gather and both register
transposes. The pilot used separate destinations and synthetic ComplexF32
fields. Median times in ms were 13.702 / 13.402 / 14.570 at 2048²,
3.172 / 3.174 / 3.242 at 960² and 3.593 / 3.605 / 3.563 at 1024².
Streaming stores also slowed all three sizes in a separate trial. The
operator results alone were insufficient to choose a default.

Two preliminary graph sweeps with fixed buffers per variant gave
inconsistent rankings for the gather. In the [rotating pilot](blocks.csv),
four independent simulations exchanged implementations every step.
The table gives median step times in ms after 12 warmups. The fourth
variant also reads the active pupil eight frequencies at a time and
writes a transposed 8 × 8 block into the cleared FFT tile. All three
pupil widths divide evenly into blocks of eight. This prototype only
covered complete blocks.

| Plant | Steps | Original | Return 8 × 8 | Return 4 × 4 | Both 8 × 8 |
| --- | ---: | ---: | ---: | ---: | ---: |
| STARLITE | 64 | 83.289 | 82.768 | 83.379 | 83.585 |
| GPI2 | 128 | 16.557 | 16.249 | 16.821 | 16.170 |
| Copper | 128 | 24.639 | 24.791 | 25.054 | 25.493 |

Adding the blocked gather to the 8 × 8 return cost more on STARLITE
and Copper than it saved on GPI2. Retaining the existing gather also
keeps arbitrary pupil offsets and short final groups. The return uses
only whole blocks by construction. On this host Julia's native code for
the new transpose contained eight 512-bit loads, lane unpack and shuffle
instructions and eight 512-bit stores per block. Only compile-time lane
indices are provided to LLVM. No processor-specific intrinsic is used.

An additional sweep compared all 1,460 tile positions across the 49
eligible grid sizes (512 through 2048 in steps of 32) with an independent
permutation of random 64-bit words. Every position was bit-exact and
allocated zero bytes after warmup. The focused bit-pattern test passed
with bounds checking for Julia targets generic, haswell and native on
the same x86-64 host. Timings are for native code only.

## Reproduction

Linux rtc 6.12.122+deb13-amd64, Ryzen 9 9950X3D, CPUs 8–15, eight Julia
workers, Julia 1.13.5, single-threaded native FFTW and BLAS, HIL 0.6.3
and Proper 0.4.11. From the [simulations checkout](https://github.com/DarrylGamroth/adaptive-optics-simulations/tree/6a2560acb7cb6fc0ef07cd424a19a96c4140e4e3)
use a copy of the GPI2 project with this AOS checkout developed and
the installed PipeWireAO artifact prefix. Set `results` to this directory,
`project` to the copied environment and `out` to a fresh directory.

```sh
for run in a b; do
    plants="starlite gpi2 copper"
    if [ "$run" = b ]; then plants="copper gpi2 starlite"; fi
    taskset -c 8-15 env CUDA_VISIBLE_DEVICES='' ROCR_VISIBLE_DEVICES='' HIP_VISIBLE_DEVICES='' \
        OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_KA_CPU_THREADS=1 \
        julia --startup-file=no -t 8,0 --project="$project" "$results/paired.jl" \
        "$out/$run.csv" "$out" $plants
done
```

[The driver](paired.jl) embeds the previous masked axis. It switches
only between joined exposures. Both simulations share measured FFTW
wisdom and one tuning decision per plant. The reported runs reused
choices and wisdom from the original pilot before the cache key update.
A fresh directory tunes on the reference and may choose different
widths. Each simulation warms for 16 steps. Within every four pairs
the driver balances both execution order and which simulation owns
the reference buffers. Each pair advances both plants once at the
same sequence number.
