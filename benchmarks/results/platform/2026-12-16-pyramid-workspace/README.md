# Pyramid batch selection and workspace ownership on Radeon 680M

This is a preparation refactor. The application graph, sampling, modulation order,
FFT arithmetic, callback thresholds and main-stack limits are unchanged. The
[selector](../../../../src/wfs/pyramid/batching.jl) chooses the divisor and asks
the backend for the layout before allocating the stack. The AMDGPU extension
uses the proposed shape for its rocFFT work-area queries. Actual plan handles
determine callback eligibility and the retained work-area sizes.

## Storage

Both configurations selected one transposed batch and the direct intensity
store. Sizes below are device payload bytes reported by the prepared owner.
The two views are already covered by the complex arrays above them.

| Payload | GPI2 | Copper |
| --- | ---: | ---: |
| Stack shape | 960 × 960 × 24 | 1024 × 1024 × 32 |
| Field stack | 176,947,200 | 268,435,456 |
| Transposed spectrum | 176,947,200 | 268,435,456 |
| Pupil phase | 460,800 | 1,843,200 |
| Operating weights | 96 | 128 |
| All retained rocFFT work areas | 0 | 0 |
| **Total** | **354,355,296** | **538,714,240** |
| Packed input view | 44,236,800 | 125,829,120 |
| Intensity view | 88,473,600 | 134,217,728 |

The default 256 MiB limit covers the main stack, with a minimum of one
plane. It does not bound total residency. The totals exclude the rest of
the sensor and graph, host tables, driver metadata, compiled code, allocator
rounding and transient storage during resize. Providers with opaque work
areas report unknown work and total bytes. Owned array bytes remain available.

## Paired regression check

The initial separate-process measurements below showed a GPI2 median
increase of 8.0%. The complex control shared the selector under test.
To isolate the effect on warmed replay, the [paired driver](paired.jl)
builds both versions of the direct intensity graph in the same process.
It reconstructs the `bce21210` preparation branch for these centered
ComplexF32 shapes, outside the 512² exception. That branch allocates
the main stack first and queries rocFFT using the stack. ES-02 queries
the shape first and allocates the phase and weights before the stack.
Both use the same production replay methods. This measures how preparation
affects the resulting captures. Separate builds and startup costs are
outside this comparison.

Each process builds a pair with the previous version first, releases it,
then builds a fresh pair in reverse order. Each graph runs two live frames
and 32 warmup steps. We alternate which graph runs first in each of 16
pairs of eight-frame blocks per build order. The paired change is the
median of 100 × (current block median / previous block median − 1).
The frame statistics include every synchronized step in the [first
process](paired.csv) and [repeat](repeat.csv).

| Graph | Process | Previous median / p95 / max (ms) | ES-02 median / p95 / max (ms) | Paired change | Slower pairs |
| --- | --- | ---: | ---: | ---: | ---: |
| GPI2 | First | 45.580 / 48.143 / 93.761 | 45.708 / 48.821 / 104.672 | +0.31% | 18/32 |
| GPI2 | Repeat | 43.172 / 45.556 / 47.522 | 43.350 / 45.120 / 46.656 | +0.06% | 18/32 |
| GPI2 | Both | 44.158 / 47.587 / 93.761 | 44.191 / 47.952 / 104.672 | +0.17% | 36/64 |
| Copper | First | 63.820 / 67.180 / 71.000 | 63.777 / 68.673 / 70.727 | −0.09% | 14/32 |
| Copper | Repeat | 63.294 / 67.446 / 73.486 | 63.300 / 66.834 / 70.419 | +0.37% | 19/32 |
| Copper | Both | 63.551 / 67.227 / 73.486 | 63.555 / 67.637 / 70.727 | +0.10% | 33/64 |

The 8% GPI2 slowdown did not reproduce. Even the previous preparation
varied by 2.41 ms between processes. The GPI2 paired change was +0.40%
when the previous graph was built first and −0.31% in reverse order.
The inclusive p95 increased on both graphs in the first process and
decreased on both in the repeat. Small costs remain possible, particularly
in the tail. These measurements support retaining ES-02 for consistent
workspace accounting and resize checks. They establish no speedup.

All 256 blocks sampled five compute queues owned by the benchmark, zero
other compute queues and no increase in the eviction counter within a
block. All 2,048 timed steps allocated zero device bytes. Eight previous
and five ES-02 blocks recorded 128 Julia host bytes each, always during
a memory-statistics refresh. All other blocks recorded zero host bytes.

The two preparations agreed on storage and capture inventory for each
graph. The direct intensity planes agreed exactly at the sampled steps.
In each process and build order, all 304 output digests matched the stored
reference. The four complex field digests are excluded because both
captures overwrite that scratch with intensity. Both graphs reproduced
their first two live frames after reset.

## Initial separate-process runs

Each fresh process prepared GPI2 then Copper. Each graph ran two live
frames and 32 warmup steps per path, followed by 16 pairs of eight
synchronized steps with alternating order. These are closed-loop replay
times on a shared host. The [block data](blocks.csv) retain every timed
step, host and device allocations, queue and clock samples. Pass 1 is the
baseline, pass 2 the first updated run and pass 3 the updated repeat.
The CPU graph test overlapped pass 2's GPI2 timing, so compare passes 1
and 3. No timing samples were trimmed.

| Graph | Pass | Production median / inclusive p95 / max (ms) | Complex control median (ms) | Second graph preparation (s) |
| --- | ---: | ---: | ---: | ---: |
| GPI2 | 1 | 41.254 / 43.292 / 45.792 | 42.715 | 0.994 |
| GPI2 | 2 | 43.727 / 46.161 / 59.078 | 45.451 | 1.078 |
| GPI2 | 3 | 44.541 / 46.819 / 54.611 | 45.699 | 1.114 |
| Copper | 1 | 61.558 / 65.958 / 79.093 | 65.573 | 0.613 |
| Copper | 2 | 65.842 / 71.927 / 127.155 | 69.631 | 0.544 |
| Copper | 3 | 62.029 / 65.438 / 67.341 | 65.775 | 0.852 |

Production medians increased 8.0% for GPI2 and 0.8% for Copper. The
complex controls increased 7.0% and 0.3%. Both use the same selector
within a revision. They check relative replay behavior but cannot isolate
a change common to both. The repeat sampled 12 ms of KFD eviction time in
one GPI2 production block. All blocks showed a single KFD client with five
compute queues. The measured launch inventories and selected layouts stayed
the same. These runs establish no speedup. Preparation includes the complete
second graph and capture after preparing the control, with one sample per
pass and graph. It is too variable to resolve the cost of the selector.

All 1,536 timed steps across both paths allocated zero device bytes. Of 96
production blocks, 89 recorded zero Julia host bytes. Seven recorded 128
bytes each during AMDGPU memory-statistics refreshes with eager GC enabled.
Two control blocks also recorded 128 bytes apiece.

## Correctness

The paired control forces the complex inverse in a second capture of the
same graph. Its complex planes give a reference for the direct store, and
the [independent ComplexF64 CPU calculation](../2026-12-16-rocfft-mask/reference.jl)
uses explicit padding and two-dimensional FFTW transforms. The three errors
are the maximum relative field norm across points, relative image norm and
absolute relative flux error.

| Graph | Field | Image | Flux | Logical nodes | HIP kernels |
| --- | ---: | ---: | ---: | ---: | ---: |
| GPI2 | 4.87 × 10⁻⁷ | 2.53 × 10⁻⁷ | 1.28 × 10⁻⁸ | 12 | 241 |
| Copper | 2.64 × 10⁻⁷ | 1.35 × 10⁻⁷ | 4.40 × 10⁻⁹ | 5 | 27 |

Both graphs changed the live pupil after the first frame and reproduced
the initial two output sets after reset. Every logical node was captured.
All 308 [reference digests](../2026-12-16-rocfft-mask/full/parity.csv)
matched, including the control's complex fields. The direct store also
matched the corresponding scaled squared magnitudes plane by plane.

## Reproduction

The baseline was local main at `bce21210` in
`/home/dgamroth/workspaces/codex/AdaptiveOpticsSim.jl`. The candidate is
the ES-02 change in the same checkout. An existing review draft and unrelated
FFT pair results were outside the measured implementation. The simulations
checkout was at `63de441` with local changes. Both applications matched the
[recorded input hashes](../2026-12-16-radeon-queues/inputs.sha256).
The same temporary offline project resolved local AOS 0.4.5 and Proper
0.4.7 (`9df4ed4`), PipeWireAORTC 0.9.0, AdaptiveOpticsSimPipeWireHIL 0.6.1,
AdaptiveOpticsCalibration 0.18.1, AMDGPU 2.13.1, KernelAbstractions 0.10.9
and FFTW 1.10.0. Julia 1.13.5 used local ROCm 7.2.1. The package excludes
Julia 1.10 LTS.

Use the [Radeon environment and affinity](../2026-12-16-radeon-queues/README.md#reproduction)
and the updated [intensity driver](../2026-12-16-pyramid-traffic/full.jl)
for both source revisions. Set `env` to the resolved project with the AOS
path dependency, `apps` to the simulations checkout and `run` to a fresh
scratch directory. Use `baseline` for the first checkout, then `candidate`
and `repeat` for the updated checkout. The report checks parity across
runs. Its printed paired reductions compare complex and direct execution
within the same revision. Compare the combined rows across passes for
the preparation refactor.

```bash
previous=benchmarks/results/platform/2026-12-16-rocfft-mask/full
python3 -B "$previous/run.py" "$env" "$run/$pass" --intensity "$apps/gpi2" "$apps/revolt-copper"
python3 -B "$previous/report.py" "$run" "$run/baseline" "$run/candidate" "$run/repeat"
cmp "$run/parity.csv" "$previous/parity.csv"
```

For the regression check use the ES-02 checkout and run this loop with the
same environment. The [report](report.py) also accepts the saved CSV files
and defaults to both when invoked without arguments.

```bash
here=benchmarks/results/platform/2026-12-16-pyramid-workspace
unset GPU_MAX_HW_QUEUES
for pass in paired repeat; do
    mkdir "$run/$pass"
    PYTHONPATH=benchmarks/results/platform/2026-12-16-radeon-queues python3 -B -c '
import os, sys
from pathlib import Path
from worker import record
record(sys.argv[2:], Path(sys.argv[1]), os.environ.copy())
' "$run/$pass" taskset -c 2,4,6,8 julia --startup-file=no --compiled-modules=existing \
        --project="$env" "$here/paired.jl" "$run/$pass" "$apps/gpi2" "$apps/revolt-copper"
done
python3 -B "$here/report.py" "$run/paired" "$run/repeat"
```

## Focused tests

Run the CPU selectors with the same single-thread environment. Use the resolved
benchmark environment for the YAML graph test and the hardware harness.

```bash
julia --startup-file=no --compiled-modules=existing --project=. \
    test/runtests.jl wfs-common wfs-pyramid-bi-o-edge ka-cpu
julia --startup-file=no --compiled-modules=existing --project="$env" \
    test/testsets/pyramid_field_graph.jl
julia --startup-file=no --compiled-modules=existing --project="$env" -e '
    import AMDGPU
    include("test/runtests_gpu_target_common.jl")
    B = Backends.AMDGPUBackendTag
    require_backend_target!(B)
    @testset "Pyramid AMDGPU" begin
        include("test/amdgpu/pyramid_fft.jl")
        run_pyramid_fft_checks(AMDGPU.ROCArray)
        run_captured_wfs_replay_smoke(B)
        run_optional_pyramid_fractional_shift_checks(B, AMDGPU.ROCArray)
        include("test/amdgpu/fresnel_fft.jl")
    end'
```

The three CPU selectors passed 2,890 checks and the separate CPU field-graph
suite passed 58. The final CPU common selector passed its 1,101 checks again
after adding view sizes. The final AMDGPU selection passed 221 checks. Tests include
a resize past the stack budget that leaves the revision and bindings intact,
a round trip to the original grid with a poisoned image, packed and unpadded
plans, native FFT work areas, live asymmetric masks, capture and reset.
CUDA was not run.
