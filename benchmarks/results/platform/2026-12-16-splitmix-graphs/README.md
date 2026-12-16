# SplitMix64 in the full SPIDERS and GPI2 simulation graphs

## Paired results

Wall time in milliseconds. [Per-step times and checksums](paired/) retain all samples, including the first baseline CUDA SPIDERS block with a 39.99 ms median.

| GPU | Simulation | Median before → after | p95 before → after | Maximum before → after |
| --- | --- | ---: | ---: | ---: |
| RTX 3080 | GPI2 | 3.891 → 3.907 | 3.918 → 4.083 | 4.159 → 4.117 |
| RTX 3080 | SPIDERS | 28.81 → 28.60 | 40.01 → 30.56 | 40.03 → 30.98 |
| Radeon 680M | GPI2 | 54.01 → 106.20 | 56.11 → 116.63 | 57.45 → 118.64 |
| Radeon 680M | SPIDERS | 492.32 → 946.98 | 570.52 → 1,007.63 | 576.50 → 1,007.89 |

On CUDA the GPI2 block deltas changed sign and five of six SPIDERS block medians differed by less than 3%. There is no convincing end-to-end speedup. Both Radeon workloads slowed substantially in this arrangement despite only one process issuing work at a time. SPIDERS had photon noise disabled. The isolated measurements below test whether that discrepancy persists when only one graph process holds GPU resources.

For each device all 42 products matched byte for byte across revisions, including intensity and flux, and reset reproduced the first pair. GPI2 captured 12 of 12 nodes. The three SPIDERS optical graphs and two detector graphs captured all six nodes across them. The full 192 GPI2 frames and 48 SPIDERS exposures per revision and device recorded zero GPU allocator calls. All CUDA blocks and all GPI2 blocks recorded zero Julia heap bytes. Five optimized Radeon SPIDERS blocks recorded 128 host bytes apiece. The [strict allocation check](check.py) reports this failure after checking all other metrics.

## Isolated Radeon results

The [single-process runs](isolated/) removed the apparent twofold slowdown. Only one revision held GPU resources at a time. The optimized run went first. Elapsed times are in milliseconds.

| Simulation | Median before → after | p95 before → after | Maximum before → after |
| --- | ---: | ---: | ---: |
| GPI2 | 49.93 → 49.96 | 51.13 → 51.41 | 53.24 → 53.05 |
| SPIDERS | 464.41 → 452.25 | 491.55 → 457.29 | 498.07 → 519.22 |

All 42 products matched the paired runs and each other. GPI2 was essentially unchanged. SPIDERS was 2.6% faster in this repeat with photon noise off. Run order, clock rates and other host activity were uncontrolled. The evidence supports using separate processes in sequence for Radeon performance comparisons. It does not identify the cause of the discrepancy or establish a speedup from the conversion in SPIDERS.

**The strict host allocation check failed on the Radeon.** With AMDGPU.jl 2.13.1 and eager GC enabled, nine of the 24 isolated blocks recorded 128 bytes each, exactly the nine blocks in which the memory statistics timestamp advanced. The other 15 blocks allocated zero bytes. All device counters stayed at zero. The [baseline](isolated/amdgpu-before.log) and [optimized](isolated/amdgpu-after.log) logs retain the timestamp-change flags for every timed block.

For both instruments on both revisions, forcing the statistics refresh twice during a separate eight-step probe reproduced 128 host bytes on each forced step. All 24 steps without a refresh allocated zero bytes. This agrees with the [previous allocator trace](../2026-12-15-radeon-memory/README.md) of AMDGPU's eager GC memory queries. The paired run did not record refresh timestamps, so its five 128-byte events cannot be attributed individually. No package preferences or GC policy changed.

## Workloads

The question is how much the faster Float32 random conversion affects one completed simulation step or exposure. The [detector microbenchmark](../2026-12-16-splitmix-detector/README.md) isolates sampling. This run includes the optics, evolving source, detector response and synchronization. The runs omit transport, an external controller, pacing and startup.

- GPI2 uses the generated optical-reference graph. A step includes moving turbulence, mirror and tip-tilt composition, the science relay, modulated pyramid, EMCCD with noise and final frame layout. The checks compare the complex relay field, science intensity, photon rate, detector output, formatted frame and pupil OPD at steps 1, 2 and the last timed step. Reset must reproduce both initial steps exactly.
- SPIDERS uses the fitted main beam without ghosts. It includes the CPU clocked residual and DM, three optical branches (LLOWFS and both SCC chop phases), exposure integration and both InGaAs responses. Five midpoint samples span each 10 ms exposure. Photon noise is disabled in both supplied camera configurations. This is a control for the cost of the rest of the graph. The checks compare four emitted images, ten pupil maps and ten mirror maps during two exposures with command changes at 4 and 10 ms. They check timestamps, frame order, chop phases, command adoption and exact reset before and after timing.

Capture counts are AOS graph nodes, including the retained alternate SCC branch. They exclude the clocked CPU source. These counts establish graph capture at the AOS interface. They do not measure native kernel launches. Hashes cover raw array bytes and comparisons are between revisions on the same backend. A changed stochastic sequence would fail the comparison even with similar total flux.

## Protocol

The [driver](paired.py) starts four Julia processes, one per revision and backend. They prepare the graphs concurrently, then block on stdin. Only one process replays during a timing block. The driver reverses the order on alternating blocks. [Each process](run.jl) warms once, then runs an untimed block before every timed block. Six blocks contain 32 GPI2 steps or eight SPIDERS exposures each. Times are individual closed-loop wall times in ns. Each block also records Julia heap bytes and GPU allocator calls and bytes. Hashing, output checks, process coordination and file writes stay outside the samples. Medians, inclusive p95 and maxima describe these samples on a shared host. They cannot establish deadline compliance.

## Reproduction

AOS main in AdaptiveOpticsSim.jl at `5280f3da` and `85c4bad3`. The unrelated FFT-pairs directory was untracked. The sibling adaptive-optics-simulations checkout was at `63de4419` with existing local edits. Its generated files and instrument definitions were used in place. [Input hashes](inputs.sha256) identify the main configuration files. No instrument files changed during this work.

Julia 1.13.5, CUDA.jl 6.6.0 on GeForce RTX 3080 and AMDGPU.jl 2.13.1 on Radeon 680M with local ROCm and the gfx1030 override. Both used AOC 0.18.1, AdaptiveOpticsSimPipeWireHIL 0.6.1, PipeWireAORTC 0.9.1, PipeWireAO_jll 4.0.13+0, Proper 0.4.7 and KernelAbstractions 0.10.9. The Julia 1.13 minimum excludes the installed Julia 1.10 LTS.

Use a fresh writable directory for `run`. Prepare isolated Julia environments in its `cuda` and `amdgpu` subdirectories with the versions above, FITSIO, YAML, SHA, Statistics, LinearAlgebra, Test and TOML. Point AOS at the optimized checkout. Include only the selected GPU package in each environment. Use ROCm_Runtime's local preference on the Radeon. Copy each environment to `cuda-before` or `amdgpu-before` and change only the AOS path in the copies to the baseline checkout. Both source trees need src, ext, data, deps and Project.toml. Warm the package caches first and set PIPEWIREAO_PREFIX to the local PipeWireAO_jll artifact.

From the AOS root with the simulation checkout beside it, run the following commands.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_LOAD_PATH="@:@stdlib"
export HSA_OVERRIDE_GFX_VERSION=10.3.0 ROCM_PATH=/opt/rocm
here=benchmarks/results/platform/2026-12-16-splitmix-graphs
apps=$(realpath ../adaptive-optics-simulations)
(cd "$apps" && sha256sum -c -) < "$here/inputs.sha256"
taskset -c 2,4,6,8 python3 -B "$here/paired.py" "$run" "$apps" cuda amdgpu
python3 -B "$here/check.py" "$run"
```

For the single-process Radeon comparison run each revision to completion before starting the next. The isolated driver also writes a separate eight-step allocation probe per graph. It expires only the current process's AMDGPU statistics timestamp before steps 1 and 5. The timing series precedes this probe. The checker reports a failure on any nonzero timed allocation, including the periodic AMDGPU allocations.

```bash
mkdir -p "$run/isolated"
for revision in after before
do
    env="$run/amdgpu"
    if [ "$revision" = before ]; then env="$run/amdgpu-before"; fi
    out="$run/isolated/amdgpu-$revision"
    taskset -c 2,4,6,8 julia --startup-file=no --compiled-modules=existing \
        --project="$env" "$here/run.jl" amdgpu "$apps" "$out" isolated > "$out.log" 2>&1
    cmp "$out-checks.csv" "$run/amdgpu-$revision-checks.csv"
done
python3 -B "$here/check.py" "$run/isolated"
```
