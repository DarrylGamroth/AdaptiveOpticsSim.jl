# CUDA memory and compute sensitivity in the SPIDERS cameras

**Prioritize memory traffic in propagation joins.** The 1024² FFTs
also show strong memory sensitivity. On the 512² grid, cuFFT performance
depends on both cache and memory traffic and how the FFT blocks
are scheduled. The results give little support for FP32 throughput
as the primary limit. We could not measure DRAM or L2 saturation
directly because the driver restricted performance counters.

## Results

The first column below changes only the camera's SM allocation, from
68 to 52. The next two keep it at 52 and compare a busy neighboring
16-SM partition with an idle one. Positive numbers mean more time.
The last column compares the two busy neighbors directly.
All percentages use the median [kernel times](kernels.csv).

| Work | 52 vs 68 SMs | With copy | With arithmetic | Copy vs arithmetic |
| --- | ---: | ---: | ---: | ---: |
| Copy control | +0.8% | +28.5% | +3.5% | +24.1% |
| Arithmetic control | +29.2% | +0.7% | +0.1% | +0.6% |
| LLOWFS 1024² joins | −2.4% | +31.7% | +4.3% | +26.3% |
| SCC 512² joins, fringed | +0.6% | +50.1% | +4.9% | +43.2% |
| SCC 512² joins, unfringed | +0.4% | +52.3% | +4.6% | +45.6% |
| LLOWFS 1024² FFTs | +7.1% | +25.4% | +5.1% | +19.3% |
| SCC 512² FFTs, fringed | +12.5% | +18.3% | +1.4% | +16.6% |
| SCC 512² FFTs, unfringed | +14.4% | +15.9% | +1.5% | +14.3% |

The joins track the streaming control near the full GPU allocation.
At 36 SMs the low-order joins took only 0.8% longer than at 68,
while the two SCC join totals increased by 22–24%. With fewer SMs,
the number of concurrent memory requests can also fall. A slowdown
under SM restriction alone does not establish an arithmetic bottleneck.

### Why the FFTs behave differently

The trace showed a sharp change in the first cuFFT stage near 64 SMs.
These are summed microseconds per camera evaluation. The 512² rows
use the unfringed camera to exclude two-plane branch transforms.

| cuFFT stage | Grid blocks | 68 SMs | 64 SMs | 60 SMs | 64 → 60 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1024² regular | 128 | 571.3 | 570.6 | 659.5 | +15.6% |
| 1024² vector | 1,024 | 418.0 | 422.5 | 419.2 | −0.8% |
| 512² regular | 64 | 544.9 | 549.2 | 677.9 | +23.4% |
| 512² vector | 512 | 501.8 | 501.9 | 514.9 | +2.6% |

The 1024² regular kernel requests 64 KiB shared memory per block.
The GPU provides 100 KiB per SM, so at most one such block can be
resident per SM. For 128 blocks, the minimum number of scheduling
waves goes from two at 64 SMs to three at 60. The 512² regular kernel
has 64 blocks of 512 threads with 32 KiB shared memory each. At 60 SMs
some SMs must service more than one block. Its resource demands allow
multiple resident blocks. These observations are consistent with
scheduling sensitivity. They do not identify a specific stall reason.

An independent check on scale comes from the two FFT passes. Assuming
one complete complex Float32 read and write per pass, the 20 transforms
in the 1024² camera move 671 MB of logical field data in 989 µs, about
678 GB/s. The streaming control achieved 685 GB/s. The 120 transforms
in the unfringed 512² camera imply 962 GB/s, above the device's nominal
760 GB/s DRAM limit. A 512² plane is 2 MiB and its input and output
could fit in the 5 MiB L2. Logical field traffic cannot be interpreted
as a DRAM counter. Confirm the cache and memory split before changing
FFT plans or storage layouts.

The next generic experiment is to reduce coefficient reads in joins
while keeping the same inputs, sampling and phase order. The previous
[axis reconstruction experiment](../2026-12-14-prepared-optics/README.md#should-phase-tables-or-fft-ordering-change)
saved storage and helped the low-order camera but showed only a small
whole-exposure gain. Keep that choice experimental.

## How we tested resource sensitivity

We used [CUDA green contexts](https://docs.nvidia.com/cuda/cuda-programming-guide/04-special-topics/green-contexts.html)
to change the number of streaming multiprocessors (SMs) available to a
camera inside the benchmark process. The [driver experiment](scaling.jl)
walks each original CUDA graph in dependency order, rejects branches and
recaptures the actual kernel arguments, launch geometry and clears on a
partitioned stream. Changing the launch stream of an existing graph would
leave its execution resources unchanged. This is a measurement tool for
these three single-stream camera graphs. It changes no AOS runtime policy.

The workload is one warmed camera evaluation on the second matched
pupil and mirror probe. The LLOWFS camera uses 67 kernels. The fringed
and unfringed SCC graphs each use 448 kernels. Each configuration must
overwrite a poisoned output and reproduce its original native CUDA image
exactly, before and after replay. The [CPU comparisons](../2026-12-14-prepared-optics/README.md#correctness-and-allocations)
establish the numerical baseline.

Two controls use the same execution and timing path. One copies 64 MiB
between independent device buffers. The other runs four independent chains
of 256 FP32 fused multiply-adds per thread over 1,048,576 threads. We
also held the camera at 52 SMs and ran either control on the other 16 SMs.
The partitions share the GPU memory system. A competing copy stresses
shared bandwidth and cache capacity. The arithmetic workload also consumes
some memory bandwidth and can change power demand. Neither is a pure probe
of a single pipeline.

[Event times](events.csv) are medians of six blocks, rotating the SM count
and alternating which competing workload ran first. Each block covers
eight complete camera replays or 64 control replays. CUDA events exclude
capture, setup, reference checks and host downloads. Nsight Systems was
attached with tracing off for this phase. [Node times](kernels.csv) are
medians of three separate traced blocks of eight replays. Each entry
sums the matching kernel durations and divides by the number of replays.
The FFT and join totals include their individual kernel rows. Join
totals include the coherent merge. All times are in microseconds.

The [trace check](summarize.py) matched each NVTX range to eight graph
launches and verified kernel counts, assigned SMs and disjoint partition
masks. Competing kernels covered at least 99.25% of every measured
interval. All outputs matched bit for bit. The memory clock held at
9,251 MHz during both measurement phases. Median SM clocks were
1,995 MHz during event measurements and 1,980 MHz during tracing.
The maximum sampled temperature was 58.6 °C.

A second Julia process briefly showed GPU activity during the repeat.
The [pilot](pilot.csv) used the same three cameras with 68, 52, 36 and
16 SMs and both competing workloads. Across the 36 common camera,
kernel-family and resource combinations, median FFT and join times
differed by at most 2.91% from that pilot. Among the [repeat blocks](blocks.csv)
the largest within-condition range divided by its minimum was 7.88%.
For every camera and both kernel families, all three blocks under copy
pressure were slower than every block under arithmetic pressure.
Small differences should be treated cautiously.

## Counter access

The open NVIDIA Linux driver 620.70.06 reports `RmProfilingAdminOnly: 1`.
The profiling process had no effective capabilities. Nsight Compute
2026.3.1 returned `ERR_NVGPUCTRPERM` on a warmed 512² ComplexF32 FFT.
`nsys profile --gpu-metrics-devices=help` independently reported
insufficient privilege on GA102. Ordinary GPU access, membership in
the performance counter group and a successful metric query were
insufficient to collect the counters.

[NVIDIA documents](https://developer.nvidia.com/ERR_NVGPUCTRPERM)
support for `CAP_PERFMON` on Linux driver R565 and later, with a caveat
for secure execution. The installed kernel module checks this capability
for `RS_ACCESS_PERFMON`. The host requires interactive authorization.
Use an administrator-approved profiling session scoped to the experiment.
No driver changes, file capabilities, clock locks or power changes were made.

The `counters` mode uses a warmed native camera step per graph, without
SM partitioning or competing work. These metric names and suffixes were
checked against the installed GA102 catalog. Direct collection still
requires access. Use the [Nsight Compute profiling guide](https://docs.nvidia.com/nsight-compute/ProfilingGuide/index.html)
to interpret L2, DRAM, instruction issue and arithmetic pipeline utilization
together. Aggregate SM throughput alone cannot identify an FP32 limit.

## Reproduction

The local AOS checkout started clean after the [propagation benchmark](../2026-12-14-prepared-optics/README.md)
commits on main at `a4c72d0b5cd474ce4eddf6d17205818f1744aada` in
`/home/dgamroth/workspaces/codex/AdaptiveOpticsSim.jl`. The adjacent
simulations checkout retained its unrelated local changes at `3e36e2f`.
The fitted no-ghosts `sky.yaml` hash was unchanged.
Use the [same environment](../2026-12-14-clocked-replay/README.md#reproduction)
with Julia 1.13.5, CUDA.jl 6.6.0, Proper 0.4.6 and Nsight Systems
2026.3.2. AOS excludes Julia LTS 1.10.14. The experiment and trace
checks target the 68-SM RTX 3080 and these camera graphs.

```sh
export OPENBLAS_NUM_THREADS=1
sim=../adaptive-optics-simulations
bench=benchmarks/results/platform/2026-12-14-optical-throughput
run=(julia --startup-file=no -t1 --project="$envdir" "$bench/scaling.jl" "$sim")
out=$(mktemp -d)
nsys profile --trace=cuda,nvtx --sample=none --cpuctxsw=none \
    --capture-range=cudaProfilerApi --capture-range-end=stop \
    --cuda-graph-trace=node --export=sqlite --output="$out/scaling" \
    "${run[@]}" > "$out/scaling.log" 2>&1
(cd "$out" && python3 -B "$OLDPWD/$bench/summarize.py" scaling.sqlite scaling.log)
```

The following command is for a session with counter access.

```sh
metrics=gpu__time_duration.sum,dram__bytes_read.sum,dram__bytes_write.sum,lts__t_bytes.sum
for name in dram__throughput lts__throughput sm__throughput sm__pipe_fma_cycles_active smsp__issue_active sm__warps_active
do
    metrics="$metrics,$name.avg.pct_of_peak_sustained_elapsed"
done
/usr/local/cuda-13.4/bin/ncu --clock-control none --cache-control none \
    --profile-from-start off --graph-profiling node --kernel-name-base function \
    --kernel-name 'regex:.*(regular_fft|vector_fft|propagation_.*join|merge_scc_fields).*' \
    --filter-mode per-launch-config --launch-count 2 --metrics "$metrics" \
    --export "$out/camera" "${run[@]}" counters
```
