# Radeon 680M queue residency

On this host the slowdown followed the number of compute queues held open by
processes. Two GPI2 instances in one process stayed fast. One idle HIP helper
reproduced the slowdown without loading any simulation. Only one application
issued GPU work during each measurement. This measures sequential replay with
other resources resident. Concurrent throughput remains untested.

## Repeat of the original workloads

[The same Julia driver](../2026-12-16-splitmix-graphs/run.jl) ran with
[a synchronized HIP helper](peer.cpp) at zero, four and two extra streams
in that order. [KFD readings](data/confirm-status.csv) before and after
each block confirmed these totals. Each column pools two blocks, 64 GPI2
steps or 16 SPIDERS exposures, after an equal number of untimed warmups.
Times are medians in milliseconds. Small differences between the first
and final conditions can include clock drift and run order effects.

| Workload | 5 queues | 10 queues | Back to 8 queues |
| --- | ---: | ---: | ---: |
| [GPI2 optical reference per frame](data/confirm-gpi2.csv) | 57.05 | 106.43 | 57.33 |
| [SPIDERS fitted, no ghosts, five midpoints per exposure](data/confirm-spiders.csv) | 525.85 | 997.22 | 499.20 |

The complete set of 42 product checksums matched the [previous isolated
Radeon run](../2026-12-16-splitmix-graphs/isolated/amdgpu-after-checks.csv)
byte for byte. The driver checks reset and capture (12 GPI2 nodes and
six SPIDERS nodes, excluding the clocked CPU source). All 12 timing blocks
had zero device allocations. One GPI2 and three SPIDERS blocks each
recorded 128 host bytes. This driver does not log refresh timestamps
during paired runs. The separate controls below record them.

## GPI2 controls

Each cell is a median of 48 synchronized, warmed graph steps in milliseconds.
[All conditions, p95 and maxima](results.csv) and [raw samples](data/) include
the helper experiments and the independent worker measurements.

| Resident resources | KFD compute queues | Median ms |
| --- | ---: | ---: |
| Single GPI2 | 5 | 52.81 |
| Helper with 1, 2, 3, 4 streams and the same 4 KiB allocation | 7, 8, 9, 10 | 54.97, 56.05, 86.72, 104.73 |
| After helper exit | 5 | 55.58 |
| Helper holding 1 GiB, then also one stream | 7, 8 | 50.77, 51.90 |
| Two GPI2 graphs, one process | 5 | 50.16, 50.20 |
| Two processes, one graph each, second process capped | 5 + 3 | 53.00, 51.45 |
| Same processes, second process retaining a second graph | 5 + 3 | 51.12 on the extra graph |
| Two default processes, two graphs in A and one in B | 5 + 5 | 101.11 in A, 52.40 in B |
| B after A exited | 5 | 51.58 |

The helper synchronizes before waiting for input. From eight to nine compute
queues, median GTT usage grew by 8 KiB and VRAM by 32 KiB. A much larger
allocation at eight queues stayed fast. At essentially equal GTT usage
(1.817 GB) the three-graph cases show that the penalty can be asymmetric.
Do not infer which process will slow down from its revision or launch order.

KFD reports `num_cp_queues 8` on node 1 and amdgpu `sched_policy=0`.
The threshold, recovery and cap intervention point to queue oversubscription.
[Linux describes remapping oversubscribed queues](https://docs.kernel.org/gpu/amdgpu/userq.html).
The measurements do not identify individual scheduler decisions. For paired
comparisons, use one process when possible, otherwise run isolated or launch
a second worker with `GPU_MAX_HW_QUEUES=2` before HIP initializes.
[HIP's queue limit](https://rocm.docs.amd.com/projects/HIP/en/docs-7.2.1/how-to/debugging.html)
defaults to four and allows streams to reuse queues. Here the observed process
totals were five and three respectively. Check KFD counts on each host.
No driver or package defaults changed.

## Where the time went

[rocprofv3 ranges](timeline.csv) contain eight warmed GPI2 frames per case.
Each frame issued one hipGraphLaunch, one hipStreamSynchronize and 243
kernel dispatches. No memory copies appeared in the recorded regions.
Tracing affects timing. The table uses arithmetic means for additive
intervals, separately from the untraced replay medians.

| Active worker and idle peer | Mean frame ms | Kernel intervals ms | Between kernels ms |
| --- | ---: | ---: | ---: |
| Worker alone | 59.78 | 51.89 | 7.74 |
| Helper, eight queues total | 60.85 | 53.17 | 7.54 |
| Helper, ten queues total | 111.01 | 102.99 | 7.91 |

Most of the added elapsed time is inside dispatch timestamps. These can
include preemption. They do not measure active cycles or DDR bandwidth.
The separate untraced eight and ten queue controls in this worker took
54.90 and 103.59 ms. The `dual` ranges show B, the faster process of the pair.

The isolated Pyramid batch accounted for 41.06 of 51.89 ms of kernel
intervals. Its four FFT axes took 19.83 ms, two transposes 10.70 ms, the
focal mask 6.32 ms, modulation 1.00 ms and intensity 3.22 ms. The first
axis already transforms only 240 active columns. The forward transpose
restores zero padding. The following experiments need no sampling changes.

1. Apply the focal mask as the first inverse FFT reads the complete spectrum.
   The installed rocFFT header marks load callbacks experimental. Keep the
   current path as the reference. Check the cost of loading mask values per
   plane since the current kernel reuses one value across the batch.
2. Compare a layout-aware inverse transform against the explicit full
   inverse transpose. Check for internal transposes, strided traffic and
   extra scratch. The mask cannot move across a Fourier axis unchanged.

Each removed full read/write of 960 × 960 × 24 ComplexF32 values would
avoid 337.5 MiB of logical access. These estimates exclude mask reads,
cache effects and FFT scratch. Validate complex fields, intensity, flux,
reset, graph capture and allocations before accepting a speedup. Keep
Float32 accumulation and the optical grid fixed. Earlier [mixed precision
and lazy phase trials](../2026-12-15-radeon-memory/README.md) give separate
accuracy and timing limits.

## Reproduction

AOS main at `8b7002b8` in the AdaptiveOpticsSim.jl checkout. The unrelated
FFT-pairs result directory was untracked. The sibling simulations checkout
at `63de4419` had existing local changes. Its inputs matched the
[previous hashes](../2026-12-16-splitmix-graphs/inputs.sha256). No optical
settings changed. Debian kernel 6.12.117+deb13-amd64, ROCm 7.2.1, gfx1035
with the existing gfx1030 override, AMDGPU.jl 2.13.1 and Julia 1.13.5.
The package minimum excludes the installed Julia 1.10 LTS.

Use the [previous AMD-only environment](../2026-12-16-splitmix-graphs/README.md)
in a fresh writable `$run/env` with AOS pointing to this checkout.
Use local ROCm preferences, prewarm package caches and set PIPEWIREAO_PREFIX
to the matching PipeWireAO_jll artifact. From the AOS root run

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_LOAD_PATH="@:@stdlib"
export HSA_OVERRIDE_GFX_VERSION=10.3.0 ROCM_PATH=/opt/rocm
here=benchmarks/results/platform/2026-12-16-radeon-residency
apps=$(realpath ../adaptive-optics-simulations)
/opt/rocm/bin/hipcc --offload-arch=gfx1030 "$here/peer.cpp" -o "$run/peer"
taskset -c 2,4,6,8 python3 -B "$here/confirm.py" "$run" "$apps"
```

For the finer controls, start the following interactive worker. Launch a
second instance with a different stem for the two-process tests. Set
`GPU_MAX_HW_QUEUES=2` only on the capped worker.

```bash
taskset -c 2,4,6,8 julia --startup-file=no --compiled-modules=existing \
  --project="$run/env" "$here/replay.jl" "$apps/gpi2/generated/simulation.yaml" "$run/one"
```

- Wait for READY. Send `1 solo` to measure the first graph. Use `prepare`
  to retain another instance and `2 together2` to time that instance.
  Each measurement verifies the first reset frame against the earlier
  isolated SHA-256 before and after replay, requires all 12 nodes captured,
  warms 16 steps and records three blocks of 16. Two blocks recorded 128
  host bytes each during AMDGPU memory-stat refreshes. All others recorded
  zero. No device bytes were allocated.
- In another terminal run `$run/peer`. Wait for READY after each command.
  The first sweep used the initialized peer, then `streams 1` through
  `streams 4` in succession. Measure after each command and after `exit`.
  A fresh peer ran `streams 2`, `mib 768`, `streams 3`, `streams 4`.
  The allocation also opened a queue. The labels memory8, memory9 and
  memory10 correspond to observed totals of 9, 10 and 10. The large
  control used a fresh peer with `mib 1024` followed by `streams 1`.
- At each measurement request sample with
  `python3 -B "$here/status.py" 2.95 > "$run/$label.samples"`.
  The samples cover an initial window including setup and warmup.
  Clock and busy values are snapshots, unsuitable for inferring utilization.
  Queue entries give PID, type-0 count and other count. The archived
  [status samples](data/status.csv) combine these files by condition.
  Use `python3 -B "$here/summarize.py" "$here/data"` to reproduce the table.
- For worker B use the stem `trace`. Prefix its Julia command with
  `LD_LIBRARY_PATH=/opt/rocm/lib /opt/rocm/bin/rocprofv3 --hip-trace --kernel-trace --memory-copy-trace --marker-trace --selected-regions --output-format csv --output-directory "$run/trace" --output-file replay --`.
  Send `trace dual`, `trace single`, `trace eight`, `trace ten` after the
  corresponding controls. Each command records eight frames following
  twelve warmups. Send `exit` to flush the profiler, then run
  `python3 -B "$here/timeline.py" "$run/trace"`.
