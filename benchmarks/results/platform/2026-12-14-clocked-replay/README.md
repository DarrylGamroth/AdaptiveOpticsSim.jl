# Clocked CUDA exposure replay

The baseline is local `main` at `e7c4b891`, following review of the pending
[midpoint sampling changes](../2026-12-14-midpoint-exposures/README.md) on
`83071f8a`. The replay changes use that checkout at
`/home/dgamroth/workspaces/codex/AdaptiveOpticsSim.jl`. The simulation input
is the fitted broadband main beam without ghosts from the sibling
`adaptive-optics-simulations` checkout at `a436b3f`. Its unrelated staged
documentation, GPI2 work, agent instructions and untracked RTC files were
left untouched. This is a local simulation run without transport or an RTC.

## Launch accounting

For each of the two chopping phases, the original replay submitted two
independent optical graphs, three intensity checks and two accumulations
on each source interval. The final interval added a check after the first
callback and two sets of mean conversion, detector response and clear.

The combined path uses one conditional graph for each interval before
readout. It reuses the captured optical and Float64 accumulation kernels.
The detector weights remain the actual overlap in nanoseconds. The condition
checks raw pixel flux, optical input validity and both images before
changing either accumulator. On the closing interval the first submission
also reads out the first camera. The second camera rechecks its image after
the first callback. Each clear still follows its own callback, preserving
the ordering on callback failure. This gives five interval submissions,
one additional readout and two clears. No graph spans a new host command.

One decision kernel per submission that integrates an image replaces one
redundant validation per source interval. The net cost is one extra kernel
per exposure. All optical calculations and the order of samples within
each exposure are unchanged.

Nsight Systems 2026.3.2 recorded both chopper phases for each rule.
[Counts per exposure](capture.csv) include all CUDA graph launches,
`cuEventSynchronize` calls and kernel counts by launch in the NVTX ranges.
The final 16,848 kernels had both graph identifiers and a matching launch
in the submitting range. No uncaptured kernel ran. CUDA.jl issued the
expected library-path warnings under Nsight. Wait counts can vary with
stream ownership. One earlier prototype trace had nine waits in the
second midpoint exposure.

| Samples in 10 ms | Launches before → after | Event waits before → after | Kernels before → after |
| --- | ---: | ---: | ---: |
| Five midpoints | 42 → 8 | 40 → 8 | 2,811 → 2,812 |
| Ten endpoints | 77 → 13 | 75 → 13 | 5,611 → 5,612 |

The launch gate now enforces at most eight and thirteen submissions
respectively. The baseline trace fails the new gate. The ordinary
single-frame capture gate still requires one launch.

## Numerical and timing checks

The same command changes at 4 ms within the first exposure and 10 ms at
the boundary drove both execution modes. The CUDA detector matrices,
pupil samples and mirror maps matched exactly across the separate and
combined replays and after resetting mid-exposure. Each camera emitted
exactly once per 10 ms. The two phases, metadata timestamps and command
adoption on all three retained branches passed. The 946 replay checks
included CPU reference comparisons. Maximum relative L2 image errors
and total-flux errors matched the [baseline](../2026-12-14-midpoint-exposures/parity.csv).

| Sampling | Image error vs CPU | Total flux error vs CPU |
| --- | ---: | ---: |
| Five midpoints | 5.321 × 10⁻⁶ | 2.837 × 10⁻⁶ |
| Ten endpoints | 5.297 × 10⁻⁶ | 2.831 × 10⁻⁶ |

The CPU external-pupil selectors passed 932 checks after including the
required camera fixture. The initial CUDA group passed 8,199 of 8,200.
The custom pending-stream case recorded 112 host bytes on one invocation.
Its node keeps ordinary delivery. The entire selector then passed all
270 checks in isolation without code changes. The source of that particular
counter increment is unresolved. After the stream changes, all 79 focused
independent-path checks passed, including unequal sample weights, mutation
of a later image, failed delivery, invalid commands, reset, alias exclusion
and resumption after a gap.

Review added an 80th focused CUDA check. Two different outputs can come
from the same optical graph and share one submission slot. The first
implementation incorrectly admitted that graph twice. Preparation now
keeps this case on the ordinary path. The regression failed before the
guard and the complete focused selector passed afterward. The measured
plant has distinct optical graph states.

## Measurement method

The [benchmark](../../../cuda/instruments/clocked_exposures.jl) compares
two views of the same prepared model for each sampling rule. Only the
outer graph composition differs. One owner uses these views serially.
Each case starts with 16 warmup exposures including an eight-exposure
counter block. The timed run rotates the starting case over eight rounds.
Each case exercises both phases before each block to settle CUDA stream
ownership after switching views. The eight timed exposures in each block
include host source evaluation, command copies, pupil staging, both
optical paths, detector acquisition and synchronous callbacks. They
exclude readback, pacing, transport and the controller. The timing input
is a fixed nonzero command and an evolving source. Exact comparisons above
reset to a common state and use changing commands.

The first diagnostic caught allocations from picking between different
concrete chopped paths and transferring the overlap array between streams.
Calling each phase directly and submitting the accumulation and clear on
the same stream removed these recurring allocations. Switching modes
without warming each view also charged the control for transferring array
ownership. The [block counters](blocks.csv) and [individual samples](samples.csv)
retain all measurements from the final implementation. The allocation
diagnostic printed each block's counters outside its timer so that a
nonzero value did not discard subsequent measurements. The checked-in
benchmark requires zero bytes.

## Warmed wall time

These are the paired [timings](timings.csv) in milliseconds for a complete
10 ms exposure. Each row represents 64 exposures per mode. Other Julia jobs
were active on the host. Treat small differences in wall time cautiously.

| Run | Rule | Separate median | Combined median | Separate p95 | Combined p95 |
| --- | --- | ---: | ---: | ---: | ---: |
| Verification | Five midpoints | 31.79 | 31.95 | 34.20 | 33.48 |
| Repeat | Five midpoints | 33.14 | 32.40 | 36.66 | 34.42 |
| Verification | Ten endpoints | 63.30 | 62.50 | 68.85 | 66.88 |
| Repeat | Ten endpoints | 66.37 | 64.94 | 71.83 | 68.92 |

The midpoint median increased 0.5% in one run and fell 2.3% in the other.
The combined midpoint path had a lower block median in 12 of 16 paired
rounds. The 81% reduction in submissions did not produce a comparable
speedup. Each exposure still executes the same five optical evaluations
and takes more than three times its simulated duration.

All midpoint blocks measured zero host and device bytes. In the first run
the combined endpoint case recorded 288 host bytes in block three. Its
origin was not observed. The repeat recorded zero host and device bytes
in all 32 blocks. After timing, a separate [allocation profile](allocations.txt)
also recorded zero allocations in four blocks of 64 combined exposures
per rule. No garbage collector or CUDA cleanup task was disabled.

The verification run included CPU comparison, command changes and reset.
The repeat skipped CPU preparation and numerical checks, used the same
timing loop, then profiled each combined rule. To repeat the allocation
probe, use the same callback from `count_exposures`, a 64-entry vector of
`Int` timings and the second probe command. Reset the run, warm
`record!` on that vector and check the delivery counts. For each of four
additional calls, bracket only `record!` with `Profile.Allocs.start` at
sample rate 1 and `Profile.Allocs.stop`. Clear the profiler beforehand
and read `Profile.Allocs.fetch().allocs` and the host and device counters
afterward. Check the callback counts after each block.

## Reproduction

Julia 1.13.5 (the project excludes LTS 1.10), one Julia thread, one
BLAS thread and one FFT provider thread. GeForce RTX 3080, driver
620.70.06, CUDA.jl 6.6.0, Proper 0.4.6, AdaptiveOpticsCalibration 0.18.1,
AdaptiveOpticsSimPipeWireHIL 0.6.1 and PipeWireAORTC 0.9.0. Use the
[baseline setup](../2026-12-14-midpoint-exposures/README.md#reproduction)
for the fitted optical model, local PipeWireAO prefix and offline Julia
environment. From the AOS checkout, with `envdir` pointing to that environment,
run the following commands.

```sh
sim=../adaptive-optics-simulations
export OPENBLAS_NUM_THREADS=1
jl=(julia --startup-file=no -t1 --project="$envdir")
bench=benchmarks/cuda/instruments/clocked_exposures.jl
"${jl[@]}" -e '
    using AdaptiveOpticsSim, AdaptiveOpticsSim.AlgorithmGraphs, Test, Proper, LinearAlgebra, YAML
    import AdaptiveOpticsSim.Backends
    Backends.set_fft_provider_threads!(1)
    for name in ("testsets/external_pupil_validation", "proper/external_pupil",
            "proper/external_pupil_chopping", "proper/shared_prefix", "proper/camera_graph",
            "proper/external_pupil_warmup", "proper/external_pupil_precision")
        include("test/" * name * ".jl")
    end'
for test in cuda_external_pupil_execution cuda_external_pupil cuda_proper_runtime_opd cuda_compiled_paths
do
    "${jl[@]}" "test/$test.jl"
done
"${jl[@]}" "$bench" cuda "$sim"
out=$(mktemp -d)
nsys profile --trace=cuda,nvtx --sample=none --cpuctxsw=none \
    --capture-range=cudaProfilerApi --capture-range-end=stop \
    --cuda-graph-trace=node --cuda-trace-all-apis=true --export=sqlite \
    --output="$out/clocked" "${jl[@]}" "$bench" cuda "$sim" trace
python3 -B benchmarks/check_cuda_capture.py --exposures "$out/clocked.sqlite"
```
