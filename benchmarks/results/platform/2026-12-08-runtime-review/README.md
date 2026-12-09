# Runtime simplification review, 8 December 2026

Fix completion-ticket identity first. For CPU throughput, two changes paid off through the normal frame entry points: write unit-sampled CCD charge directly to its frame, and prepare the centering phase used by direct imaging. On CUDA, a copy-only graph capture removes 8 MiB of retained scratch per output snapshot on the tested RTX 3080.

This review covers the prepared graph, direct imaging, Fresnel propagation, frame detection, and selected accelerator publication paths in the working tree of `codex/preserve-main-development-4f94e43e` at `4f94e43e98cd7ee9850eb5088d7df31c2fa2af93`, including its pre-existing local changes. CPU experiments used a separate copy of the working source. CUDA experiments used an isolated process and environment. This directory contains the CPU measurement material, CUDA snapshot benchmark, and resolved CUDA manifests.

## Implemented changes and validation

**RT-01.** Each submission now receives a graph-lifetime identifier. A successful wait advances the committed frame sequence for the current run. The consumed-ticket regression failed before the fix. On CPU and captured CUDA execution it now rejects the old ticket, leaves the new frame pending at sequence zero, and publishes sequence one when the current ticket completes. [Graph completion regression](../../../../test/testsets/algorithm_graphs.jl#L730)

**RT-02 and RT-03.** The ordinary detector path writes scaled samples directly into the frame for unit sampling and binning on compatible, same-precision CPU storage. It checks the backing byte ranges before writing. This preserves the staged result even for independently wrapped, partially overlapping arrays. The CPU pupil-field plan prepares one centering coefficient per anti-diagonal of an even grid. Live OPD still enters every frame. [CCD frame regressions](../../../../test/testsets/detector_ccd.jl#L158) · [Pupil-field regression](../../../../test/testsets/direct_science.jl#L6)

Each cell below contains the two warmed run medians, in microseconds. The baseline is the saved working source immediately before implementation. Four fresh Julia processes ran in baseline, updated, updated, baseline order on CPU 15 of the same shared Ryzen host. Each measured 240 complete calls with one Julia, BLAS, and FFT thread. Host load varied, particularly for the Float64 CCD graph. All four operations recorded zero Julia heap allocations. The 18 SHA-256 hashes covering both precisions and three input states matched in every process. [Reproducible frame benchmark](frames.jl)

| Complete CPU operation | Baseline µs | Updated µs |
| --- | ---: | ---: |
| 512 × 512 CCD graph step, Float32 | 161.5, 114.6 | 70.7, 80.2 |
| 512 × 512 CCD graph step, Float64 | 589.0, 892.7 | 176.5, 256.6 |
| 128 × 128 pupil to 256 × 256 direct image, Float32 | 2,515.5, 2,707.8 | 2,031.0, 2,041.4 |
| 128 × 128 pupil to 256 × 256 direct image, Float64 | 3,885.3, 3,790.7 | 2,744.6, 2,681.8 |

**RT-04.** On the RTX 3080 each snapshot copy graph retained one native memcpy node. The two cuBLAS workspace payloads fell from 4,194,304 bytes each to zero. Replaying the graphs with changing inputs produced the expected values in both 256-byte buffers. CUDA.jl 6.4.2 with KernelAbstractions 0.9.45 passed all 30 CUDA snapshot checks, including zero warmed host allocations, and all 33 capture-storage and handle-restoration checks. CUDA.jl 6.5.1 passed the device-storage and replay checks and still allocated 112 host bytes in the warmed, context-initialized snapshot cycle. [CUDA snapshot regression](../../../../test/testsets/output_snapshot.jl#L125)

Both Float32 and Float64 CCD frames and padded pupil fields passed hardware parity checks on the RTX 3080 and AMD Radeon Graphics (gfx1030). CUDA used the qualified backend version pair above. AMD used AMDGPU 2.9.2 and KernelAbstractions 0.10.1. The Raspberry Pi ran the CPU graph-ticket regression and the prepared-optics, direct-science, and CCD checks on Julia 1.13.3. The main x86-64 host ran Julia 1.13.4.

The ten focused x86-64 CPU selectors passed 3,089 assertions. Two broader checks initially failed on the saved baseline. The API allowlist now covers the three public names in Optics and AlgorithmGraphs. The kernel inventory counts the two pixel-integration kernels as exercised. A two-lenslet convolution test exercises the Shack–Hartmann LGS padding and cropping kernels and checks the shifted images at their boundaries. On Julia 1.13.4 with AdaptiveOpticsCalibration 0.17.7, `core-optics` passed all 1,352 assertions with KernelAbstractions 0.10.9, and `ka-cpu` passed all 1,226 assertions on each of 0.10.1 and 0.10.9. [API allowlist](../../../../test/reviewed_supported_api.jl#L390) · [Convolution test](../../../../test/ka_cpu_matrix.jl#L1378) · [Kernel inventory](../../../../test/ka_cpu_matrix.jl#L1490)

### Warmed CUDA snapshot allocation

The original implementation allocated 112 host bytes per warmed 8 × 8 Float32 snapshot cycle on both CUDA.jl 6.5.1 and 6.6.0. Allocation stacks led to both event recordings, the stream-order table update during the consumer wait, and the completed-event query. Calling a scoped CUDA operation from a task without CUDA state also repeatedly created and discarded that state.

The producer now records one private driver event after its captured device copy. The consumer waits on that event and checks its own transfer stream for completion. The snapshot buffer uses this explicit ordering across its two streams. The normal CUDA memory policy still applies to the graph output. Each participant initializes CUDA task state once and restores the caller's selected context and stream after scoped work.

On the RTX 3080 with Julia 1.13.4, CUDA.jl 6.6.0, and KernelAbstractions 0.10.3, 2,048 warmed cycles allocated zero host bytes, both on an initialized task and on a separately warmed task. Submission, first poll, subsequent polls, and release each measured zero. With the old source on the same dependency versions, the corresponding 2,048-cycle totals were 263,568 and 3,708,000 bytes. An independent stream-order check blocked the producer stream before and after the device copy. The first case withheld the sample. In the second, the consumer received the sample while later producer work was still blocked. A separate CUDA context on the same GPU retained its caller-selected context and stream through submission and polling. Producer and consumer tasks on separate Julia threads exchanged 128 changing frames with matching values and sequence numbers.

A separate 1,024-cycle sample on the initialized task measured baseline median, p99, and maximum times of 18.5 µs, 24.5 µs, and 4.08 ms. The updated run measured 15.1 µs, 37.7 µs, and 0.75 ms. The shared host and single run per version limit the timing comparison.

From the repository root, the standalone regression runs with the maintained CUDA test environment. The full CUDA target passed all 2,280 assertions, including all 45 CUDA snapshot checks. [Snapshot tests](../../../../test/testsets/output_snapshot.jl) · [CUDA target](../../../../test/runtests_cuda.jl)

```sh
ADAPTIVEOPTICS_TEST_SNAPSHOT_CUDA=true OPENBLAS_NUM_THREADS=1 julia --startup-file=no -t1 --project=test/cuda test/testsets/output_snapshot.jl
```

After replacing the exact CUDA project pins with compatibility ranges, both projects resolved CUDA.jl 6.6.0, KernelAbstractions 0.10.9, and AdaptiveOpticsCalibration 0.17.7. The test project again passed all 2,280 assertions on the RTX 3080 with Julia 1.13.4, CUDA runtime 13.5.0, and NVIDIA driver 620.70.06. In the benchmark project, 2,048 complete snapshot cycles allocated **0 Julia heap bytes total** on the producer task and **0 bytes total** on a separately warmed task. Each task ran 20 warmup cycles before measurement. The benchmark also resolved registered HdrHistogram 0.4.0 and passed the sparse histogram round-trip check. [Allocation benchmark](snapshot_cycles.jl) · [Test manifest](cuda-test-Manifest.toml.gz) · [Benchmark manifest](cuda-benchmark-Manifest.toml.gz)

To replay in a fresh checkout of the measured source, restore each manifest beside its original project so its relative package path resolves to the checkout, then instantiate both projects before running the suite and benchmark.

```sh
review=benchmarks/results/platform/2026-12-08-runtime-review
gzip -dc "$review/cuda-test-Manifest.toml.gz" > test/cuda/Manifest.toml
gzip -dc "$review/cuda-benchmark-Manifest.toml.gz" > benchmarks/cuda/Manifest.toml
julia --startup-file=no --project=test/cuda -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project=benchmarks/cuda -e 'using Pkg; Pkg.instantiate()'
OPENBLAS_NUM_THREADS=1 julia --startup-file=no -t1 --project=test/cuda test/runtests_cuda.jl
OPENBLAS_NUM_THREADS=1 julia --startup-file=no -t1 --project=benchmarks/cuda "$review/snapshot_cycles.jl"
```

## Confirmed graph correctness defect

**RT-01 · A consumed ticket can complete another frame after reset.** On a prepared CPU modal OPD graph, submit and wait for frame 1, reset, then submit frame 1 again. The old and new tickets compare identical with `===`. Waiting on the old ticket succeeds, publishes the new frame and clears its pending flag. Waiting on the ticket just returned for that frame then throws. The graph stores a resettable publication sequence as the ticket identity. The existing same-run stale-ticket checks pass. [Ticket creation and completion](../../../../src/algorithm_graphs/execution.jl#L144) · [Reset](../../../../src/algorithm_graphs/execution.jl#L288)

Give each submission a graph-lifetime identifier with an exhaustion check. Keep the committed frame sequence relative to reset. The lifetime identifier can occupy the existing pending-sequence field if completion computes the next committed sequence separately. Add a regression that rejects the old ticket, leaves the new frame pending, and then completes it with its own ticket.

The following reproduces the observed behavior in a Julia process launched from the repository root. The fixture's 35 CPU assertions also passed.

```julia
include("test/testsets/graph_input_copy.jl")
g = input_copy_graph(Float32, Val(:cpu))
old = step_graph_async!(g)
wait_graph_step!(old)
reset_graph!(g)
fresh = step_graph_async!(g)
@show old === fresh
wait_graph_step!(old)
@show graph_step_pending(g)
wait_graph_step!(fresh)
```

## Measured CPU opportunities

Each value is the mean of two fresh-process medians in microseconds. We ran current, prototype, prototype, current, with 240 warmed single-call samples per endpoint and process. The right-hand column is the reduction in elapsed time. All four endpoints recorded zero warmed Julia-heap allocations in both versions.

| Complete CPU operation | Current µs | Prototype µs | Reduction |
| --- | ---: | ---: | ---: |
| 512 × 512 CCD graph step, Float32 | 103.7 | 63.0 | 39% |
| 512 × 512 CCD graph step, Float64 | 276.2 | 136.8 | 50% |
| 128 × 128 pupil to 256 × 256 direct image, Float32 | 2,413.7 | 1,857.2 | 23% |
| 128 × 128 pupil to 256 × 256 direct image, Float64 | 3,294.9 | 2,223.9 | 33% |

**RT-02 · Eliminate the intermediate copy for unit sampling and binning.** Ordinary CCD acquisition copies the input to `bin_buffer`, scales that buffer, then copies it to the frame. When both factors are one and the sample and frame element types match, one scaled assignment can write the result directly into the detector's frame after presampling response. The prototype kept the graph's separate output copy and all subsequent acquisition stages. The benchmark used a null response, fixed 10 ms exposure, QE 0.73, and disabled noise. The measured percentages apply to this one-node detector graph. Preserve intermediate conversion for mixed precision, alias handling, and the general binning path. The accelerator enqueue path already demonstrates a direct scaled write for its admitted configurations. [Ordinary frame fill](../../../../src/detectors/frame_response.jl#L204) · [Graph output publication](../../../../src/algorithm_graphs/native_nodes.jl#L2673) · [Accelerator enqueue](../../../../src/detectors/frame_enqueue.jl#L616)

**RT-03 · Prepare the CPU centering phase.** The centering multiplier depends on the padded grid and the diagonal index `i + j - 2`. For a 256 × 256 field, CPU formation evaluates 65,536 complex phases per frame from 511 distinct arguments. The prototype computes those 511 values once with the original precision and expression, then multiplies from a fixed-size table. Its coefficient payload is 4,088 bytes for Float32 or 8,176 bytes for Float64 per such plan. The live OPD phase still runs every frame. Flat or changing OPD, centering disabled, odd grids, and independent plan ownership are the relevant regression cases. [Centering loop](../../../../src/optics/direct_imaging.jl#L16) · [Plan construction](../../../../src/optics/electric_field.jl#L214) · [Field formation](../../../../src/optics/electric_field.jl#L359)

The existing and prototype runs produced identical SHA-256 digests for CCD frames, direct-imaging complex fields, and intensities across three input states at both precisions. The prototype passed 555 assertions across `direct-science`, `direct-imaging-batch`, and `detector-ccd`. The timings measure warmed CPU service on these fixtures. Instrument throughput, first-call cost, and deadline tails require different measurements.

## CUDA output snapshots

**RT-04 · Use the lightweight capture helper for the two snapshot copies.** Snapshot preparation captures a device-to-device copy and a device-to-host copy. The general capture helper attaches a cuBLAS workspace to each executable. On an RTX 3080, inspecting the 8 × 8 Float32 fixture found exactly one native memcpy node per graph and two distinct 4,194,304-byte workspaces. The device snapshot and host payload were 256 bytes apiece. In a separate process, switching only the helper used by `_capture_output_copy` reduced the two workspace payloads to zero. Both graphs retained their memcpy nodes and delivered the expected frame. The source requests 32 MiB per general capture on SM90 and later, implying 64 MiB per snapshot there. Only SM86 was exercised. Preserve the event pair, source and transfer streams, retained array owners, and fixed-storage graph check. [General and lightweight helpers](../../../../ext/AdaptiveOpticsSimCUDAExt.jl#L486) · [Snapshot construction](../../../../ext/AdaptiveOpticsSimCUDAExt.jl#L556)

**Original allocation failure.** The pre-fix snapshot selector passed 39 CPU assertions and 27 of 28 CUDA assertions. Its warmed snapshot-cycle allocation assertion observed 976 host bytes on CUDA.jl 6.5.1. With the caller's CUDA task context initialized once, eight more warmed snapshot-only cycles each allocated 112 bytes, while eight graph-only steps each allocated zero. In the phase probe, submission accounted for 32 bytes, the first poll for 64, a later poll for 16, and release for zero. Allocation samples implicated scoped CUDA task-state and event operations. The repository pinned CUDA.jl 6.4.2 when these measurements were taken. The implementation results above record the subsequent workspace and host-allocation fixes. [Allocation assertion](../../../../test/testsets/output_snapshot.jl#L45) · [Backend qualification](../../../../docs/supported-production-surfaces.md#L115)

## Smaller changes and their limits

| Opportunity | Evidence and proposed scope |
| --- | --- |
| **RT-05 · Grouped execution (implemented)** | The first group skips the empty wait pass. Each subsequent group waits on preceding lanes that use a different stream, and all waits are submitted before any event is re-recorded. The primary lane joins the other final lanes before publishing delayed links. An event trace for widths `(2,2,1)` recorded seven waits before the change and three afterwards for both step and reset. On CUDA and AMDGPU, a `(2,1,2)` graph matched serial execution through a changed input, delayed publication from the final secondary lane, reset, and replay. [Grouped scheduler](../../../../src/algorithm_graphs/captured_execution.jl#L310) · [CPU trace](../../../../test/testsets/algorithm_graphs.jl#L819) · [GPU regression](../../../../test/runtests_gpu_target_common.jl#L220) |
| **RT-06 · Native Fresnel workspace (implemented)** | Both FFT plans bind to one scratch plane. Removing the intermediate copy saves 512 KiB per 256 × 256 ComplexF32 workspace or 1 MiB at ComplexF64. Synchronous and asynchronous layered propagation share the same slice method and preserve the per-layer synchronization. In both precisions, seeded native outputs from the default and replacement workspaces, including in-place output, matched the original implementation bit-for-bit on CPU, the RTX 3080, and Radeon gfx1030. Two-altitude atmospheric fields and intensities also matched their per-backend baselines. The warmed CPU native call retained zero heap allocations. The per-stage timing comparison varied by precision. [Workspace](../../../../src/optics/propagation.jl#L77) · [Execution](../../../../src/optics/propagation.jl#L390) · [Layered slice](../../../../src/atmosphere/atmospheric_field_propagation.jl#L266) · [CPU stage comparison](optics_stages.jl) |
| **RT-07 · Multi-port HIL commands** | All command shapes and values are validated up front, but the transfer loop enters the same retained context and synchronizes once per port. Enqueue the validated group under one context and wait once where the backend supports it. Retain every source until completion, drain after partial failures, and preserve fail-stop handling. The host can reuse its exchange buffers when adoption returns. Driver staging or pinned-source synchronization affects the realized saving. [Copy helper](../../../../src/algorithm_graphs/hil_boundary.jl#L149) · [Command group](../../../../src/algorithm_graphs/hil_boundary.jl#L397) |
| **RT-08 · External-pupil validation** | The external-pupil driver validates all observation products before integrating any exposure. Integration then validates the pixels again. Each eligible repeat on the captured accelerator path includes a kernel replay, status readback and stream wait. Consider reusing the first pass on no-emit intervals where the prepared owner can establish exclusive writes to those products. An emit callback can mutate a later observation even from another stream. Preserve revalidation across that boundary and the public integrator's checks. Measure this after the simpler changes. [Validation and integration](../../../../src/algorithm_graphs/external_pupil.jl#L220) · [Observation ordering](../../../../src/algorithm_graphs/external_pupil.jl#L954) · [Callback mutation regression](../../../../test/external_exposure_execution_fixture.jl#L116) |

For the `(2,1,2)` graph above, a 256-step warmed sample on the RTX 3080 used 786,432 Julia heap bytes with the original scheduler and 574,544 bytes with the updated scheduler. On the Radeon both used zero. A separate 256-step timing sample in the same processes gave CUDA median/p99 of 31.7/40.6 µs originally and 29.1/36.1 µs after the change. On AMDGPU the corresponding pairs were 66.3/101.3 µs and 66.2/82.9 µs. Each run measured complete steps on a shared host with one Julia thread, running the updated scheduler first. These are fixture-specific observations. The accelerator checks used Julia 1.13.4 with CUDA.jl 6.6.0 and KernelAbstractions 0.10.9, or AMDGPU 2.9.2 and KernelAbstractions 0.10.1. Both environments used AdaptiveOpticsCalibration 0.17.7. The CPU selectors were `core-optics`, `prepared-optics-ownership`, `execution-strategies`, and `algorithm-graphs`. Each GPU ran the layered-field and grouped-graph checks from the shared hardware harness. [Layered-field regression](../../../../test/backend_optional_common.jl#L2775) · [Grouped-graph regression](../../../../test/runtests_gpu_target_common.jl#L220)

### Warmed grouped execution

On the same five-node graph with group widths `(2,1,2)`, a fresh RTX 3080 baseline used 574,432 Julia heap bytes for 256 complete steps. The allocation profile identified kernel argument conversion, event recording and waiting, and callbacks used to enter the lane streams. With the CUDA changes, the same sample allocated **0 bytes on the RTX 3080 and 0 bytes on the Radeon gfx1030**. Each measurement used 20 warmup steps followed by one `@allocated` block around 256 calls to `step_graph!`, including delayed-link publication and completion. Julia’s allocation profiler at a sampling rate of 1.0 recorded zero allocations over a separate 256-step CUDA run. Both devices also matched serial execution after changing inputs and after reset. The hardware regression enforces zero across all 256 calls. [Shared grouped execution test](../../../../test/runtests_gpu_target_common.jl#L220)

Separate 256-step timing samples in the same processes gave median/p99 of 26.9/42.8 µs on the RTX 3080 and 72.0/86.8 µs on the Radeon. The host was shared, and the full CUDA suite was running during this timing sample.

A separate RTX 3080 test queued a long-running kernel and an input update on a third stream. The primary stream was still busy after grouped submission. Waiting for the ticket allocated zero Julia heap bytes, restored the caller’s stream, and exposed the expected updated output and delayed state. [Pending CUDA completion regression](../../../../test/cuda/prepared_wait.jl#L61)

The full CUDA target passed 2,290 assertions. Each GPU passed all 15 focused grouped checks, including the accumulated feedback after 277 steps from reset. [CUDA suite](../../../../test/runtests_cuda.jl)

## Reproduction and scope

The host ran Debian 13 on an AMD Ryzen 7 6800H with Julia 1.13.4, FFTW.jl 1.10.0, BenchmarkTools 1.8.0 and KernelAbstractions 0.10.9. CPU frame timing used CPU 2 affinity, one Julia compute thread, one BLAS thread and one FFT provider thread. The host was shared and clocks were uncontrolled. The initial CUDA profiling used the RTX 3080 (SM86), CUDA.jl 6.5.1 and driver 620.70.06. Later correctness and allocation runs are reported above. Timing measurements covered the Ryzen and RTX 3080.

The root manifest could not load its selected StaticArrays source here. The review environments developed the current package path with local dependencies. For CPU reproduction, develop each source copy in its own temporary Julia project and add BenchmarkTools. Apply the measurement patch only to the prototype copy. From the reviewed repository, run the same fixture against both environments in the order above. The frame probe prints every timing, warmed allocation count and output digest. The stage probe compares the original and single-scratch Fresnel executions and isolates centering. [Frame probe](frames.jl) · [CPU prototype diff](prototype.patch) · [Stage probe](optics_stages.jl)

```sh
review=benchmarks/results/platform/2026-12-08-runtime-review
taskset -c 2 env OPENBLAS_NUM_THREADS=1 julia --startup-file=no -t1 --project="$review_env" "$review/frames.jl"
julia --startup-file=no -t1 --project="$baseline_env" "$review/optics_stages.jl"
```

## Follow-up review on v0.3.33

The runtime changes were integrated at `3bbfa1d0`, directly on the v0.3.33 release commit `a4c6f745`. The saved manifests above describe the original measurements. The follow-up measurements below use that integration as the baseline.

The integrated source passed 4,710 assertions across nine CPU selectors, all 2,257 assertions in the CUDA suite, and 18 AMDGPU assertions for layered Fresnel and grouped execution. The RTX 3080 snapshot benchmark again measured zero host bytes over 2,048 cycles on each of two tasks.

| Finding | Evidence and smallest change |
| --- | --- |
| **RT-09 · Grouped event records** | The primary stream records an event only when a secondary lane in the next group will wait for it. Secondary lanes still record for the next group or final join. On the five-node schedule with widths `(2,1,2)`, the change reduces event records from five to three and preserves all three waits. Across six schedules, every recorded event generation had a consumer. Singleton-only schedules issued zero records and waits. [Grouped submission](../../../../src/algorithm_graphs/captured_execution.jl#L389) · [Step and reset traces](../../../../test/testsets/algorithm_graphs.jl#L824) |
| **RT-10 · Unshifted direct-imaging scratch** | Direct imaging writes to its output when both shifts round to zero. This saves one real plane per prepared component, or 256 KiB at 256 × 256 in Float32 and 512 KiB in Float64. Shifted components allocate the plane and overwrite it before use. Zero- and nonzero-shift components retain the same concrete type in a source composition. [Workspace](../../../../src/optics/direct_imaging.jl#L68) · [Image formation](../../../../src/optics/direct_imaging.jl#L758) |
| **RT-11 · Fraunhofer intensity normalization** | The intensity write computes `abs2(z * inv(T(n)))` from the FFT coefficients. This removes an in-place traversal of the complex plane and one synchronized accelerator kernel launch per image. Complex-field propagation still returns normalized Fourier amplitudes. [Intensity path](../../../../src/optics/propagation.jl#L489) · [Warmed benchmark](#warmed-fraunhofer-image-formation) |
| **RT-12 · Spectral atmosphere traversal** | Geometric and layered Fresnel propagation now share one wavelength loop on CPU and accelerators. The selected strategy determines intensity accumulation. Synchronous geometric propagation now reuses the same layer loop as asynchronous propagation and waits for completion. The spectral traversal retains its final accelerator wait, and layered Fresnel retains its per-layer waits. [Spectral traversal](../../../../src/atmosphere/atmospheric_field_propagation.jl#L362) · [Slice propagation](../../../../src/atmosphere/atmospheric_field_propagation.jl#L236) |

RT-09 passed all 15 grouped execution assertions on each GPU, including changed inputs, delayed publication and reset. After 20 warmup steps, 256 complete calls to `step_graph!` allocated **0 Julia heap bytes on both the RTX 3080 and Radeon gfx1030**. The measurements used Julia 1.13.4, CUDA.jl 6.6.0 with KernelAbstractions 0.10.9, and AMDGPU.jl 2.9.2 with KernelAbstractions 0.10.1. [Grouped regression](../../../../test/runtests_gpu_target_common.jl#L226)

RT-10 passed 36 checks per backend on CPU, CUDA and AMDGPU. A 16 × 16 pupil with nonuniform OPD was padded to 32 × 32. The intensity matched the squared magnitude of the independently propagated complex field within a relative tolerance of eight machine epsilons in Float32 and Float64. Cases covered the optical axis, a 0.2-pixel offset rounding to zero, and signed shifts of (2, 0) and (0, −1) applied to the reference. Both GPUs also passed all 78 plane-product checks. [GPU product checks](../../../../test/backend_optional_common.jl#L1488)

RT-12 passed 46 comparisons and fixture checks on each of CPU, CUDA and AMDGPU. Both atmospheric models produced exactly the same intensities as the previous loops in Float32 and Float64 using three weighted wavelengths, three layers and two epochs. Both caller-supplied and prepared output storage were exercised.

RT-07 still has one outer wait per HIL command port. Exercise adoption and reset with multiple ports, including immediate host-buffer reuse. CUDA.jl 6.6 also synchronizes pinned sources inside ordinary host-to-device `copyto!`, which affects what an outer-loop change can save. RT-08 still has the callback mutation boundary between observations and between split chopper phases. Keep the public integrator checks and the upfront validation of all observations. The existing callback-mutation regression exercises this contract. [HIL command transfer](../../../../src/algorithm_graphs/hil_boundary.jl#L397) · [Chopped exposure integration](../../../../src/algorithm_graphs/external_pupil.jl#L877) · [Mutation regression](../../../../test/external_exposure_execution_fixture.jl#L116)

### Warmed Fraunhofer image formation

The benchmark times one public `form_direct_image!` call on a prepared on-axis source with a 128 × 128 pupil, a seeded nonuniform OPD, and a 256 × 256 focal plane. Each call includes pupil field formation, the FFT, the intensity write, and accelerator completion. Preparation, compilation, validation copies, and hashing are outside the timing interval. Each process uses one Julia, BLAS, and FFT provider thread. [Benchmark fixture](fraunhofer_intensity.jl)

The comparison uses baseline `b3541f7c` and fused implementation `9d8b6538`. Each backend used matching dependency versions for both revisions and separate warmed Julia processes. Julia was 1.13.4. The RTX 3080 used CUDA.jl 6.6.0 and KernelAbstractions 0.10.9. The Radeon gfx1030 used AMDGPU.jl 2.9.2 and KernelAbstractions 0.10.1. The Ryzen 7 6800H CPU benchmark ran on logical CPU 10. The GPU host processes used CPUs 14–15 for CUDA and 12–13 for AMDGPU. The host was shared and clocks were uncontrolled.

For each precision, SHA-256 image digests agreed across revisions on 31 × 31 and 256 × 256 grids within each backend. The intensity also equaled the squared magnitude of the separately propagated complex field, sample for sample. A 15 × 15 constant-field regression checks the analytic DC intensity, including a finite result whose unnormalized squared magnitude overflows. The four affected CPU selectors passed 3,129 assertions, and each GPU passed all 172 plane-product checks across both precisions. [Regression fixture](../../../../test/fraunhofer_intensity.jl)

The timing comparison uses four paired blocks of 240 single-image calls per precision and revision. Each process warms each prepared image for 20 calls and runs a discarded BenchmarkTools block before measurement. The baseline goes first in odd blocks, the fused implementation goes first in even blocks, and precision order also alternates. The table gives the median of the four complete block medians. The CSV preserves sample counts, block medians and host allocations. [Per-block measurements](fraunhofer_intensity.csv)

| Backend | Precision | Before (µs/image) | Fused (µs/image) | Reduction |
| --- | --- | ---: | ---: | ---: |
| Ryzen 7 6800H | Float32 | 1,960.67 | 1,869.87 | 4.6% |
| Ryzen 7 6800H | Float64 | 2,303.36 | 2,233.56 | 3.0% |
| RTX 3080 | Float32 | 36.85 | 28.83 | 21.8% |
| RTX 3080 | Float64 | 84.74 | 76.29 | 10.0% |
| Radeon gfx1030 | Float32 | 161.65 | 128.53 | 20.5% |
| Radeon gfx1030 | Float64 | 331.66 | 256.46 | 22.7% |

BenchmarkTools reports the minimum host bytes and allocation count observed in each block. In every complete measured block, these minima were zero on CPU and 64 bytes and two allocations on AMDGPU. On CUDA they fell from 592 bytes and 16 allocations to 432 bytes and 12 allocations per image.

On Radeon Float64, two baseline blocks exhausted the 10-second budget with one sample each, at 19.4 s and 26.7 s. A discarded warmup on the fused implementation also stalled for 46.8 s. The first baseline process was stopped after it had emitted all timings and stalled during shutdown. Repeating the pair with a 120-second budget yielded 240 samples per revision and clean process exits. The CSV retains the incomplete blocks and warmups. The cause of these stalls is unresolved.

To reproduce one revision, make `AdaptiveOpticsSim` from that checkout, `BenchmarkTools`, and the selected GPU package available in the Julia environment. Run the same fixture from this results directory against each checkout. The backend argument accepts `cpu`, `cuda`, or `amdgpu`. The default budget is 10 seconds per block. Set `AOS_FRAUNHOFER_BENCH_SECONDS=120` to use the extended Radeon budget.

```sh
OPENBLAS_NUM_THREADS=1 julia --startup-file=no -t1 --project="$benchmark_env" fraunhofer_intensity.jl cuda
```
