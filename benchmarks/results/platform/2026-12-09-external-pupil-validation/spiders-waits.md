# SPIDERS frame synchronization

Each of four warmed `spiders_matched` frames at `7fdbb879` emitted one LLOWFS
and one SCC detector frame. The SCC phase alternated between fringed and
unfringed. Nsight Systems counted 17 `cuEventSynchronize` calls per frame.
ROCprofiler counted 36 `hipStreamSynchronize` calls. The replay uses the public
`step_external_pupil!` path with the held pupil and matched DM optical path
differences from the last checked sample. [Replay and environment](simulation-replay.md)

All CUDA event calls targeted event 16. The trace shows no record operation for
that event. CUDA.jl 6.6.0 uses it to flush kernel output after the
`cuStreamQuery` loop observes completion. The public synchronization also
checks device errors and completes stream bookkeeping. The original frames
made 3,027–3,607 stream queries each. Two additional `cuStreamWaitEvent` calls
per frame ordered the staged reference pupil OPD and amplitude from stream 15
onto coordinated stream 25. CUPTI identifies the stream pair and event epochs.
The capture bindings identify the two pupil inputs.

## Synchronization sites shared by both backends

Ordinals count only the named native synchronization call, starting at one
inside each frame.

| CUDA | AMDGPU | Call site | Completion or ordering to preserve |
|---:|---:|---|---|
| 1 | 13 | `_shared_prefix_inputs_match` | The host consumes the DM equality flags before choosing coordinated or independent propagation. |
| 2 | 14 | `_finish_pending_graph_step!` for coordinated propagation | Complete captured work and check device errors before publishing the branch products and graph sequence. |
| 3–5 | 15–17 | `_complete_captured_graph_node!` for pixel integration | Consume each of the three pixel-integration statuses in branch order before publication. The transfers can precede a common completion wait. |
| 6 | 20 | `_publish_external_pupil_products!` | Preserve the visibility of the three branch product pairs in the standalone owners and the graph's failure boundary. |
| 7–8 | 22, 24 | `_validate_external_intensity!` before integration | Validate both active intensities before changing exposure state or invoking either detector callback. |
| 9, 14 | 25, 32 | `_synchronize_exposure_image!` before response scaling | Finalize the mean exposure and scale it on its own stream. A direct exposure callback needs a complete borrowed image. |
| 10, 15 | 26, 34 | `_integrate_observation!` before submitting the response graph | The response stream needs the scaled photon-rate input. Finish and scale can share this completion boundary. |
| 11, 16 | 27, 35 | `_step_graph!` for the LLOWFS and SCC response graphs | Complete the detector frame before the user callback can inspect or copy the borrowed output. |
| 12, 17 | 28, 36 | `_integrate_observation!` after the accumulator clear | Finish or order the clear before a later exposure or reset reuses storage. |
| 13 | 29 | `_validate_external_intensity!` after the LLOWFS callback | Revalidate the active SCC intensity because user code can write it during the preceding callback. |

At the baseline, AMDGPU's ordinary array copies read the three pixel statuses
on the ambient task stream after the coordinated stream has completed. CUDA
reads the flags on the bound replay stream. [Captured frame completion](../../../../src/algorithm_graphs/captured_execution.jl)
· [Pixel-integration status](../../../../src/algorithm_graphs/pixel_integration_node.jl)
· [Exposure and detector ordering](../../../../src/algorithm_graphs/external_pupil.jl)

## Additional AMDGPU ownership waits

AMDGPU 2.9.2 synchronizes the previous stream when a pointer conversion or
kernel argument adaptation moves a dirty `ROCArray` allocation to a new
stream. The separate diagnostic run tied these 19 calls to the actual
allocations and Julia call sites. It reproduced all four native call sequences,
including the publication order for alternating phases, and all 19 numerical
comparisons from the original replay.

| AMDGPU ordinals | Call site and allocation handoff | Completion or ordering to preserve |
|---:|---|---|
| 1–6 | `_stage_external_pupil!` reacquires each branch's OPD and amplitude from the previous equality validation stream | Removing unused pupil bindings from the DM-only comparison also avoids reacquiring those buffers at the following frame's upload. |
| 7–12 | `_shared_prefix_inputs_match` acquires all six pupil buffers for the DM-only comparison | The DM-only capture uses the three bound DM screens and its flag buffer. Full validation still needs the pupil bindings. |
| 18–19 | `_copy_external_pupil_products!` acquires the LLOWFS and previous active SCC intensity destinations | Complete prior users before writing those products. The SCC phase determines the position of its wait among the six copies. |
| 21, 23 | `_validate_external_intensity!` reacquires the newly published LLOWFS and active SCC intensities | Publication has already completed at call 20. Keeping validation on the publication stream preserves its dependency without repeating the handoff. |
| 30, 31, 33 | `_accumulate_exposure!`, `_finish_exposure!` and response scaling acquire the previous SCC phase's accumulator, mean image and detector input | Preserve the shared state across chopping, including the previous clear, image uses and detector input lifetime. |

All 19 ownership calls returned without a nested HSA signal wait in each
original frame. They spent 13.0–16.0 µs per frame in
`hipStreamSynchronize` itself. The HIP trace also shows one nested HSA signal
wait inside each of 11 `hipMemcpyWithStream` calls and four pageable
`hipMemcpyAsync` calls per frame. These transfers contribute completion work
outside the 36-call total. [Comparison binding selection](../../../../ext/proper_shared_prefix.jl)
· [AMDGPU captured launch and buffer acquisition](../../../../ext/AdaptiveOpticsSimAMDGPUExt.jl)

## Follow-up trace

The three pixel status transfers now share the coordinated graph's completion
boundary. Finishing and scaling each exposure share one graph launch and wait.
The original callback stream and the waits for detector output and
post-callback SCC revalidation remain.

| Native call per frame | Baseline | Follow-up |
|---|---:|---:|
| CUDA `cuEventSynchronize` | 17 | 12 |
| CUDA `cuGraphLaunch` | 16 | 14 |
| CUDA `cuStreamWaitEvent` | 2 | 2 |
| AMDGPU `hipStreamSynchronize` | 36 | 12 |
| AMDGPU `hipGraphLaunch` | 15 | 13 |

The counts held in all four marked frames on each backend. [Per-frame native counts](spiders-sync-counts.csv)

The follow-up CUDA frames made 81–100 `cuStreamQuery` calls each, including
two per coordinated graph completion. In the baseline, that completion used
2,915–3,494 queries per frame. Most of the profiled wait now appears in the
first pageable pixel-status copy, whose `cuMemcpyAsync` call took
4.46–4.48 ms. Both stream-to-stream pupil dependencies remain.

On AMDGPU, exact DM-comparison bindings eliminated 12 ownership calls around
the pupil uploads and comparison. Using the publication stream for the
exposure work eliminated seven more handoffs. The six publication
kernels submitted directly stayed unchanged. The three pixel flag copies moved
from `hipMemcpyWithStream` to `hipMemcpyAsync` on the coordinated stream.
`hipMemcpyWithStream` fell from 11 to eight per frame, and `hipMemcpyAsync`
increased from four to seven. In the profiled follow-up, the first pixel flag
copy spent 49.9–51.4 ms in the HIP call and contained 13 HSA signal waits.
Most of the graph completion time therefore appears inside that pageable host
transfer. The transfers run when completing the graph ticket.

The focused allocation fixtures also passed on CUDA 6.6.0 and AMDGPU 2.9.2.
Each backend ran 2,000 warmed matched steps and 2,000 warmed fallback steps.
The coordinated detector fixture ran a further 2,000 partial exposures and
2,000 emissions and checked its frames against the expected photon-to-electron
conversion. Both fixtures measured zero host bytes and zero device allocations
in these runs. [Branch fixture](matched_prefix.jl) · [Detector fixture](measure.jl)

The raw native traces, the AMDGPU stack and ownership diagnostic, its replay
driver, and the 212-call CSV ledger are in the local archive
`archives/aos-spiders-waits-20261209`. Native API timing comes from the profiler captures without added Julia stack
instrumentation. The instrumented run identifies the AMDGPU call paths.
