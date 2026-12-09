# Shack–Hartmann mosaic and fitted spectral replay

The single-source accelerator enqueue path now writes the sampled spot cube and the tiled photon-rate mosaic in the same kernel. The cell integration, validity mask and lenslet layout are shared with the existing spot sampler. Callers that need only the cube pass `nothing` for the mosaic.

## Shack–Hartmann verification

The 352 × 352 Float32 plant drives 25 Gaussian DM actuators and a 16 × 16 Shack–Hartmann sensor with 22 × 22 pixels per lenslet. We recorded the four public graph outputs and the sampled spot cube on each backend at revision `d9e06c2a`. We compared their SHA-256 digests against `2efc5406` before and after reversing the DM command, then again after reset and restoration of the original command. All 15 comparisons per device matched bit for bit. The detector frames also matched the scalar CPU oracle at the existing fixture tolerances. [Verification harness](mosaic.jl) · [CUDA reference](mosaic-cuda.toml) · [AMDGPU reference](mosaic-amdgpu.toml)

| Device | Kernel dispatches per frame, before → after | Julia host bytes across 256 warmed frames | Hardware sampling checks |
| --- | --- | --- | --- |
| NVIDIA RTX 3080 | 13 → 12 | 0 | 156/156 |
| AMD Radeon 680M | 13 → 12 | 0 | 156/156 |

The allocation measurement includes step submission and completion after 32 warmups and the output checks. Separately, Nsight Systems 2026.3.2 and ROCprofiler 1.1.0 each recorded eight complete warmed steps. The kernels associated with each native graph launch included one spot sampler and no separate mosaic copy. KernelAbstractions’ CPU matrix passed 1,228 checks, including masked lenslets and exact equality with the separate tiler. [Per-replay dispatch counts](mosaic-dispatches.csv) · [Pre-change traces and resolved GPU environments](../2026-12-09-gpu-launch-review/README.md)

To repeat the check, use the matching resolved environment from the preceding review on Julia 1.13.4. The recorded byte digests are specific to these backend and FFT versions. To obtain a reference on different hardware, run the same harness against the pre-change package with `AOS_RECORD_MOSAIC_BASELINE=1`, then verify against the new package with that variable unset.

```sh
review=benchmarks/results/platform/2026-12-09-sh-mosaic-fitted-spectral
julia -t1 --startup-file=no --project="$gpu_env" "$review/mosaic.jl" "$gpu"
```

For the dispatch trace, set `AOS_PROFILE_REPLAYS=8` and run `benchmarks/profile_aos_gpu_plant.jl` with `cuda captured` or `amdgpu captured`. Select the marked region with Nsight Systems’ `--capture-range=cudaProfilerApi --cuda-graph-trace=node` or ROCprofiler’s `--hip-trace --kernel-trace --marker-trace --selected-regions`. Group kernel dispatches by the correlation ID of each graph launch.

## Fitted spectral replay

The spectral experiment uses the frozen SPIDERS SCC optical graph, its fitted calibration, and changing DM and pupil inputs. A device-resident binding table saved 38 native graph nodes on CUDA and 78 on AMDGPU. Across 123 paired frames per device, the median paired time improved by 0.51% on CUDA. AMDGPU showed no repeatable improvement across three runs on this shared host. The fitted graph retained bitwise output parity on both backends. [Fitted workload, measurements and reproduction](fitted.md)
