# GPU kernel launches in the native AOS plant

The first change to take into production is the Shack–Hartmann sampled-spot write. The sampler already computes the value that a second kernel copies into the detector mosaic. Writing both destinations in the sampler saved one dispatch per frame, preserved both products exactly, and reduced median paired full-step time by 3.7–3.8% in two CUDA runs. The Radeon results varied across three runs, from a 0.5% slowdown to a 10.0% speedup.

## Measured candidates

Times are median synchronized wall times in microseconds on a shared development host. The percentage is the median of the within-pair time reductions. Each row compares two captured native graphs on the same device. The candidates run only in the benchmark processes.

| Workload and candidate | Native nodes | RTX 3080, µs | Radeon 680M, µs |
| --- | --- | --- | --- |
| Complete 352 × 352 plant, sampled spot and mosaic written together | 13 → 12 | 87.94 → 84.78 | 858.17 → 773.75 |
| Isolated Shack–Hartmann sampling and mosaic | 2 → 1 | 28.82 → 23.54 | 199.31 → 148.47 |
| Spectral synthesis, Float32 coherent modes, device-resident binding table | 41 → 3 | 344.33 → 296.33 | 2382.65 → 2297.72 |
| Same spectral workload, tuple of kernel arguments | 41 → 3 | 354.52 → 1990.73 | 2645.56 → 2617.34 |

The table shows the primary run. Repeating the complete plant from the archived environments gave a 3.8% speedup on CUDA and a 0.5% slowdown on AMDGPU. A third AMDGPU run gave a 5.7% speedup. All runs passed the same correctness and allocation checks. The timing supports the change on CUDA. An AMDGPU latency claim would need a more stable measurement on the intended hardware. Baselines in different rows come from separate runs. [All measurements, including quartiles](measurements.csv)

### Shack–Hartmann detector

The native fixture drives 25 Gaussian DM actuators, composes pupil OPD, samples 16 × 16 lenslets at 22 × 22 detector pixels each, and produces a noiseless CCD frame. The four AOS graph nodes submit one native graph per complete step. Eight traced replays on each backend contained 104 kernel dispatches. Each step had four buffer copies, a DM evaluation, a pupil addition, a pupil-stack write, two FFT dispatches, an intensity write, spot sampling, a mosaic write, and detector preparation. CUDA implements the pupil addition through the packed-copy kernel with a broadcast argument. [Dispatch counts and profiled kernel durations](dispatches.csv) · [Plant fixture](../../../profile_aos_gpu_plant.jl)

The candidate reuses the cell-overlap sampler and writes its result to the sampled spot cube and the tiled photon-rate image. A nonuniform lenslet mask and sampling ratio of 1.25 exercised masking and fractional sampling. Both destinations matched the original after poisoning the candidate buffers and changing the input intensity. In the complete plant, all four public outputs matched exactly before and after a command change and after reset. The CCD frame also matched the CPU oracle at the fixture tolerances. Both native graphs allocated zero Julia host bytes per warmed, synchronized step. Limit the initial implementation to the single-source accelerator enqueue path tested here. [Production enqueue](../../../../src/wfs/shack_hartmann/stages.jl) · [Mosaic layout](../../../../src/wfs/shack_hartmann.jl)

### Spectral synthesis

With 13 paths and three anchors, AOS launches 39 kernels to pack the bound envelopes, then two kernels for field synthesis and accumulation. We evaluated two ways to pack all 39 planes in a single dispatch. A table of device representations prepared once for the exact bound arrays improved the 127 × 129, eight-channel Float32 coherent workload by 13.7% on CUDA and 2.6% on AMDGPU. Passing the same arrays as a tuple also reached three nodes but took 5.58 times the original time on CUDA. The Float64 table gains were smaller, 2.1–3.5% on CUDA and 1.5–1.8% on AMDGPU across the two summation modes. [Production pack loop](../../../../src/optics/spectral_synthesis.jl) · [Precision, summation and strided-view results](measurements.csv)

The spectral fixtures used synthetic complex inputs and identity visibility. Both prototypes retained the existing numerical kernels. The packed envelopes and final outputs matched exactly in both precisions and summation modes, including after changing the last bound input. A separate 17 × 19 noncontiguous-view case passed in Float32 coherent mode. For production, keep the source allocations alive for the lifetime of the table, preserve offsets and strides, and verify ordering when another stream updates an input. Measure an application replay and smaller path counts before deciding which owners should use the table.

## Other opportunities from source inspection

- The detector frame layout clears the entire destination before converting its science rectangle. A single destination write could convert science pixels and zero the padding. Check rounded and clipped UInt16 values, floating output, overscan, and reset. [Detector frame layout](../../../../src/algorithm_graphs/detector_frame_layout_node.jl)
- A positive dark-current or clock-induced-charge rate fills scratch, advances the draw counter, samples Poisson noise, and adds the result to the frame. A kernel that samples and adds directly could retain the separate counter advance and save two dispatches per active stage. Verify seeded frames, draw order, the next draw, and reset. [Detector enqueue](../../../../src/detectors/frame_enqueue.jl) · [Prepared randomness](../../../../src/backends/random.jl)
- The four observed plant copies cross state or publication boundaries. Before removing one, check which buffers callers can observe, including actuator coefficients, delayed outputs, and reset state. Multi-port HIL staging also has a possible synchronization saving. It needs a transfer timeline to establish that all three copies can complete with one wait. [Native graph owners](../../../../src/algorithm_graphs/native_nodes.jl) · [HIL staging](../../../../src/algorithm_graphs/hil_boundary.jl)

JuliaFilterGraph’s CUDA pyramid prototype combined small-pupil normalization and gain commit in one block and wrote reconstruction input directly in GEMV order. The second technique motivated the AOS mosaic experiment. The fitted RTC pyramid and the optical Shack–Hartmann plant have different numerical operations. [Small-pupil fusion](https://github.com/DarrylGamroth/JuliaFilterGraph/commit/a9465bb5133c771ceb5ee31ed5948839aff25845) · [Direct GEMV input](https://github.com/DarrylGamroth/JuliaFilterGraph/commit/4645e5d41b9b0a7c43ac27e72517cf27b4c88f3d)

## Reproduction

AOS revision `d77a5bfc`, Julia 1.13.4, Linux x86-64. CUDA.jl 6.6.0 and KernelAbstractions 0.10.9 ran on an RTX 3080 with NVIDIA driver 620.70.06. AMDGPU.jl 2.9.2 and KernelAbstractions 0.10.1 ran on the integrated Radeon 680M with ROCm 7.2.1. Nsight Systems and ROCprofiler collected kernel and graph-launch counts across eight warmed replays. A separate 128-step unprofiled baseline on each backend passed the CPU frame oracle, host-allocation check and device-memory check.

The paired measurements ran without a profiler. The plant harness warmed each graph for 32 steps and measured 61 alternating pairs of 16 complete steps. Isolated candidates used 31 alternating pairs after eight warmups, with four replays per sample for the Shack–Hartmann stage and two for spectral synthesis. Each replay included completion.

From the repository root, select `cuda` or `amdgpu`. The archive contains the measured project and resolved manifest with a checkout-relative AOS path. Extract under `test/` so that `../..` resolves to this checkout.

```sh
gpu=cuda
review=benchmarks/results/platform/2026-12-09-gpu-launch-review
envdir=$(mktemp -d "$PWD/test/gpu-review-XXXXXXXX")
tar -xzf "$review/$gpu-environment.tar.gz" -C "$envdir"
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
julia --startup-file=no --project="$envdir" -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project="$envdir" "$review/whole_plant.jl" "$gpu"
julia --startup-file=no --project="$envdir" "$review/candidates.jl" "$gpu"
julia --startup-file=no --project="$envdir" "$review/candidates.jl" "$gpu" table
rm "$envdir/Manifest.toml" "$envdir/Project.toml"
rmdir "$envdir"
```
