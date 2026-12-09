# External pupil validation on CUDA and AMDGPU

The [measurement driver](measure.jl) uses the external pupil test fixture with two independent 4 × 4 Float32 optical observations. Each exposure spans 4 ns. The first produces a noiseless detector frame and the second alternates between fringed and unfringed output. Their optical sampling getters return a constant. A 2 ns sample either adds partial coverage or completes both exposures. The callback records first-detector, fringed, and unfringed counts and checks their order. The driver checks the detector's expected 4 photoelectrons per pixel and reuses both host pupil input matrices. The single-observation trace uses the same detector graph by itself. The coordinated Proper trace uses two 4 × 4 Float32 observations that share a captured lens and propagation before branching. The second path applies half the first path's amplitude. The driver checks coordinated execution, callback order, and the expected 0.25 intensity ratio.

## Traces

Each of the four warmed samples per phase recorded the same validation counts. Each validation graph launch dispatched one validation kernel followed by a status copy and a synchronization call. When two observations emitted, both versions revalidated the second observation after the first callback returned.

| Phase | Validation launches, status copies, and status synchronization calls each | Other CUDA synchronization calls | Other HIP synchronization calls |
| --- | ---: | ---: | ---: |
| Standalone scaled-rate validation | 1 → 1 | 0 → 0 | 0 → 0 |
| Two independent observations without emission | 4 → 3 | 4 → 4 | 5 → 5 |
| Two independent observations with detector and chopper emission | 4 → 4 | 8 → 8 | 12 → 12 |
| One observation without emission | 2 → 1 | 2 → 2 | 2 → 2 |
| One observation with detector emission | 2 → 1 | 5 → 5 | 8 → 8 |
| Two coordinated Proper observations without emission | 4 → 2 | 5 → 5 | 16 → 16 |
| Two coordinated Proper observations with emission | 4 → 3 | 7 → 7 | 18 → 18 |

CUDA records 1-byte D→H status copies through `cuMemcpyAsync` and status waits as `cuEventSynchronize` calls. HIP records validation copies through `hipMemcpyAsync` and status waits as `hipStreamSynchronize` calls. Most HIP status copies also contain an HSA signal wait in the pageable transfer API. The other waits include optical graph completion, exposure accumulation, and on emission, image and detector completion. The profiler reports counts, and no unprofiled cycle latency was measured. [Per-sample counts](trace-counts.csv)

## Allocations

The host-pupil, callback, optical-parity and flux checks are recorded with their CPU references. [Numerical validation](validation.md)

For each two-observation fixture, the unprofiled runs measured 2,000 warmed standalone validations, 2,000 public steps without emission, and 2,000 public steps with both observations emitting. Device counts come from the GPU package allocation counters. Julia's `@allocated` measures host bytes around each public step and around the standalone validation loop. The independent fixture checks detector rate scaling.

AMDGPU recorded zero Julia host bytes and zero device allocations in all three independent phases before and after. CUDA recorded zero host bytes for standalone validation and public steps without emission, and zero device allocations in all phases. Its baseline emission run used 608 host bytes per step. The final runs used the same total in one run and 64 additional host bytes across 2,000 steps in another. The baseline allocation stack sample attributes the recurring host allocations to CUDA array copies, broadcast preparation, and views during eager detector response execution. [CUDA baseline](baseline-cuda.toml) · [CUDA final](final-cuda.toml) · [CUDA final repeat](final-cuda-repeat.toml) · [AMDGPU baseline](baseline-amdgpu.toml) · [AMDGPU final](final-amdgpu.toml)

In coordinated Proper execution, CUDA also measured zero host and device allocations before and after. On AMDGPU, standalone validation measured zero. Both AMDGPU runs recorded two device allocations totaling 4 bytes per public step and 2,368 recurring host bytes per step. The final run recorded another 112 host bytes across 2,000 emission steps. That size matches the AMDGPU memory-pool refresh observed in the HIL allocation probe. This run did not attribute the 112 bytes. [CUDA baseline](baseline-shared-cuda.toml) · [CUDA final](final-shared-cuda.toml) · [AMDGPU baseline](baseline-shared-amdgpu.toml) · [AMDGPU final](final-shared-amdgpu.toml) · [HIL allocation probe](../2026-12-09-hil-command-copies/README.md#allocations-and-outputs)

A separate allocation profile of a warmed coordinated AMDGPU step located 2,208 sampled host bytes in the elementwise equality reductions for shared-prefix graph inputs. This check compares branch inputs on the GPU before optical propagation. The standalone exposure validation in the table checks the resulting intensity and detector rate. [Shared-prefix input check](../../../../ext/proper_shared_prefix.jl#L364)

## Detector and coordinated-step allocation follow-up

Each row covers 2,000 public steps without emission and 2,000 with emission. The independent case emits an eager InGaAs detector frame and a chopped observation. The coordinated cases share a captured optical prefix and emit two observations. The `shared-detector` case also applies the same eager detector to the first branch. Device counts span all 4,000 public steps. Each separate 2,000-call standalone validation used zero host and device bytes. [Measurement totals](allocation-followup.csv)

| Backend and observations | Host bytes without emission, before → after | Host bytes with emission, before → after | Device allocations, before → after |
| --- | ---: | ---: | ---: |
| CUDA independent with detector | 0 → 0 | 1,216,064 → 0 | 0 → 0 |
| CUDA coordinated with detector | 0 → 0 | 1,216,000 → 0 | 0 → 0 |
| AMDGPU coordinated | 4,736,000 → 0 | 4,736,000 → 0 | 8,000 → 0 |
| AMDGPU coordinated with detector | 4,736,000 → 112 | 4,736,000 → 0 | 8,000 → 0 |

CUDA's recurring 608 host bytes per detector emission came from device-copy lookups, broadcast setup, and views constructed for null readout correction. The detector now writes scaled photon rates in one kernel and publishes the completed frame using managed CUDA copies. In four Nsight Systems samples per revision, device-to-device copies fell from three to two per emission. Each emission dispatched 13 kernels and made 12 CUDA synchronization calls. An intermediate run still allocated 6,416 bytes over 2,000 emissions. Holding the response stream pending reproduced allocations in CUDA.jl's cooperative-wait worker. The nested response now uses the prepared stream wait. A regression checks stream readiness inside the callback and warmed host allocation with work deliberately pending. [CUDA emission test](../../../../test/cuda_external_pupil_execution.jl)

AMDGPU previously allocated 2,368 host bytes and two device buffers totaling 4 bytes per coordinated step. Shared-input comparison now uses persistent reduction flags and the same prepared kernels as CUDA. With the detector enabled, a second run recorded the 112 bytes in the emitting phase instead. Expiring AMDGPU.jl's memory-pool statistics before a warmed operation reproduced exactly 112 host bytes in standalone validation, an emitting step, and a nonemitting step, each with zero device allocations. Allocation stacks led to the dependency's periodic eager-GC refresh at the required status wait. Its pool lookup and HIP memory-attribute queries account for the allocations. [Related memory-pool probe](../2026-12-09-hil-command-copies/README.md#allocations-and-outputs)

The follow-up baseline is `6b281c1a`. The independent AMDGPU and coordinated intensity-only CUDA baseline numbers come from the preceding measurements at the same runtime source hash. The CSV records each measured runtime diff against the driver's reference revision below. Run the allocation command with no scenario for the independent case, or append `shared` or `shared-detector` for the coordinated cases. Both coordinated cases use the Proper environments described below. [Detector frames and total flux against CPU](validation.md#detector-and-coordinated-step-allocation-follow-up)

## Reproduction

Use the [CUDA environment](../2026-12-09-gpu-launch-review/cuda-environment.tar.gz) and [AMDGPU environment](../2026-12-09-gpu-launch-review/amdgpu-environment.tar.gz) as dependency locks. Resolve their AOS path against the checkout being measured. The baseline is `fffab9086b581fcfb83c4adba4e8118426c92c44`. The allocation outputs record the checkout revision and SHA-256 of the source diff against that baseline.

The test host used Linux 6.12.117 and Julia 1.13.4 with one Julia, BLAS, and FFT provider thread. The NVIDIA GeForce RTX 3080 used driver 620.70.06, CUDA 13.5, CUDA.jl 6.6.0, KernelAbstractions 0.10.9, and Nsight Systems 2026.3.2. The integrated AMD Radeon used ROCm 7.2.1, AMDGPU.jl 2.9.2, KernelAbstractions 0.10.1, rocprofv3 1.1.0, and `HSA_OVERRIDE_GFX_VERSION=10.3.0`.

From this directory, set `cuda_env` and `amd_env` to the prepared projects, `rev` to the revision label, and `work` to an existing output directory.

```bash
julia --startup-file=no --compiled-modules=existing -t1 \
  --project="$cuda_env" measure.jl cuda allocations "$work/$rev-cuda.toml"

export LD_LIBRARY_PATH="/opt/rocm/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export HSA_OVERRIDE_GFX_VERSION=10.3.0
julia --startup-file=no --compiled-modules=existing -t1 \
  --project="$amd_env" measure.jl amdgpu allocations "$work/$rev-amdgpu.toml"

mkdir -p "$work/trace-$rev-cuda" "$work/trace-$rev-amdgpu"
nsys profile --trace=cuda,nvtx --sample=none --cpuctxsw=none \
  --capture-range=cudaProfilerApi --capture-range-end=stop --cuda-graph-trace=node \
  --cuda-trace-all-apis=true --export=sqlite --force-overwrite=true \
  --output="$work/trace-$rev-cuda/external-pupil" \
  julia --startup-file=no --compiled-modules=existing -t1 \
  --project="$cuda_env" measure.jl cuda trace

rocprofv3 --sys-trace --log-level error --selected-regions --output-format csv \
  --output-directory "$work/trace-$rev-amdgpu" -- \
  julia --startup-file=no --compiled-modules=existing -t1 \
  --project="$amd_env" measure.jl amdgpu trace

python3 summarize.py "$work" baseline final baseline-single final-single \
  baseline-shared final-shared > trace-counts.csv
```

For the single-observation trace, append `single` to the Julia driver arguments and use the corresponding `baseline-single` or `final-single` output directory label. For coordinated traces and allocation runs, append `shared` and use `baseline-shared` or `final-shared`. The coordinated projects also include Proper 0.4.4, using commit `751164245c157f74d0d8170c16d549e05acc62d4` on CUDA for CUDA 6.6 support and the published package tree `2a3a14e6946b7843df111b1ce94a1c208a080f47` on AMDGPU.
