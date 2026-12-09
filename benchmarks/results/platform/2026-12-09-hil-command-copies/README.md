# Three-port HIL command copies on CUDA and AMDGPU

A captured, deterministic graph receives three Float32 command ports of 512, 8, and 52 bytes through the public HIL API. Each port drives its own modal OPD expansion. The HIL frame is the 768-byte DM output. The fixture traces four warmed cycles each with ordinary pageable Arrays and pre-pinned Arrays for the three command sources. The host frame and reset snapshot buffers are pageable in both runs.

Each optimized adoption issued all three host-to-device copies on the prepared graph stream before one host completion wait. Command restoration during reset and the device-to-host snapshot during HIL preparation also issued their three copies before one completion wait.

| Phase | Copy API calls per invocation | CUDA event synchronizations before → after | AMD HIP stream synchronizations before → after |
| --- | ---: | ---: | ---: |
| Adopt pageable commands | 3 | 3 → 1 | 3 → 1 |
| Adopt pre-pinned commands | 3 | 6 → 1 | 3 → 1 |
| Complete graph step and stage frame | 1 | 2 → 2 | 3 → 2 |
| Reset and restore initial commands | 3 | 5 → 3 | 5 → 3 |
| Copy initial commands into reset snapshot | 3 | 3 → 1 | 6 → 1 |

The reset row includes two graph reset synchronizations in each backend. In a complete cycle with pageable command buffers the traced synchronization calls fell from five to three on CUDA and from six to three on AMDGPU. One graph completion and one frame-copy completion remain in the optimized cycle before the caller writes its response.

**CUDA.** The transfer API was `cuMemcpyAsync` throughout. The pinned baseline included one extra wait inside CUDA.jl per source. Nsight recorded ordinary frame and command copies on stream 15, pre-pinned cycles on stream 17, and snapshot copies on stream 19. The optimized adoption wait includes both polling and one `cuEventSynchronize` call from CUDA.jl's completed-stream bookkeeping. The pageable adoption ranges contained 12–17 `cuStreamQuery` calls before and 5–7 after. The pinned ranges contained 23–28 before and 8–9 after. Query counts vary with scheduling and profiler overhead.

**AMDGPU.** The transfer API changed from `hipMemcpyWithStream` to `hipMemcpyAsync`. In baseline adoption rocprofv3 recorded three HSA signal waits inside the copy APIs and three additional waits in the same region. Optimized pageable and pinned adoption had one HSA signal wait after the three copy calls in each region. The optimized pageable device-to-host snapshot still had three HSA signal waits inside `hipMemcpyAsync` calls. The HIP runtime can stage pageable memory synchronously. The ROCm trace reported transfer work as `__amd_rocclr_copyBuffer` dispatches. The pageable stream and queue were 2 and 3, the pinned stream and queue 3 and 4, and the snapshot stream and queue 4 and 4. A separate GDB capture matched the HIP launch, copy, and wait stream arguments to the Julia graph context in each phase. [Trace counts and API order](trace-counts.csv) · [HIP API argument extract](hip-streams.csv)

## Allocations and outputs

Each unprofiled allocation run measured 12,000 warmed pageable adoptions and 12,000 warmed full cycles through the public API. The final optimized measurements recorded zero Julia host bytes and zero GPU-package device allocations on both backends. A previous optimized AMDGPU run recorded one 112-byte host allocation across 12,000 cycles. The forced refresh probe expired AMDGPU.jl's memory-pool statistics immediately before a warmed operation and measured 112 Julia host bytes in either adoption alone or the whole cycle. The refresh occurs on a roughly ten-second schedule under the dependency's eager GC policy. The baseline CUDA adoption measurement recorded 288 incidental host bytes in one run and zero in another. The probe did not attribute those CUDA allocations. All measured device allocator counters remained zero. [CUDA baseline](baseline-cuda.toml) · [CUDA optimized](optimized-cuda.toml) · [AMDGPU baseline](baseline-amdgpu.toml) · [AMDGPU optimized](optimized-amdgpu.toml)

In the transfer fixture all three output arrays match the exact CPU formula before adoption, after replacing the host command values immediately upon return from adoption, and after reset to the initial commands. Baseline and optimized SHA-256 digests match on both GPUs.

In the noiseless Shack–Hartmann CCD fixture, all nine frames on each GPU matched their pre-change frames byte for byte. Each port changed the image when adopted, and reset reproduced the initial image. The sampled 1 m pupil transmits 208 of 256 cells. At unit quantum efficiency, the expected charge per frame is (208/256 m²) × (2 × 10⁸ photons m⁻² s⁻¹) × (0.001 s) = 162,500 photoelectrons. All pixels were nonnegative and both GPUs agreed with this budget. The maximum relative difference in total charge against the independently stepped CPU graph was 6.27 × 10⁻⁸ on CUDA and 1.20 × 10⁻⁸ on AMDGPU. [CCD frame digests](ccd-parity.csv) · [Optical CCD fixture](../../../../test/gpu_hil_command_adoption.jl)

## Reproduce

The baseline was `8632fc9d0c2588c5f30a851605ba141b3735a3df`. The optimized TOML records the diff digest of the three transfer implementation files against that commit. The host ran Debian 13 and Linux 6.12.117 with Julia 1.13.4 and one Julia, BLAS, and FFT provider thread. The NVIDIA RTX 3080 used driver 620.70.06, CUDA 13.5.0, CUDA.jl 6.6.0, KernelAbstractions 0.10.9, and Nsight Systems 2026.3.2. The integrated AMD Radeon used ROCm 7.2.1, AMDGPU.jl 2.9.2, KernelAbstractions 0.10.1, rocprofv3 1.1.0, and `HSA_OVERRIDE_GFX_VERSION=10.3.0`. These are API counts and allocation measurements. Trace durations do not establish an unprofiled cycle latency.

Use the [transfer fixture](hil_command_copies.jl) with a `cuda_env` and `amd_env` resolved against each checkout. The saved projects and manifests match the measured package versions. Extract each archive under `test/<environment>` in the checkout under test so its relative AOS path resolves. [CUDA environment](../2026-12-09-gpu-launch-review/cuda-environment.tar.gz) · [AMDGPU environment](../2026-12-09-gpu-launch-review/amdgpu-environment.tar.gz) Run the following from this evidence directory, with `rev` set to `baseline` or `optimized` and `work` set to an empty directory for the first revision. Keep the CUDA and AMD profiler exports in their respective subdirectories.

```bash
julia --startup-file=no --compiled-modules=existing -t1 \
  --project="$cuda_env" hil_command_copies.jl cuda allocations "$rev-cuda.toml"

export LD_LIBRARY_PATH="/opt/rocm/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export HSA_OVERRIDE_GFX_VERSION=10.3.0
julia --startup-file=no --compiled-modules=existing -t1 \
  --project="$amd_env" hil_command_copies.jl amdgpu allocations "$rev-amdgpu.toml"

mkdir -p "$work/trace-$rev-cuda" "$work/trace-$rev-amdgpu"
nsys profile --trace=cuda,nvtx --sample=none --cpuctxsw=none \
  --capture-range=cudaProfilerApi --capture-range-end=stop --cuda-graph-trace=node \
  --cuda-trace-all-apis=true --export=sqlite --force-overwrite=true \
  --output="$work/trace-$rev-cuda/hil" \
  julia --startup-file=no --compiled-modules=existing -t1 \
  --project="$cuda_env" hil_command_copies.jl cuda trace

rocprofv3 --sys-trace --log-level error --selected-regions --output-format csv \
  --output-directory "$work/trace-$rev-amdgpu" -- \
  julia --startup-file=no --compiled-modules=existing -t1 \
  --project="$amd_env" hil_command_copies.jl amdgpu trace

# Use the actual Julia executable with GDB when julia points to the juliaup launcher.
gdb -q -nx -batch -x hip-streams.gdb --args "$julia_bin" \
  --startup-file=no --compiled-modules=existing -t1 \
  --project="$amd_env" hil_command_copies.jl amdgpu trace \
  > "$work/hip-streams-$rev.log" 2>&1
```

After both revisions, run `python3 summarize_traces.py "$work" .`. The x86-64 GDB script and summarizer read HIP arguments at the runtime implementation entry points. The stream extract replaces per-process addresses with their prepared graph roles.
