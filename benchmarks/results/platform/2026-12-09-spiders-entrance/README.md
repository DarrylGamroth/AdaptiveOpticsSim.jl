# SPIDERS entrance staging and shared-input validation

The baseline is AdaptiveOpticsSim `37f71af991eb5991f2fb8bd1593cfaf804cc05f3`. The candidate copies centered OPD and amplitude in one GPU kernel. Preparation and reset zero the amplitude border. A live DM can overwrite the OPD border, so each padded entrance still clears the OPD plane. Centered and interpolated pupils now use the same field formation code. Both revisions use the ordinary 20-step coordinated prefix and capture four coordinated graph nodes. CUDA also prepares the independent optical trains. [Replay](../2026-12-09-full-prefix/spiders/replay.jl)

The model is monochromatic at 1024 × 1024 and uses the SPIDERS instrument pinned at simulations revision `321af0da7231597ce1a279a67e7607f76213a5e4`. Four validation submissions vary pupil and DM inputs. Three use the shared prefix. The third gives LLOWFS a different DM surface and exercises the independent LLOWFS and fringed SCC paths. The replay checks three fields at the fork, two independent branch fields, 11 optical images, and eight noiseless detector images against independently stepped CPU trains. The relative L2 limit is 10⁻⁴ and the relative field energy or image flux limit is 2 × 10⁻⁵.

## Device activity

The profilers captured four complete matched frames per variant, alternating SCC phase. Nsight Systems used CUDA graph node tracing. ROCprofiler recorded native copy activity and GPU dispatches. The ROCprofiler database supplies directions and byte sizes, including the small host/device copies implemented by ROCclr kernels and correlated to their HIP copy calls. Those ROCclr kernels are part of the total dispatch count. [Per-frame device counters](trace-counts.csv)

| GPU | Kernel dispatches | CUDA memset nodes | H2D copies / bytes | D2H copies / bytes | D2D copies / bytes |
| --- | ---: | ---: | ---: | ---: | ---: |
| GeForce RTX 3080 | 192 → 191 | 5 → 4 | 8 / 249,712 | 7 / 1,006 → 7 / 842 | 0 / 0 |
| Radeon 680M | 266 → 264 | — | 8 / 249,712 | 7 / 1,006 → 7 / 842 | 0 / 0 |

All four marked frames agreed for each variant on each GPU. The traces show two packed-array staging kernels replaced by one combined entrance copy on both devices. CUDA drops one 4 MiB device memset. AMDGPU drops one ROCclr fill kernel, already reflected in its dispatch delta. The D2D column counts native memcpy records. Publication still copies six Float32 planes through GPU kernels for 13,301,320 logical bytes per matched frame. Those six dispatches are included in the total on each device. CUDA launches them as graph kernel nodes and AMDGPU launches them individually. Both traces recorded zero graph memcpy nodes.

Across the four marked frames per variant, the median sum of the profiled entrance clear and copy durations fell from 18.064 to 9.264 µs on the RTX 3080 and from 212.819 to 97.182 µs on the Radeon 680M. [Entrance staging activity by frame](entrance-activity.csv)

The six 41,616-byte H2D transfers stage the external 102 × 102 Float32 OPD and amplitude planes for the three bound optical graphs. Two 8-byte transfers feed the exposure overlap values. The shared DM-validation readback moves from 292 to 128 bytes. The dedicated flag buffer adds 128 bytes of retained storage on each of host and device. The remaining D2H activity includes three 4-byte pixel-integration status checks and optical intensity validation buffers for LLOWFS and SCC. Full-field and detector snapshots are taken during the parity submissions preceding the four profiled frames and the timing loop.

## Timing and allocations

Fresh unprofiled Julia processes ran in baseline-first and candidate-first order on each GPU. Each process discarded 128 matched warmup frames and timed each subsequent submission through both camera callbacks, with one frame in flight. The instrument model timestamp advances by 10 ms per frame. The phases alternate every frame. Allocation probes had eight additional warmup submissions and 32 measured submissions per process. The timings are closed-loop frame service times for the warmed replay. The pooled table uses sample medians and nearest-rank tail percentiles.

| GPU | Timed frames per variant | Median | p95 | p99 |
| --- | ---: | ---: | ---: | ---: |
| GeForce RTX 3080 | 1,200 | 4.491 → 4.518 ms | 4.530 → 5.232 ms | 4.575 → 6.586 ms |
| Radeon 680M | 256 | 75.505 → 76.188 ms | 80.735 → 90.710 ms | 80.820 → 100.024 ms |

The RTX median rose by 0.66% in baseline-first order and 0.59% in candidate-first order. The first candidate p99 was 7.171 ms and the second was 4.685 ms. The corresponding baseline p99 values were 4.552 ms and 4.607 ms. Other CUDA jobs were visible during preparation of the first pair. Driver samples taken once per second around the reverse-order timing windows showed the replay as the only sampled compute process.

The Radeon median rose by 3.08% in baseline-first order and 5.49% in candidate-first order. Its candidate p99 was 80.812 ms in the first pair and 100.034 ms in reverse, while the baseline p99 was about 80.82 ms in both pairs. The Radeon process samples showed one KFD client per timing window. [Per-process measurements in launch order](runs.csv) · [Pooled measurements](pooled.csv)

All 256 warmed allocation probes reported zero device allocations. Julia reported zero host allocations in all candidate probes and in 127 of 128 baseline probes. One Radeon baseline probe recorded seven host allocations totaling 112 bytes. All ten sampled candidate fields were byte-identical to their same-device baseline fields, including both independent-path fields on each device. All five field and 19 image comparisons against the CPU references returned identical errors across the traced and timed runs on each GPU. [Field comparisons](field-deltas.csv) · [Allocation probes and CPU-reference errors](runs.csv)

## Focused validation

The focused suites passed 863 CPU, 1,874 CUDA and 1,732 AMDGPU assertions in the reported test sets. In Float32 and Float64 the tests compare the centered complex field with amplitude × exp(i 2π OPD / λ), change the pupil and live DM, then reset and reproduce the first image. The GPU suites also check direct submission after a matched step, failed and pending graph admission, independent propagation, and recovery after reset. [Entrance tests](../../../../test/proper/prepared_train.jl) · [Shared submission and exposure tests](../../../../test/external_pupil_optics_fixture.jl) · [DM and pupil validation flags](../../../../test/amdgpu_proper_runtime_opd.jl)

The two-branch 32 × 32 regression fixture ran 2,000 warmed public steps with matching DM inputs and another 2,000 with a different DM surface in the second branch on each GPU. Each run included 1,000 emitting and 1,000 nonemitting steps. CUDA and AMDGPU both recorded zero Julia host bytes and zero device allocations in both modes. The driver asserts which propagation path ran. [Matched and independent step driver](../2026-12-09-external-pupil-validation/matched_prefix.jl)

## Platform and reproduction

The AMD Ryzen 7 6800H host ran Debian 13.7 and Linux 6.12.117 with Julia 1.13.4, PipeWireAORTC 0.7.44, and Proper 0.4.4. CUDA 6.6.0 and KernelAbstractions 0.10.9 ran on logical CPU 4 with a GeForce RTX 3080, driver 620.70.06, Nsight Systems 2026.3.2, and a local Proper checkout at `751164245c157f74d0d8170c16d549e05acc62d4`. AMDGPU 2.9.2 and KernelAbstractions 0.10.1 ran on logical CPU 6 with a Radeon 680M, ROCm 7.2.1, ROCprofiler 1.1.0, `HSA_OVERRIDE_GFX_VERSION=10.3.0`, and Proper registry tree `2a3a14e6946b7843df111b1ce94a1c208a080f47`. Both cores used the `powersave` governor. Julia, BLAS, and the FFT provider each used one thread.

The local archive at `../archives/aos-spiders-entrance-20261209` has the source diff and checksum, dependency locks, launch logs, device traces, raw timings, allocation probes, CPU comparison values, host telemetry, and saved complex fields. The original replay driver and locks come from the [full-prefix replay](../2026-12-09-full-prefix/spiders/README.md) and [static-mask study](../2026-12-09-static-train-masks/README.md).

From the candidate checkout, prepare the two detached checkouts at the paths pinned in the archived environments. The archive must contain the preserved runner and environment locks. The run labels must be unused.

```bash
archive=$(realpath ../archives/aos-spiders-entrance-20261209)
pins="$HOME/.codex/worktrees/aos-spiders-entrance"
study="$PWD/benchmarks/results/platform/2026-12-09-full-prefix/spiders"
git worktree add --detach "$pins/AdaptiveOpticsSim.jl" 37f71af9
git -C ../adaptive-optics-simulations worktree add --detach \
  "$pins/adaptive-optics-simulations" 321af0da
ln -s "$pins/adaptive-optics-simulations" "$archive/simulations"

for backend in cuda amdgpu; do
  for variant in baseline candidate; do
    bash "$archive/run.sh" "$study" "$archive" "$archive/$variant-instrument-env" \
      "$backend" "$variant" "$backend-replay-$variant" trace
  done
done

for backend in cuda amdgpu; do
  bash "$archive/run-timing-set.sh" "$PWD" replay1 "$backend:baseline" "$backend:candidate"
  bash "$archive/run-timing-set.sh" "$PWD" replay2 "$backend:candidate" "$backend:baseline"
done
```
