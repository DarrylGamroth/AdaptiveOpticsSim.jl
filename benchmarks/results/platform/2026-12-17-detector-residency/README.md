# Detector residency and CUDA regression checks

On main at `f0521fb1` in the AdaptiveOpticsSim.jl checkout, with the
local ES-04 detector changes and the rectangular Pyramid capacity fix.
The review draft and unrelated untracked FFT-pairs results predated this work.
No instrument configuration or instrument-specific implementation changed.

## Where the frame lives

Standalone acquisition selects noise, readout correction and output separately.
The [trace workload](transfers.jl) uses a 64 × 64 Float32 frame. Each
synchronized range runs once after warmup. The [counts](transfers.csv) come
from ROCprofiler HIP calls and dispatches on Radeon 680M and Nsight Systems
CUDA activities and graph launches on RTX 3080.

| Stage | Radeon kernels | HIP copy calls | CUDA kernels | CUDA copy activities |
| --- | ---: | ---: | ---: | ---: |
| Prepared counter, Poisson then Gaussian | 4 | 0 | 4 | 0 |
| MersenneTwister, Poisson then Gaussian | 4 | 3 | 2 | 0 |
| Reference-row correction | 2 | 2 | 2 | 0 |
| Saturation, 12-bit quantization and UInt16 output | 4 | 0 | 4 | 0 |
| Captured noisy CMOS acquisition | 6 | 0 | 6 | 0 |

Each captured acquisition used one graph launch and reproduced the first
frame after reset. Each standalone pair of counter draws advanced its
sequence twice. The Radeon caller RNG preserves Julia's sequence using a
Poisson round trip and a Gaussian upload. The correction also makes a
round trip. A host mirror can therefore be necessary for one stage while
the others stay on the device. The integrated Radeon trace exposed
`hipMemcpyWithStream` calls without a separate DMA trace. These are API
counts. Neither trace measures DRAM traffic, cache hits or physical bandwidth.
The captured path was already resident for this configuration.

Capture checks the actual fixed storage, including a one-word counter and
any required correlated CMOS noise scratch. The old integer test accepted
an 8-bit ADC with Int8 storage. Its highest code, 255, exceeds 127.
Admission now checks the maximum code against the destination and checks
the frame's floating-point precision before a fused conversion.

## Application replay

The [existing driver](../2026-12-16-splitmix-graphs/run.jl) reads generated
YAML from adaptive-optics-simulations at `63de4419` with existing local
edits. All [input hashes](../2026-12-16-splitmix-graphs/inputs.sha256)
matched. The generated graph resolves to prepared AOS nodes. For example,
[detector nodes](../../../../src/algorithm_graphs/nodes/detectors.jl)
prepare the acquisition, check capture support, then enqueue it on replay.
Standalone host fallback tests cover cases that capture rejects.

| Workload | Captured AOS nodes | Timed samples | Median ms | p95 ms | Max ms | Host bytes by block | Device allocations |
| --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| [GPI2 optical-reference](yaml-gpi2.csv) | 12/12 | 192 steps | 3.865 | 3.910 | 3.939 | 6 × 0 | 0 |
| [SPIDERS fitted, no ghosts](yaml-spiders.csv) | 6/6 | 48 exposures | 26.394 | 27.300 | 27.910 | 5 × 0, then 288 | 0 |

All 42 product checksums and L1 sums matched the [earlier CUDA run](../2026-12-16-splitmix-graphs/paired/cuda-after-checks.csv)
exactly. GPI2 covers steps 1, 2 and the last step, including the complex
science field, science intensity, photon rate, EMCCD output, formatted
frame and OPD. SPIDERS verifies command changes, timestamps, chop order,
four frames and ten pupil and mirror samples each. Both reset exactly.
SPIDERS uses five midpoint samples per exposure, a CPU clocked source,
three optical branches and two detector graphs with photon noise off.
The counts exclude the CPU source. Neither run includes RTC transport.
Each timed block follows an untimed block of the same size. The p95 uses
inclusive linear interpolation. These single-revision measurements check
replay and reproducibility. They cannot establish a speedup.

### SPIDERS allocation follow-up

In a fresh process, 64 blocks of eight measured exposures reproduced
288 process-wide host bytes in blocks 3 and 54. All other blocks reported
zero and there were no device allocations. Both events had one allocation
with the following stack in CUDACore 6.6.0 and Julia 1.13.5.

```text
drain_retired_periodically  resources/lifecycle.jl:353
wait / _trywait(Timer)      asyncevent.jl:203,180
preserve_handle             libuv.jl:65
setindex! / rehash!         iddict.jl:82,62
ijl_idtable_rehash          iddict.c:22
Memory{Any}                 272 bytes reported by Profile.Allocs
```

CUDA's background task waits on a one-second resource cleanup timer.
Julia grew its handle table while preserving that timer. No allocation
stack came from the AOS exposure path. The original 288-byte event was
unprofiled, so its attribution remains an inference. The follow-up again
matched all 42 checksums. Profiling times are excluded from the table.

To repeat, load Profile in a copy of the driver, skip the stdin waits and
set the SPIDERS block count to 64. Wrap the measured call as follows.
Fetch the allocation stacks outside the sample when the byte count is positive.

```julia
Profile.Allocs.clear()
Profile.Allocs.@profile sample_rate=1.0 begin
    host = @allocated sample!(times, step!)
end
if host > 0
    for allocation in Profile.Allocs.fetch().allocs
        display(allocation.stacktrace)
    end
end
```

## How the optical operations save memory

- [Pyramid modulation](../../../../src/wfs/pyramid/optics.jl) factors each
  tilt into exp(i a x) exp(i b y). A GPU thread multiplies two factors
  when forming its field sample. The amplitude weight remains separate.
  For example, 24 ComplexF32 phase maps on a 240 × 240 pupil take
  11,059,200 bytes. Two sets of 24 vectors take 92,160 bytes. Each vector
  element can be reused across a row or column. This is a 120-fold
  reduction in phase table storage, with one extra complex multiply.
- [Radeon FFT callbacks](../../../../ext/amdgpu/pyramid.hip) return zero
  outside the pupil support and multiply by the mask when loading the
  inverse FFT. This avoids writing and rereading a masked spectrum.
  For eligible intensity-only batches the final store scales the real
  and imaginary parts before squaring. A downstream consumer of complex
  phase still needs the ordinary complex output.
- [Atmospheric intensity](../../../../src/atmosphere/atmospheric_field_propagation.jl)
  writes the first weighted field's squared magnitude directly, then adds
  the rest in wavelength order. This eliminates the zero fill and the
  first read of that zero plane. For a 1024 × 1024 Float32 output this
  saves 8 MiB of logical array accesses. Each field already carries the
  source weight. Applying it again here would change the flux.

These examples apply when a graph selects the corresponding operation
and storage layout. A graph that already calls the layered wave enqueue
helper bypasses the standalone atmospheric intensity loop.

## Regression coverage

Julia 1.13.5 on Linux x86-64, one Julia, BLAS and FFT thread. The project's
Julia 1.13 minimum excludes 1.10 LTS. CUDA.jl 6.6.0 with driver 620.70.06,
AMDGPU.jl 2.13.1 with local ROCm 7.2.1, KernelAbstractions 0.10.9 and
AdaptiveOpticsCalibration 0.18.1. Application dependencies include Proper
0.4.7 (`9df4ed4`), PipeWireAORTC 0.9.1 and AdaptiveOpticsSimPipeWireHIL 0.6.1.

- Before ES-04, the full CUDA runner passed 4,710 checks. The separate CUDA
  batch policy suite exposed the square-only check on a 3072 × 3071
  capacity query. The fix preserves square workspace validation. The four
  focused Pyramid suites then passed 3,582 checks including CPU controls.
- With ES-04, the CPU strategy, detector, InGaAs and KA selectors passed
  4,284 checks and WFS common passed 1,103. Focused detector replay,
  correction and hardware checks passed 354 on CUDA and 414 on AMDGPU
  including AMD extension checks. Counts include repeated setup checks.
  The tests exercise seeded matrices and cubes, the next draw, poisoned
  mirrors, ADC limits, invalid storage, stream parity and reset.

## Standalone atmospheric completion on CUDA

Repeating the [ES-03 experiment](../2026-12-16-atmosphere-completion/README.md)
against `dc0f62a2` gave the same before and after wait counts as Radeon in
all 24 cells. Two-wavelength intensity with infinite screens and zero
Fresnel drift dropped from seven explicit waits to one. Each image needs
one completion wait. A geometric field stays stream-ordered and a Fresnel
field waits once.

CUDA host allocation measurements for one warmed call differ from the
Radeon results. The moving and infinite screen results agreed. Only the
two-wavelength column changed between revisions.

| Model | Prepared field B | Caller field B | One wavelength B | Two wavelengths B |
| --- | ---: | ---: | ---: | ---: |
| Geometric or zero drift | 880 | 912 | 880 | 2,080 → 1,920 |
| Fresnel, 300 m | 560 | 592 | 560 | 1,440 → 1,280 |

To reproduce in an isolated process, use the [wait probe](../2026-12-16-atmosphere-completion/waits.jl)
with CUDA in place of AMDGPU and `CUDABackend()` for the telescope.
Replace the counting method with the following to preserve the CUDA
extension's blocking behavior. Pass `baseline` for the parent revision.

```julia
function Backends.synchronize_backend!(style::Backends.AcceleratorStyle{CUDA.CUDABackend};
        blocking::Bool=true)
    waits[] += 1
    CUDA.synchronize(; blocking)
    return nothing
end
```

These allocations are for the standalone API. Captured layered propagation
already enqueues its internal wave operation directly.

## Reproduction

Use fresh output directory `run` and Julia projects `cu`, `amd` and `app`
pointing to this checkout. Use test/cuda for `cu` and the
[application environment instructions](../2026-12-16-splitmix-graphs/README.md)
for `app` (CUDA) and `amd` (AMDGPU). Set PIPEWIREAO_PREFIX to the local
PipeWireAO artifact. The resolved manifests are retained locally outside
version control. Their SHA-256 digests in that order are

```text
cu   ffc714ce4cca3e1691c650519c7c53b8ed3beae6a5f3636b010385dc18766d3d
amd  2ca941a10ac540e312c81690dfc2f0d77e55c7965a774742fea9f3bcedc65054
app  3911b977aea2e8a25aa8058232b5f79708961f4a6166ac78b571447214525846
```

Run from the AOS root with the Julia caches warmed.

```bash
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_LOAD_PATH="@:@stdlib"
export HSA_OVERRIDE_GFX_VERSION=10.3.0 ROCM_PATH=/opt/rocm
here=benchmarks/results/platform/2026-12-17-detector-residency
graphs=benchmarks/results/platform/2026-12-16-splitmix-graphs
apps=$(realpath ../adaptive-optics-simulations)
julia_bin=$(julia --startup-file=no -e 'print(joinpath(Sys.BINDIR,"julia"))')
j=("$julia_bin" --startup-file=no --compiled-modules=existing)
"${j[@]}" --project=. test/runtests.jl execution-strategies detectors ingaas-detector-node ka-cpu
"${j[@]}" --project=. test/runtests.jl wfs-common
"${j[@]}" --project="$cu" test/runtests_cuda.jl
for suite in modulation_batch_policy fft_layout modulation_batches separable_modulation
do
    "${j[@]}" --project="$cu" "test/cuda/$suite.jl"
done

for env in "$cu" "$amd"
do
    "${j[@]}" --project="$env" -e '
        radeon = Base.find_package("AMDGPU") !== nothing
        if radeon
            import AMDGPU
        else
            import CUDA
        end
        include("test/runtests_gpu_target_common.jl")
        B = radeon ? Backends.AMDGPUBackendTag : Backends.CUDABackendTag
        @testset "Detector replay" begin
            require_backend_target!(B)
            storage = Backends.gpu_backend_array_type(B)
            radeon && test_detector_stage_storage(backend_selector(B), storage)
            run_captured_detector_replay_smoke(B)
            run_optional_detector_readout_parity_checks(storage, backend_selector(B))
        end
        run_gpu_detector_target(B)
        radeon && include("test/amdgpu/extension_coverage.jl")'
done

"${j[@]}" --project="$cu" "$here/transfers.jl" cuda
nsys profile --trace=cuda,nvtx --sample=none --cpuctxsw=none \
    --capture-range=cudaProfilerApi --capture-range-end=stop --cuda-graph-trace=node \
    --cuda-trace-all-apis=true --export=sqlite --output="$run/detector" \
    "${j[@]}" --project="$cu" "$here/transfers.jl" cuda trace
(
    export LD_LIBRARY_PATH=/opt/rocm/lib
    "${j[@]}" --project="$amd" "$here/transfers.jl" amdgpu
    /opt/rocm/bin/rocprofv3 --hip-trace --kernel-trace --memory-copy-trace \
        --marker-trace --selected-regions --output-format csv \
        --output-directory "$run/trace" --output-file detector -- \
        "${j[@]}" --project="$amd" "$here/transfers.jl" amdgpu trace
)
python3 -B "$here/report.py" "$run" | diff -u "$here/transfers.csv" -
(cd "$apps" && sha256sum -c -) < "$graphs/inputs.sha256"
printf 'run\n%.0s' {1..14} | taskset -c 2,4,6,8 "${j[@]}" --project="$app" \
    "$graphs/run.jl" cuda "$apps" "$run/yaml"
cmp "$graphs/paired/cuda-after-checks.csv" "$run/yaml-checks.csv"
```
