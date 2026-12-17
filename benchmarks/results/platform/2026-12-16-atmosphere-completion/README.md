# Atmospheric field completion on Radeon 680M

The [wait counter](waits.jl) measures explicit AOS calls to
`Backends.synchronize_backend!` in each standalone atmospheric operation.
It specializes the Radeon method in an isolated process, increments a counter
and invokes the original method. It drains the stream outside each count.
The counts exclude initialization, driver-internal waits and host reads.
They do not measure frame time. The captured layered pupil graph already
uses the internal wave propagation path directly.

## Measurements

Each row uses two Float32 layers on a 16 × 16 pupil. The bottom layer is at
ground level. The two-wavelength source assigns fractions 0.75 and 0.25
to 750 and 900 nm. The instrument-independent script exercises the prepared
field, a caller-owned field and intensity with one and two wavelengths.

| Screens | Model | Upper layer (m) | Prepared field | Caller field | Mono intensity | Two-wavelength intensity |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Moving | Geometric | 300 | 0 → 0 | 0 → 0 | 1 → 1 | 1 → 1 |
| Moving | Fresnel | 0 | 1 → 1 | 1 → 1 | 2 → 1 | 3 → 1 |
| Moving | Fresnel | 300 | 1 → 1 | 1 → 1 | 2 → 1 | 3 → 1 |
| Infinite | Geometric | 300 | 2 → 0 | 2 → 0 | 3 → 1 | 5 → 1 |
| Infinite | Fresnel | 0 | 3 → 1 | 3 → 1 | 4 → 1 | 7 → 1 |
| Infinite | Fresnel | 300 | 1 → 1 | 1 → 1 | 2 → 1 | 3 → 1 |

One warmed call per cell allocated zero Julia host bytes in both revisions.
Device allocations were not measured. The standalone geometric field remains
stream-ordered. Previously the infinite screen waits occurred before the
final phase multiplication. Standalone Fresnel still waits once for the
completed field, now after any destination copy. Zero drift uses geometric
phase while retaining Fresnel completion.

The spectral loop keeps layer sampling, phase multiplication, FFTs, receiver
multiplication and intensity writes on the same execution stream. No host
read or change of stream intervenes. Each slice already carries its source
weight. The first squared magnitude overwrites the output and subsequent
slices add in wavelength order. One wait completes the image.

## Reproduction

Local `main` at `dc0f62a2` in
`/home/dgamroth/workspaces/codex/AdaptiveOpticsSim.jl` was the baseline.
The candidate was the ES-03 change in the same checkout. The existing review
draft and untracked FFT pair results were outside the measured code.
Use the [Radeon environment](../2026-12-16-radeon-queues/README.md#reproduction)
with local AOS, Julia 1.13.5, AMDGPU 2.13.1 and ROCm 7.2.1, one Julia thread,
one BLAS thread, eager GC and default queue settings. Julia 1.10 LTS is
excluded by the project. CUDA was left idle.

Run the same script in a fresh process against each revision. Pass
`baseline` only for the original revision to print the counts without
enforcing the new limits.

```bash
here=benchmarks/results/platform/2026-12-16-atmosphere-completion
julia --startup-file=no --compiled-modules=existing --project="$env" "$here/waits.jl"
```

## Validation

The [field tests](../../../../test/layered_fresnel.jl) use deterministic
phase screens and independent Fourier sums. They check complex fields,
weighted intensity and total flux, poison caller storage and reject stale
epochs before any write. The graph tests compare streamed and captured
replay on AMDGPU and check reset. CPU passed 2,659 selector checks and
302 field and graph checks. AMDGPU passed 332 field and graph checks
and 40 additional atmosphere checks.

```bash
julia --startup-file=no --compiled-modules=existing --project=. \
    test/runtests.jl execution-strategies core-optics atmosphere ka-cpu
julia --startup-file=no --compiled-modules=existing --project="$env" -e '
    import AMDGPU
    include("test/runtests_gpu_target_common.jl")
    B = Backends.AMDGPUBackendTag
    require_backend_target!(B)
    AMDGPU.allowscalar(false)
    for storage in (Array, AMDGPU.ROCArray)
        @testset "Atmospheric fields and replay $storage" begin
            layered_fresnel_checks(storage)
            layered_graph_checks(storage)
        end
    end
    @testset "Radeon atmosphere" begin
        b = AMDGPUBackend()
        tel = Telescope(; resolution=16, diameter=2, T=Float32, backend=b)
        src = Source(; band=:I, magnitude=0, T=Float32)
        run_optional_atmospheric_field_plan_checks(tel, PupilFunction(tel), src, b)
        run_captured_atmosphere_replay_smoke(B)
    end'
```
