# Can the CPU Pyramid inverse write directly into the final layout?

Keep the [blocked return transpose](../2026-12-23-masked-axis/README.md).
The experiment for [#500](https://github.com/DarrylGamroth/AdaptiveOpticsSim.jl/issues/500)
removed the explicit scatter, but every complete simulation slowed down.

## What changed in the experiment

The first FFT, active-column gather and sampled mask are unchanged.
A native FFTW guru plan transforms 32 adjacent x frequencies at a time.
It reads y with unit stride from the disposable tile and writes directly
to the physical field with stride n. Successive x frequencies have input
stride n and output stride 1. The tile has already consumed all inputs
that the output overwrites. This works with distinct and shared fields.

The planner may still reorganize memory. At 2048² its printed plan
included an indirect output step with a tiled transpose. Each worker
keeps its existing n × 64 or n × 32 ComplexF32 tile (at most 1 MiB).
The experiment adds a plan, using a disposable n × n matrix at planning
time (up to 32 MiB per call). These figures exclude native planner and
execution storage. The experiment uses private FFTW.jl bindings only in
the benchmark process.

A second operator experiment kept both transforms in the physical field
and used the logical mask. With eight concurrent 2048² transforms the
best tested strided slab took 25.69 ms against 14.46 ms for the tiled
operator. The sweep used widths 16, 32, 64, 128, 256 and the full grid,
512 active columns and 24 repeats per width. A separate pilot combining
the final radix-two butterfly with scatter took 14.50 ms against 14.38 ms.
These operator timings exclude the atmosphere and detector.

## Paired replay

[Per-step measurements](paired.csv) include changing commands, optics
and detector readout. Each plant ran 12 warmups per side followed by
alternating execution order. Timings in ms exclude planning, compilation,
comparisons, transport and feedback. No timed step allocated Julia heap
memory.

| Plant | Pairs | Existing median | Direct median | Change | Existing p95 | Direct p95 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| STARLITE S711 | 32 | 92.977 | 96.882 | +4.20% | 100.173 | 103.192 |
| GPI2 | 80 | 17.695 | 18.044 | +1.98% | 19.089 | 18.978 |
| REVOLT Copper | 80 | 28.439 | 29.987 | +5.44% | 36.186 | 37.724 |

The two alternatives agreed with an independent ComplexF64 calculation
of n × ifft(fft(field, 2) × mask, 2), with elementwise multiplication,
to relative L₂ error ≤ 1.68 × 10⁻⁷. Checks used 512², 544² and 2048²,
an asymmetric mask, active columns 138–370, NaN padding and both output
ownership modes. Across the paired direct-output runs the OPD matched
exactly. Maximum relative errors were 8.64 × 10⁻⁸ in native intensity,
6.96 × 10⁻⁸ in photon rate and 1.37 × 10⁻⁸ in total flux. Fourteen
STARLITE pixel samples differed by one ADC count. GPI2 and Copper
detector samples matched exactly.

## Reproduction

Linux x86-64 on rtc, Ryzen 9 9950X3D, Julia 1.13.5, FFTW.jl 1.10.0,
AOS 0.4.23, Proper 0.4.10 and HIL 0.6.3. Use the
[simulation environment](https://github.com/DarrylGamroth/adaptive-optics-simulations/tree/6a2560acb7cb6fc0ef07cd424a19a96c4140e4e3/benchmarks/cpu-pipelines)
and generate native FFTW wisdom with the
[pipeline driver](../2026-12-23-cpu-pipelines/replay.jl). From the
simulations root run [paired.jl](paired.jl) in a fresh process. This
runs both complex field checks and the direct-output replay with eight
Pyramid workers, one native FFTW thread per worker and one BLAS thread.
FFTW.PATIENT may select different plans on another run.

```sh
taskset -c 8-15 env CUDA_VISIBLE_DEVICES='' ROCR_VISIBLE_DEVICES='' \
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 julia -t 8,0 --startup-file=no \
  --project="$project" "$results/paired.jl" output.csv "$wisdom" starlite gpi2 copper
```
