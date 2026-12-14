# Captured Shack–Hartmann Fourier pixel integration

The [standalone Julia benchmark](../../../cuda/fourier_pixels/run.jl) uses the
prepared AOS Shack–Hartmann rate node. The application supplies the optical
parameters. All alternative kernels and dependencies stay in the benchmark.

## Results

Median microseconds per replay on an RTX 3080. Each cell shows **pixels /
frame**. The fused MathDx path only produces a complete frame. The
[recorded run](replay.txt) includes the raw batches and all error metrics.

| Precision | FFT → pixels per axis | Lenslets | AOS | Tile | Dx | Fused |
|---|---|---:|---:|---:|---:|---:|
| Float32 | 16 → 8 | 64 | 6.43 / 12.27 | 3.85 / 9.92 | 7.17 / 12.99 | **8.31** |
| Float32 | 16 → 8 | 256 | 7.03 / 13.75 | 7.33 / 14.32 | 8.12 / 14.85 | **10.49** |
| Float32 | 16 → 8 | 1,024 | 11.98 / **23.32** | 18.03 / 29.64 | 11.98 / 23.42 | 24.32 |
| Float32 | 120 → 22 | 256 | 146.33 / **370.42** | 362.82 / 589.03 | 145.25 / 374.59 | — |
| Float64 | 16 → 8 | 256 | 21.25 / **44.99** | 24.67 / 48.77 | — | — |
| Float64 | 120 → 22 | 256 | 1,639.50 / 2,735.71 | 843.25 / **1,941.64** | — | — |

Fused MathDx reduced Float32 frame time by 32.3% and 23.7% at 64 and 256
small lenslets. Its advantage disappeared at 1,024. Tile reduced the large
Float64 frame time by 29.0% and increased the same geometry's Float32 time
by 59.0%. These samples support further experiments for specific workload
sizes and precisions. They do not establish a general crossover or justify
a production dispatch rule.

All 35 graphs contained only kernels and measured **zero host and device
bytes** in the warmed replay loops. Detector kernel counts were two for AOS
and Dx and one for Tile. Frames used five kernels for AOS and Dx and four
for Tile, except at 1,024 lenslets where each used one fewer. The fused
path always used two kernels including pupil packing.

Maximum relative errors over the original and changed inputs were as follows.

| Precision | Field | Spot cube | Mosaic | Flux | Faint spot |
|---|---:|---:|---:|---:|---:|
| Float32 | 1.62 × 10⁻⁷ | 2.73 × 10⁻⁷ | 2.73 × 10⁻⁷ | 1.66 × 10⁻⁷ | 3.77 × 10⁻⁷ |
| Float64 | 3.65 × 10⁻¹⁶ | 2.05 × 10⁻¹⁶ | 2.05 × 10⁻¹⁶ | 0 | 2.06 × 10⁻¹⁶ |

## Scope

- **Pixels** starts with a resident complex focal field from cuFFT and
  evaluates W |F/N|² Wᵀ per lenslet. N is the FFT side. Both output layouts
  are required, the spot cube and the assembled rate mosaic. Each variant
  scales before squaring, preserves signed intermediates and clips only the
  final intensity. Invalid lenslets must write zeros.
- **Frame** captures the whole optical rate calculation from resident OPD and
  amplitude through pupil packing, centering, FFT and both output writes.
  The reference GPU path captures the AOS entry point. The other paths reuse
  its prepared buffers and packing kernel. This excludes the atmosphere,
  acquisition noise, digitization, transport and controller.
- **AOS** uses cuFFT and the two existing KernelAbstractions kernels.
  **Tile** retains cuFFT and uses one cuTile block per lenslet to accumulate
  strips of the matrix products. Loads outside a partial tile get zero and
  stores clip to the output dimensions. The optical sampling stays fixed.
  **Dx** retains cuFFT and uses two cuBLASDx kernels. **Fused** on the small
  grid uses cuFFTDx and cuBLASDx together after packing. MathDx 0.1.1 exposes
  Float32 block products. All cases use native operands without TF32 conversion.

## Measurement

Native CUDA graphs must contain only kernel nodes. Each replay is one graph
launch. Compile, prepare, capture, instantiate and warm each graph before
timing. Rotate the starting implementation over 12 batches of 64 replays.
Measure elapsed host time including completion at the batch boundary and
report the median per replay. These are throughput measurements. Measure
Julia heap bytes and CUDA.jl allocation bytes separately over 256 warmed
replays each. The graph retains its captured device storage.

Compare each graph against a separate CPU Float64 AOS graph on the same
inputs, then change OPD and amplitude and replay without recapture. Poison
all overwritten outputs before each comparison. Use relative Euclidean
error for complex fields, spots, mosaic and a central lenslet attenuated by
10⁻⁸ in intensity, plus relative total mosaic flux error. The allowed errors
are 5 × 10⁻⁶ for Float32 and 2 × 10⁻¹² for Float64. A separate test feeds
nonzero focal fields to masked lenslets to detect missing detector masks.
The CPU implementation shares the optical model and weight formula, so this
comparison tests implementation parity.

## Reproduction

Run from the repository root with the package registries configured.

```sh
julia --startup-file=no -t1 --project=benchmarks/cuda/fourier_pixels -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no -t1 --project=benchmarks/cuda/fourier_pixels benchmarks/cuda/fourier_pixels/run.jl
```

Append `--verify` to run only numerical and capture checks. The original
checkout was clean on `main` at `d762a58a4f74638501d2be9ade0ebf8a3ecc70ec`
in `~/workspaces/codex/AdaptiveOpticsSim.jl`. Measurements include the local
external-pupil pilot removal. Julia, BLAS and FFTW used one thread each.
The RTX 3080 (SM 8.6) used driver 620.70.06 and CUDA runtime 13.5.0.
No other GPU compute process was present at launch. Clocks were automatic.
Julia 1.13.5 resolved CUDA.jl and cuFFT 6.6.0, FFTW 1.10.0, GPUCompiler 2.29.0,
KernelAbstractions 0.10.9, cuTile 1.2.0 and MathDx 0.1.1.

## Checks on the same checkout

The external-pupil pilot removal preserved the native sensor and propagation
paths. With Proper 0.4.6, FilterGraphAlgorithms 0.13.13 and FilterGraphs 0.11.8,
the CPU API and Proper selectors passed 6,360 checks. The new layout fixture
also passed 34 checks in a separate CPU run and 42 in the CUDA selector.
It uses three observations with different clocks, reordered branches, renamed
ports and an analytic intensity reference. The existing CUDA external-pupil
checks passed 779 assertions and compiled optical paths passed 6,661.
The standalone optical train and pixel integration passed four checks on
each backend. The focused selectors are `test/proper/runtests.jl`,
`test/reviewed_supported_api.jl`, `test/filtergraphs_llowfs.jl cpu|cuda`,
`test/cuda_external_pupil.jl` and `test/cuda_compiled_paths.jl`.
