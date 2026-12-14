# CUDA Fourier integration and instrument replays

This benchmark asks whether a faster Shack–Hartmann detector kernel improves
the simulated camera frame. It compares equivalent optical calculations.
The instrument definitions supply the system layout, sampling and calibrations.
All kernel substitutions live in the benchmark.

## Application baselines

The [instrument benchmark](../../../cuda/instruments/replay.jl) runs
the AOS plant for each application on the same GPU. Times are in µs.
Each row covers a separate graph or exposure, so adding the rows would
misrepresent a coordinated system.

| Plant or camera | Mode | AOS nodes | CUDA kernels | Median | p95 |
| --- | --- | ---: | ---: | ---: | ---: |
| REVOLT Classic | Configured | 5 | 24 | 387.91 | 391.86 |
| REVOLT Copper | Configured | 5 | 27 | 5,012.76 | 5,040.36 |
| GPI2 | Configured optical reference | 12 | 177 | 4,080.01 | 4,096.43 |
| REVOLT Copper | Five-layer Fresnel | 5 | 49 | 5,792.03 | 5,810.85 |
| GPI2 | Three-layer Fresnel | 11 | 45 | 3,442.61 | 3,542.39 |
| GPI2 | Optical reference, noise disabled | 12 | 171 | 4,097.85 | 4,280.42 |
| CAL2 | LLOWFS | 2 | 241 | 94,392.07 | 94,635.51 |
| CAL2 | SCC fringed | 2 | 291 | 61,940.40 | 61,995.78 |
| CAL2 | SCC unfringed | 2 | 291 | 61,906.26 | 61,974.74 |

All [15 graph measurements](graphs.csv), including the six Classic
Fourier cases below, captured every AOS node in one CUDA graph and
recorded zero warmed host and device bytes. The file contains individual
step times in ns grouped by timing block. Kernel counts come from the
prepared CUDA graph. Each CAL2 capture also contained one non-kernel node.

The integration fixture passed 438 checks. In the [CPU comparisons](parity.csv),
the largest relative errors across the atmospheric replays were 1.17 × 10⁻⁵
for complex pupil fields, 3.77 × 10⁻⁶ for photon rates and 1.08 × 10⁻⁶
for flux, rounded up. Integer camera outputs agreed within one ADC code.
Copper's fractional codes passed the relative tolerance of 5 × 10⁻⁴.
The GPI2 science image and flux agreed within 2.72 × 10⁻⁶ and 1.72 × 10⁻⁶.
The CAL2 camera images and flux agreed within 1.07 × 10⁻⁵ and 1.01 × 10⁻⁵.
The field and image comparisons use relative L₂ error. Flux comparisons
use the absolute fractional difference in sums accumulated in Float64.

Copper's configuration specifies 500 Hz pacing, or 2 ms per frame. Its
CUDA plant alone took about 5 ms. Profile the 32-point modulated Pyramid
sensor and the other nodes separately before selecting an optimization.
The number of kernels alone does not explain how time is spent.

The [SPIDERS exposure replay](spiders.toml) measured 4,081.50 µs median
and 4,088.89 µs p95 with matched branches and a shared 20-operation prefix.
The independent branch control measured 3,856.60 µs and 3,867.20 µs.
Each run used 64 warm-up and 256 timed exposures and measured zero host
and device bytes. Across 19 CPU comparisons the largest relative errors
were 2.79 × 10⁻⁶ in the image and 2.70 × 10⁻⁶ in total flux.

## Full Classic Fourier replay

Retain the existing CUDA implementation. Neither candidate gave a meaningful
Float32 speedup over the complete five-node graph. The 240- and 480-sample
pupils use 60² and 120² FFTs per lenslet respectively, both with 22² detector
pixels. The configured plant uses a different sampling and atmosphere model,
so its time is excluded from the comparison.

| Pupil | Integration | Kernels | Median µs | p95 µs | Median change | Blocks faster than AOS |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 240 | AOS | 45 | 1,509.35 | 1,521.06 | — | — |
| 240 | cuTile | 44 | 1,557.14 | 1,565.97 | +3.17% | 0/12 |
| 240 | MathDx | 45 | 1,508.82 | 1,516.30 | −0.04% | 6/12 |
| 480 | AOS | 45 | 5,819.54 | 5,841.34 | — | — |
| 480 | cuTile | 44 | 6,123.65 | 6,142.06 | +5.23% | 0/12 |
| 480 | MathDx | 45 | 5,814.42 | 5,832.27 | −0.09% | 9/12 |

Median change compares all 288 samples per path. The last column compares
medians within each 24-step block. At 480, paired MathDx changes ranged
from −0.84% to +0.42%. cuTile saved one kernel but took longer in every
block at both resolutions.

## Isolated rate node

The [grid sweep](../../../cuda/fourier_pixels/sweep.jl) holds the lenslet
count at 16 × 16 and the pixel pitch at 0.697 arcsec. It varies the pupil
samples per lenslet with 4× FFT padding. Each number is the median time
in µs per rate image over 12 rotating batches of 64 captured launches,
including pupil packing and cuFFT. Each batch ends with one synchronization.
The MathDx path uses cuBLASDx with Float32 inputs and accumulation.
The [earlier 16² experiment](../2026-12-14-fourier-pixels/README.md)
also tested fused cuFFTDx. That kernel only covers the small grid.
After the application benchmark started reusing the pupil and FFT helpers,
the original verification run passed all 70 comparisons, including cuFFTDx.

| FFT side | Pixels per side | Float32 AOS | cuTile | MathDx | Float64 AOS | cuTile |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 24 | 8 | 18.95 | 22.90 | 20.97 | 76.08 | 94.32 |
| 32 | 8 | 25.19 | 29.62 | 25.17 | 118.58 | 129.43 |
| 48 | 16 | 50.93 | 85.18 | 47.08 | 369.21 | 260.60 |
| 60 | 22 | 111.73 | 152.90 | 105.55 | 784.02 | 585.79 |
| 64 | 22 | 122.32 | 160.27 | 110.73 | 749.37 | 499.05 |
| 96 | 22 | 249.76 | 440.40 | 255.81 | 1735.00 | 1301.21 |
| 120 | 22 | 370.81 | 591.81 | 374.31 | 2753.18 | 1955.14 |
| 128 | 22 | 413.29 | 618.21 | 418.86 | 3006.22 | 1996.31 |

[All 80 captures](sweep.csv) cover pixel integration alone and the full
rate node. Each passed two input states against a Float64 CPU reference.
The largest relative error across complex fields, spot cubes, mosaics,
flux and a lenslet attenuated to 10⁻⁸ intensity was 3.77 × 10⁻⁷ in Float32
and 3.65 × 10⁻¹⁶ in Float64. The detector mask also rejected nonzero
fields deliberately supplied at invalid lenslets. Each path measured zero
host and device bytes over 256 warmed replays.

cuTile reduced Float64 time by 25–34% on the six largest grids, while
increasing Float32 time on every grid. MathDx reduced Float32 time by
5–10% at 48, 60 and 64 samples. The gain disappeared at 96 and above.
Grid size alone gives insufficient evidence for a dispatch threshold.

## Scope and method

- **Configured plant** uses the graph and settings selected by the application's
  `simulation/configuration.yaml`, retaining the detector settings. Verify
  a finite, nonzero camera frame before timing. The target is explicitly CUDA,
  overriding the CPU setting for Copper and GPI2. Use the deterministic
  replays below for CPU comparisons because detector noise streams differ.
- **Parity replay** uses [the AOS integration fixtures](../../../../test/instrument_replay.jl).
  The atmospheric cases stage matching phase screens, disable camera noise
  and check zero, positive and negative mirror commands against CPU. Tests
  check the complex pupil, rate, flux, mirror surfaces, frame conversion and
  reset. The REVOLT replays and GPI2 production replay use Fresnel propagation.
  The GPI2 optical reference also checks its science image.
- **Classic** uses cell overlap in the configured plant. Its separate Fourier
  replays replace just the detector integration within the Shack–Hartmann rate
  node. All three paths keep the same pupil packing, cuFFT plan geometry,
  spectrum, sensor mask, signed quadrature, rate mosaic and CMOS conversion.
  CUDA kernels are selected by the node type, sampling method and precision.
- **Copper and GPI2** use modulated Pyramid sensors. **CAL2 and SPIDERS**
  use optical trains feeding low-order and self-coherent camera branches.
  None of those paths use the Shack–Hartmann detector operation being tested.
  Their timings provide baselines for separate optimization work.
- **CAL2** uses the prepared C-RED 2 Float32 camera graphs. Its three optical
  graphs run separately to bound device memory. Each graph receives flat
  and tilted pupils and is checked for intensity, flux and reset against CPU.
  The timings exclude upstream GPI2 propagation and inter-camera coordination.
- **SPIDERS** uses the [existing Proper replay](../../../../test/spiders_external_pupil.jl).
  A sample covers a whole exposure and alternates chop phase. It measures
  host pupil input, optical propagation, exposure integration and both detector
  callbacks. The independent control changes one mirror input. The two
  cases have different optical inputs and branch counts.

Other than SPIDERS, each measurement times synchronous `step_graph!` on
resident data, including completion. Each implementation receives 12 warm-up
steps and 24 more to warm the measurement loop. Rotate the leading implementation
over 12 blocks of 24 steps. Each prepared graph must capture every AOS node.
Check Julia heap and CUDA.jl allocation counters over every measured block.
Staging, output readback, transport and RTC controller execution are outside
these measurements. The offline measurements cannot establish RTC deadlines.

## Reproduction

From the AOS checkout, with the instrument repository's generated inputs
available and the project registry installed, run each command separately.

```sh
env=benchmarks/cuda/instruments
root=../adaptive-optics-simulations
julia --startup-file=no -t1 --project="$env" -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no -t1 --project="$env" test/spiders_external_pupil.jl cuda "$root" timing 256
julia --startup-file=no -t1 --project="$env" benchmarks/cuda/fourier_pixels/sweep.jl
julia --startup-file=no -t1 --project="$env" benchmarks/cuda/fourier_pixels/run.jl --verify
julia --startup-file=no -t1 --project="$env" "$env/replay.jl" "$root"
```

Append one or more of `revolt-classic`, `revolt-copper`, `gpi2`,
`gpi2-optical` or `cal2` to the last command to select cases.

Source was `main` at `d762a58a4f74638501d2be9ade0ebf8a3ecc70ec` in
`~/workspaces/codex/AdaptiveOpticsSim.jl`, including the preceding local
pilot removal, regression tests and Fourier pixel benchmark. The sibling
`adaptive-optics-simulations` checkout was on `main` at
`5492cc113422921fdd9250a29c7d8c111b3c7aa0`. Its untracked CAL2 documents
and Copper RTC project and README were untouched. All application inputs
were read only. Julia 1.13.5 used one thread, with single-threaded BLAS and
FFTW. The RTX 3080 ran CUDA 13.5 with driver 620.70.06, CUDA.jl 6.6.0,
PipeWireAORTC 0.9.0, Proper 0.4.6, cuTile 1.2.0 and MathDx 0.1.1.
