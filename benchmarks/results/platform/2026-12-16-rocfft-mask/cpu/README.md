# CPU Pyramid propagation with fewer full-plane passes

This experiment uses ordinary Julia arrays and one FFTW thread on a Ryzen
7 6800H. The CPU propagates one modulation point at a time. The [driver](replay.jl)
times the native unbinned image for all points. It excludes preparation, graph
scheduling, atmosphere, binning, detector and readback. These are synthetic
inputs at the [Radeon graph](../full/README.md) geometries. The two sets of
times measure different scopes.

## Results

Each time is the median of 12 completed images in milliseconds. The
reduction compares the two endpoint medians.

| Input | Grid | Production | Fused passes | Fused + active columns | Reduction |
| --- | --- | ---: | ---: | ---: | ---: |
| [OPD](opd.csv) | GPI2 | 393.37 | 342.05 | 309.05 | 21.4% |
| OPD | Copper | 600.27 | 547.31 | 519.43 | 13.5% |
| [Field, first run](field-first.csv) | GPI2 | 417.43 | 344.30 | 310.19 | 25.7% |
| Field, first run | Copper | 484.75 | 440.33 | 391.37 | 19.3% |
| [Field, repeat](field.csv) | GPI2 | 326.17 | 289.75 | 254.65 | 21.9% |
| Field, repeat | Copper | 466.43 | 418.99 | 381.79 | 18.1% |

In all 72 triplets the fused method beat production and skipping empty
columns improved it further. Absolute times varied between processes,
especially on the 960² grid. All 216 timed calls allocated zero Julia
heap bytes. The last complex field, integrated image and total flux
had zero measured error for both candidates on every case. The changes
remain benchmark-only pending broader grid and full graph checks.

## Methods

- `control!` calls the package's centered Pyramid native-rate calculation.
- `fused!` uses the same two 2-D FFTW plans. It clears the FFT input and
  applies the centering phasor only to the illuminated square as it writes
  the modulated pupil. The mask multiplication writes directly to the
  inverse FFT input. Squared magnitudes accumulate directly in the image.
- `columns!` also skips first-axis transforms on known zero columns. It
  transforms a contiguous view of active columns, then runs a full second
  axis transform in place. The original normalized 2-D inverse is unchanged.
  The zero columns still occupy storage. This method needs two forward plans.

The 960² case has a 240² pupil and 24 points at radius 3 λ/D. The 1024²
case has a 480² pupil and 32 points at 5 λ/D. The first-axis plan skips
75% and 53.125% of the columns respectively. All arithmetic uses Float32.
The seed is 42. OPD samples have a standard deviation of 100 nm. The
alternative input is a complex Gaussian field masked by the aperture.

The driver saves the control image and last complex pupil field, poisons
shared scratch before checking each path, then compares relative field
and image L₂ errors and relative total flux error. This checks agreement
with production, including the point order and weights. Only the last
complex field survives on CPU. The image includes every modulation point.

## Reproduction

Source was local main in AdaptiveOpticsSim.jl at `33770765` with the
integration committed as `4cbf393f`. The unrelated FFT-pairs directory
was untracked. The first field run preceded the addition of the OPD
input to this benchmark. Production CPU execution was unchanged.

For the historical baseline use `4d77f566`. On newer revisions `control!` includes the integrated CPU optimization.
Run from the AOS root with Julia 1.13.5 and FFTW.jl 1.10.0. Set `run`
to a scratch directory. The package requires Julia 1.13 and excludes
Julia 1.10 LTS. Each run uses a fresh
process with warmed package caches on logical CPU 10. FFTW uses MEASURE.
After warmup and full GC, 12 blocks rotate through all six method orders
twice. Each observation covers one completed image and Julia heap bytes.
Times are in nanoseconds. The host is shared and FFTW can choose different
plans between processes.

```bash
here=benchmarks/results/platform/2026-12-16-rocfft-mask/cpu
export OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 JULIA_LOAD_PATH="@:@stdlib"
for mode in opd field; do
    taskset -c 10 julia --startup-file=no --compiled-modules=existing \
        --project=. "$here/replay.jl" "$mode" "$run/$mode.csv"
done
```
