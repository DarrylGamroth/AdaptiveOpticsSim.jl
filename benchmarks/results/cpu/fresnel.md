# CPU Fresnel propagation and FFTW planning

On 2026-12-21, AOS #394 measured one 45 m periodic Fresnel drift on a
square ComplexF64 field at 800 nm with 3 mm pitch. Times are milliseconds
per call. Each cell gives the median of three process medians and their
range. Each process discards three warmups and times 21 calls per grid.

| Grid | AOS default | AOS measured | SPECULA | HCIPy |
| --- | ---: | ---: | ---: | ---: |
| 128² | 0.195 (0.195–0.197) | 0.059 (0.058–0.060) | 0.202 (0.195–0.202) | 0.188 (0.185–0.189) |
| 480² | 2.09 (2.07–2.10) | 1.35 (1.34–1.36) | 3.24 (3.19–3.75) | 2.46 (2.45–2.69) |
| 512² | 5.56 (5.38–6.12) | 1.51 (1.42–1.58) | 3.57 (3.13–3.57) | 2.66 (2.38–2.66) |
| 1024² | 27.32 (27.10–29.45) | 6.71 (6.70–6.79) | 16.03 (15.46–16.09) | 11.06 (10.96–11.19) |

AOS uses a separate destination. SPECULA updates the field in place with
a prepared angular spectrum propagator, restoring input before the timer.
HCIPy returns a new wavefront with unit padding and oversampling.
Grid setup, file I/O and conversion from HCIPy density and carrier phase
are outside the timings. The Python calls alternate order. These are
native propagation costs for this sampling and these FFT providers.
They cannot predict a whole instrument simulation. The maximum relative
complex field error against either library was 5.76 × 10⁻¹⁶. The replay
also checks squared magnitudes and conservation of field norm.

## Cost of preparing one drift

Median constructor time excludes output creation. Julia allocation totals
include the transfer and workspace, exclude native FFTW memory and do not
measure peak residency. Each direction needs one disposable field during
search. Warmed drift and graph calls allocated zero Julia bytes in all runs.

| Grid | Default ms | Measured ms | Default / measured MiB | Drifts to recover cost |
| --- | ---: | ---: | ---: | ---: |
| 128² | 0.122 | 150.8 | 0.50 / 1.00 | 1,105 |
| 480² | 1.90 | 652.1 | 7.04 / 14.07 | 872 |
| 512² | 0.758 | 342.3 | 8.01 / 16.01 | 85 |
| 1024² | 1.28 | 711.6 | 32.02 / 64.03 | 35 |

The last column rounds up extra setup time divided by savings per call
using unrounded medians. Measurement lost on short runs at every size.
Each process prepares a 17² drift before visiting grids in table order.
FFTW can reuse wisdom within a process. Repeated preparation and other
hardware can shift these thresholds.

## AOS graph replay

Two shared drifts feed a science focus and a third drift followed by
sensor intensity. Both outputs agree with explicit propagation. Only
graph steps are timed, after the single drift at that size has run.

| Grid | Default ms | Measured ms |
| --- | ---: | ---: |
| 480² | 8.60 (8.48–9.07) | 5.54 (5.51–5.55) |
| 512² | 27.89 (27.49–29.25) | 6.41 (6.08–6.42) |
| 1024² | 136.82 (135.63–139.97) | 30.34 (30.16–30.91) |

## Reproduction

Linux rtc, Ryzen 9 9950X3D, CPU 8, single worker, Julia 1.13.5,
FFTW.jl 1.10.0 with FFTW 3.3.11, Python 3.13.5, NumPy 2.5.5,
SciPy 1.18.1, HCIPy 0.7.1 (SciPy FFT), SPECULA ff7bdd5ffe8c0acdc6e86d0a4f6d88bbb191ac74.
Use the AOS root, with SPECULA on PYTHONPATH and its CPU dependencies
installed. Use a Julia environment containing this checkout and FFTW.
Run each policy in a fresh process to isolate FFTW wisdom.

```bash
export CUDA_VISIBLE_DEVICES=-1 HIP_VISIBLE_DEVICES=-1
export SPECULA_DISABLE_GPU=TRUE ITERAS_DISABLE_GPU=TRUE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
work=$(mktemp -d)
for i in 1 2 3; do
    taskset -c 8 python benchmarks/cpu/fresnel.py "$work" > "$work/python$i.csv"
done
for i in 1 2 3; do
    modes="default measured"
    if [ "$i" = 2 ]; then modes="measured default"; fi
    for mode in $modes; do
        taskset -c 8 julia --startup-file=no --project="$JULIA_PROJECT" -t1,0 --gcthreads=1 \
            benchmarks/cpu/fresnel.jl "$work" "$mode" > "$work/$mode$i.csv" 2> "$work/$mode$i.log"
    done
done
```

Set JULIA_PROJECT to the prepared environment. Each CSV row contains
method, side length, sample index and milliseconds. Logs give setup
milliseconds and allocated bytes, warmed bytes and relative field errors.
