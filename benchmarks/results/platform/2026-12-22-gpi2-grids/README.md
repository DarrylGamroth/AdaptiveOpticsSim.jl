# GPI2 Pyramid FFT grids

[AOS #447](https://github.com/DarrylGamroth/AdaptiveOpticsSim.jl/issues/447)
compares zero padding in the production GPI2 graph. Only a disposable
source snapshot changes. The instrument, calibration and AOS defaults
remain unchanged.

The [closed-loop follow-up](../2026-12-22-gpi2-loop/README.md) checks
the calibration and controller implications. The shared setup now
derives the readout from the detector geometry and accepts an optional
third argument pointing to an instrument project file.

## Complete frames

| Grid | CPU | CUDA default | CUDA fused cuFFT | CUDA tuned |
| --- | ---: | ---: | ---: | ---: |
| 960² | 98.55 | 2.499 | 2.500 | 2.501 |
| 1000² | 104.13 | 3.624 | 2.541 | 2.081 |
| 1024² | 108.58 | 3.683 | 2.638 | 2.155 |

Each entry is the median of six round medians in milliseconds.
[Frame timings](frames.csv) also include the 95th percentile within
each round. Each round rotates the grid order, resets the system, warms
five frames, then times 12 CPU or 100 CUDA frames per grid. The timed
cycle includes atmosphere, mirrors, Pyramid, detector, completed host
camera transfer and staging the next commands. CPU uses stream execution.
CUDA uses captured replay. The host waits for the frame in
`step_hil_frame!`. Planning, tuning, live transport, pacing and control
are outside the timing. The 0.5 ms simulated exposure is shorter than
any measured frame.

The default CUDA policy on this RTX 3080 already selects fused cuFFT
callbacks for 960² and uses native transforms for the other grids.
The fused control forces the same cuFFT layout (`fused-endpoints`) on
all three. Operator tuning kept that layout at 960² and chose `dx1` for
1000² and 1024². This hybrid uses cuFFT on one axis and a cuFFTDx
forward transform, mask multiplication and inverse transform in one
kernel on the other axis. All three used 24 modulation planes per batch
and retained the native 720² atmospheric inverse transform.

For this GPU, 1000² with tuning reduced frame time by 16.8% versus
tuned 960². With the same fused cuFFT layout, 1000² took 1.7% longer
than 960². The improvement depends on the selected implementation.
The 1000² result also shows why a power-of-two restriction would miss
a useful cuFFTDx case. The 1024² grid had the lowest optical errors.
Changing a production grid would require checking the sensor response
against the calibration used by the controller.

## Optical comparison

All grids see the same 240² incident pupil at 750 nm, circular modulation
at 3 λ/D with 24 equally weighted points and the same four mask slopes.
The reference camera covers the central 960² native intensity samples.
The benchmark removes 0, 20 or 32 samples per edge before summing 4 × 4
cells into 240² pixels. It leaves the two additional zero transport rows
outside the optical comparison. No flux renormalization is applied.

| Grid | Flat | Tilt response | Ripple response | Atmospheric frames | Max flux error |
| --- | ---: | ---: | ---: | ---: | ---: |
| 960² | 1.425% | 1.673% | 1.893% | 0.644–0.651% | 0.298% |
| 1000² | 1.283% | 1.444% | 1.694% | 0.576–0.582% | 0.282% |
| 1024² | 1.208% | 1.332% | 1.590% | 0.540–0.546% | 0.275% |

These are relative L₂ errors in pre-noise photon rates against the
infinite-padding limit, using the tuned CUDA results. The response
columns compare the difference of positive and negative probes against
the corresponding reference difference. The probes are a linear tilt
and a sinusoid with 9 and 5 cycles across the two pupil axes, each with
approximately λ/32 peak OPD. The atmospheric inputs are frozen CPU
production OPDs from frames 1, 7 and 17. All backends replay these exact
eight fields through their prepared sensor. Each also reproduces its own
three complete graph rates from the corresponding OPDs. Maximum flux
error is the largest absolute fractional difference in summed rate over
the eight inputs. [Detailed errors](optics.csv) use fractions.

### Independent propagation check

For these centered, unrotated, unshifted faces with zero rooftop, the
mask separates into two factors exp(−i a |ω|) with a = 240 native samples.
The one-dimensional impulse response at integer lag d is
h(d) = g(a − d) + g(a + d). For a grid of side N, g(k) is the sum of
exp(−i k ω)/N over the N/2 positive midpoint frequencies. For the lags
used here g(0) = ½, g(nonzero even) = 0 and for odd k

```text
g_N(k) = −i / (N sin(π k / N))
g_∞(k) = −i / (π k)
```

[The Float64 reference](reference.jl) checks selected lags against
direct sums, then uses these kernels on both axes. Only lags −599…599
connect the 240 input and 960 output samples. A 1200-wide FFTW
convolution evaluates those lags without collisions even at infinite
padding. Its length is independent of the propagation grid. The finite
formula provides a separate check on numerical error. The largest
relative L₂ difference from the corresponding finite reference was
1.94 × 10⁻⁶ or less. CUDA and CPU agreed within 3.54 × 10⁻⁷ on all
individual rate images.

Increasing the grid refines focal-plane sampling and reduces periodic
wraparound. The limiting model still uses the same discrete aperture,
ideal mask, finite camera, modulation quadrature and fixed pupil pitch.
These numbers cannot establish on-sky accuracy, calibrated reconstruction
error or closed-loop performance.

## Reproduction

Run from the AOS root on rtc with Julia 1.13.5, the private package
registry and the GPI2 simulation prerequisites. Use sibling checkouts of
adaptive-optics-simulations e849bfd, Proper.jl 68169ce and
AdaptiveOpticsCalibration 8ab9395. The setup script extracts AOS 98e0641e
and instruments only the new snapshot. The run used a Ryzen 9 9950X3D,
RTX 3080, driver 620.70.10, CUDA.jl 6.6.0, CUDA runtime 13.5,
cuFFT 12.5, MathDx 0.1.2, FFTW.jl 1.10.0, PipeWireAORTC 0.10.0 and
AdaptiveOpticsSimPipeWireHIL 0.6.2.

```bash
export PIPEWIREAO_PREFIX="$HOME/.local"
export JULIA_NUM_THREADS=1 JULIA_KA_CPU_THREADS=1 OPENBLAS_NUM_THREADS=1
work=$(mktemp -d)
sim=$(realpath ../adaptive-optics-simulations)
dir=benchmarks/results/platform/2026-12-22-gpi2-grids
taskset -c 8-15 julia --startup-file=no "$dir/setup.jl" "$work" "$sim"
julia_cmd=(julia --startup-file=no --project="$work/env")
taskset -c 14 "${julia_cmd[@]}" "$dir/replay.jl" cpu "$sim" "$work/out"
for mode in cuda tuned fused; do
    taskset -c 8-15 "${julia_cmd[@]}" "$dir/replay.jl" "$mode" "$sim" "$work/out"
done
taskset -c 15 "${julia_cmd[@]}" "$dir/reference.jl" "$work/out"
taskset -c 8-15 "${julia_cmd[@]}" "$dir/compare.jl" "$work/out"
```

Use a fresh private output directory. The CPU pass supplies the shared
fields and the tuned pass supplies the layouts for the fused control.
The Julia serialization files are temporary, local to this run. Timing
files are written per mode in the output directory. A first CPU run on
8–15 was interrupted by another workload. The table uses
the repeat pinned to CPU 14. Input files agreed byte for byte and the
largest relative rate difference across CPU runs was below 8 × 10⁻⁸.
The host was shared, so the timings describe this session only.
