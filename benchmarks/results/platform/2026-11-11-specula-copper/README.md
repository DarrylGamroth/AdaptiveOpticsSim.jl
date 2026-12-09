# Matched Copper 240/96 with current SPECULA

This campaign compares AOS 0.3.22 at `f15265c946ef58ec7b816e7089d177cb2bff7b4f`
and SPECULA at `de72af70aa93b15dd5f8aa6af837c172964bc509`. SPECULA's local
checkout matched upstream `main` and was clean. The AOS library source
matched its recorded commit. The [October campaign](../2026-10-22-matched-copper/README.md)
and [precision rerun](../2026-10-22-centering-precision/README.md) retain their
source pins and evidence.

## Workload and implementation

Both engines use the unchanged October Copper pupil, 17 pupil OPD probes and
277 calibration modes. The fixture metadata identifies the input-generation
revisions and the run records identify the current engine revisions. The optical prescription is D = 1.22 m, λ = 550 nm, 240
pupil samples, 96 physical tilts, nominal modulation 5 λ/D, a square 512²
FFT grid and a 64² photon-rate frame. The common endpoint tilt convention
gives a sampled radius of 5 × 240/239 λ/D. Runtime fields use ComplexF32.
The [frozen protocol](../../../matched_copper/protocol.toml) includes native
phase formation, propagation, normalization, binning and completion from
resident OPD. Input staging, detector noise, slope computation, atmosphere,
DM execution and RTC are outside the measured boundary.

- **AOS** applies a pupil-plane phase tilt for each modulation point, propagates
  through the focal mask and sums the re-imaged pupil intensities. The CPU uses
  serial FFTW. The CUDA path uses two-point batches, separable modulation
  factors and a captured complete photon-rate node.
  [AOS supported production surfaces](../../../../docs/supported-production-surfaces.md)
- **SPECULA** propagates one tilt at a time. Its forward FFT processes 240
  nonzero lines in the first axis pass and all 512 lines in the second pass,
  then uses a full inverse FFT. This removes 272 of 1,024 length-512 transforms
  from the conceptual full separable forward transform per tilt. FFT plan
  layout, field operations and memory traffic still affect runtime. Its
  captured trigger also computes focal-plane PSFs and optical transmission,
  and its measured step includes the native preparation and post-trigger work.
  [SPECULA source at the measured revision](https://github.com/ArcetriAdaptiveOptics/SPECULA/blob/de72af70aa93b15dd5f8aa6af837c172964bc509/specula/processing_objects/modulated_pyramid.py)

The [matched adapter](../../../matched_copper/specula_adapter.py) uses the
common square stop and prism orientation. Its corrected path constructs the
cold prism exponential in Float64 and rounds once, then applies the same
native field stop and centering ramp as the native arithmetic path. Both paths
use the same physical geometry and runtime precision. The native prism trial
therefore isolates arithmetic under the matched prescription.

## Environment and evidence

The shared host has a Ryzen 7 6800H and a 10 GiB RTX 3080, with NVIDIA driver
615.71.10. AOS used Julia 1.13.3, CUDA.jl 6.5.1, KernelAbstractions 0.10.7
and FFTW.jl 1.10.0. SPECULA used Python 3.13.5, NumPy 2.2.4 and CuPy 14.2.0.
Both CUDA paths reported cuFFT 12.4.0. The Python lock, resolved Julia
environment, exact commands, hashes, telemetry and raw arrays are in the
local campaign directory `../aos-specula-copper-2026-11-11` beside the
AOS checkout. The benchmark harness was run from the working tree.
Concurrent CPU validation processes were moved to separate physical cores.
All timing runs used the frozen single-core affinity and one FFT thread.

## Numerical qualification

Each comparison uses all 277 positive and negative calibration pokes at
±20 nm, the shared Float64 I4Q readout and the frozen denominator floor.
No fitted scaling or registration was applied. The calibration gate tests
the complete matrix and every column. Both Float64-prism comparisons passed
all 17 probe gates and all calibration gates. Each engine also passed its
CPU/CUDA parity gates.

| Qualified comparison | Worst image relative L2 | Worst absolute raw slope | Calibration relative L2 | Worst calibration column |
| --- | ---: | ---: | ---: | ---: |
| AOS vs SPECULA, CPU | 5.64 × 10⁻⁷ | 1.29 × 10⁻⁶ | 8.04 × 10⁻⁶ | 1.79 × 10⁻⁴ |
| AOS vs SPECULA, CUDA | 6.20 × 10⁻⁷ | 1.42 × 10⁻⁶ | 7.97 × 10⁻⁶ | 1.75 × 10⁻⁴ |
| AOS, CPU vs CUDA | 2.04 × 10⁻⁷ | 8.61 × 10⁻⁷ | 6.57 × 10⁻⁶ | 1.46 × 10⁻⁴ |
| SPECULA, CPU vs CUDA | 3.27 × 10⁻⁷ | 7.71 × 10⁻⁷ | 4.53 × 10⁻⁶ | 1.03 × 10⁻⁴ |

The common-prescription limits are 5 × 10⁻⁵ for the image, 2 × 10⁻⁶
for the absolute slope, 5 × 10⁻⁴ for the matrix and 2 × 10⁻³ for each
column. CPU/CUDA parity uses stricter image and matrix limits of
2 × 10⁻⁶ and 2 × 10⁻⁴, respectively.

### Native prism arithmetic

| AOS vs SPECULA native prism | Worst absolute raw slope | Calibration relative L2 | Worst calibration column |
| --- | ---: | ---: | ---: |
| CPU | 1.23 × 10⁻⁵ | 8.33 × 10⁻⁶ | 1.78 × 10⁻⁴ |
| CUDA | 1.24 × 10⁻⁵ | 8.25 × 10⁻⁶ | 1.75 × 10⁻⁴ |

All 277 columns and the matrix passed on both backends. The native prism
failed the absolute raw-slope gate on all 17 probes and the relative
raw-slope gate on the 20 nm focus probe. Directly comparing the two SPECULA
variants, with all other settings held fixed, gives worst absolute slope
differences of 1.22 × 10⁻⁵ on both CPU and CUDA. The native variant passes
its own CPU/CUDA parity check. The precision discrepancy appears on both
backends, and the timing comparison uses the qualified Float64 prism variant.

## Completed service time

Each configuration used three fresh processes, 32 warmups and 128 timed
calls per process. The input sequence cycled through the same 17 OPDs. The
collector rechecked each timing run's photon-rate outputs against that
configuration's full-validation run. The host was shared with other work.
These are completed optical-node service times for one outstanding call.

| Configuration | Median of round medians (ms) | Round-median range (ms) | p95 by round (ms) |
| --- | ---: | ---: | ---: |
| AOS, one CPU core | 406.961 | 384.117–451.644 | 415.143, 692.090, 708.763 |
| SPECULA, one CPU core | 573.237 | 540.043–871.594 | 710.668, 833.798, 1,000.231 |
| AOS, CUDA | 4.650 | 4.209–4.920 | 9.027, 9.215, 9.084 |
| SPECULA, CUDA | 11.215 | 8.134–11.487 | 12.162, 11.674, 11.616 |

The median-of-medians ratio was 1.41× on one CPU core and 2.41× on CUDA
in favor of AOS. CPU service times varied across rounds, especially for
SPECULA in round three. The comparison includes SPECULA's focal-plane PSF and transmission products
and each engine's native graph completion.

## Memory

Whole-process peak host RSS from the three CPU timing trials was
1,650.1–1,741.8 MiB for AOS and 359.9–361.7 MiB for SPECULA. These high-water
marks include runtime startup, imports and compilation. AOS measured zero
Julia host allocation bytes in all 24 warmed CPU allocation probes.

CUDA memory was measured in separate replays of the same timing commands,
using per-process NVIDIA driver memory sampled at 100 ms intervals plus
query time. The range after the initial probe record includes subsequent
warmups and measured calls. The maximum is a sampled high-water mark.
Driver memory includes context, caching and graph resources.

| Configuration | Sampled CUDA memory maximum (MiB) | Post-probe range (MiB) | Post-probe samples | Host peak RSS in memory replay (MiB) |
| --- | ---: | ---: | ---: | ---: |
| AOS, CUDA | 296 | 288–296 | 35 | 1,942.9 |
| SPECULA, CUDA | 250 | 240–250 | 21 | 647.5 |

AOS measured zero Julia host allocation bytes in all 24 warmed CUDA
allocation probes, and its live allocator counter stayed at 24,433,284 B.
SPECULA's default CuPy pool stayed at 11,290,624 B across each timing run.
SPECULA also uses a private capture pool and cuFFT plan storage. The
driver samples provide the common footprint measure.
