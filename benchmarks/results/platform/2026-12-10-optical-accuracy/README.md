# Optical accuracy and GPU data movement

## Classic Shack–Hartmann photon rates

The Float32 sensor replay used the amplitude, mask and optical path difference
from frames 1, 6 and 12 of the [Classic production graph](../2026-12-09-classic/README.md).
Frame 1 used zero command. After each frame the first actuator received
alternating +10 nm and −10 nm commands. Each 480 × 480 pupil had 16 × 16
lenslets, 212 valid. Each 30 × 30 subaperture used a 120 × 120 FFT and a
22 × 22 detector window at 0.697 arcsec per pixel and 800 nm wavelength.

The independent Float64 calculation subtracted one common piston per lenslet,
evaluated the finite pupil sum at each quadrature point and integrated
|E / 120|² over the detector pixel. Tensor Gauss–Legendre orders 6 and 12
agreed within 2.18 × 10⁻¹⁴ relative ℓ₂. The comparison used the physical
cell area and photon irradiance with no fitted shifts, flux rescaling or
external simulator reference. [Per-frame measurements](classic.csv) give
the following maxima over all three inputs.

| Backend and sampling | Relative image ℓ₂ error | Absolute relative flux error | RMS centroid displacement (px) |
| --- | ---: | ---: | ---: |
| All, cell overlap | 0.04303 | 1.384 × 10⁻⁴ | 0.009092 |
| CPU, Fourier | 2.376 × 10⁻⁷ | 8.533 × 10⁻⁸ | 8.785 × 10⁻⁸ |
| CUDA, Fourier | 2.540 × 10⁻⁷ | 6.458 × 10⁻⁸ | 1.007 × 10⁻⁷ |
| AMDGPU, Fourier | 2.544 × 10⁻⁷ | 6.362 × 10⁻⁸ | 1.043 × 10⁻⁷ |

Image and flux errors cover all valid spots. Centroid displacement is the
RMS of the two-dimensional differences of unthresholded centers of light
within each window. Invalid spots were zero. Captured and streamed outputs
were bitwise identical on each GPU. Fourier images on each GPU agreed with
CPU Fourier images to within 1.78 × 10⁻⁷ relative ℓ₂.

The default `cell_overlap` treats each native FFT cell as uniform.
`detector_sampling=:fourier` integrates the band-limited intensity of the
sampled pupil. The difference measures this approximation before detector
noise. These measurements do not establish closed-loop performance or the
accuracy of the underlying continuous pupil model.

## Warmed sensor cost

Each [timing run](performance.csv) measured one prepared sensor node with
frame 12 resident throughout. After 32 warmup steps and two allocation-probe
warmups, a block of 256 steps recorded zero Julia heap bytes and zero GPU
allocator bytes or allocations. The next 128 completed steps supplied median
and p95 elapsed times. Input replacement and output inspection were outside
both measurements.

| Completed step, median ms | Cell overlap | Fourier | Kernels per step, overlap → Fourier |
| --- | ---: | ---: | ---: |
| CPU, streamed | 26.088 | 28.806 | — |
| RTX 3080, captured | 0.255 | 0.387 | 4 → 5 |
| Radeon 680M, captured, run 1 | 7.996 | 7.998 | 6 → 7 |
| Radeon 680M, captured, run 2 | 5.398 | 6.902 | 6 → 7 |

The host was shared. Radeon timing varied between runs, with identical
images. These observations cannot resolve a stable relative cost on that
device. Nsight Systems and rocprofv3 each traced four alternating pairs of
warmed steps. Each Fourier step ran one row kernel and one pixel kernel
after the FFT. Neither sampling method recorded a memory copy during a
step. The integration weights were uploaded during preparation.

## Fresnel field propagation

The [sampled plane-wave check](../../../../test/testsets/core_optics.jl)
compares complex fields against the analytical Fresnel phase of three
spatial harmonics. A separate run repeated the CPU test on CUDA and AMDGPU
arrays with scalar indexing disabled. Each backend passed 16 field and
power checks across 7 × 7 and 8 × 8 grids, ±26 km and both precisions.

| Precision | Worst relative field ℓ₂ error | Worst relative power error |
| --- | ---: | ---: |
| Float32 | 4.155 × 10⁻⁷ | 1.351 × 10⁻⁷ |
| Float64 | 6.741 × 10⁻¹⁶ | 4.441 × 10⁻¹⁶ |

These checks cover the fixed-grid Fresnel propagator. The Classic replay
above uses a geometric atmospheric OPD map and tests focal-plane sampling.

## SPIDERS external exposure

The [matched replay](../2026-12-09-spiders-entrance/README.md) isolated the
full-overlap change. For both GPUs, every frame from 7 through 10 went from
eight uploads (249,712 bytes) to six (249,696 bytes). All six are 102 × 102
Float32 input planes. Passing the prepared duration by value removes two
8-byte uploads. Partial overlaps still use the live duration buffer.

The seven validation and status readbacks (842 bytes) and synchronization
counts stayed unchanged. Rejection must precede exposure mutation, including
when a callback changes a later input. Five saved complex fields were
byte-identical before and after on each backend, and all 19 image comparisons
against CPU were unchanged. In 32 warmed allocation probes per GPU there
were no device allocations. CUDA recorded zero host bytes. AMDGPU recorded
112 host bytes in seven allocations on frame 176 only. The trace did not
establish their cause.

## Reproduction and regression checks

AOS started on local main at `a268dfad95cdab4d828656cdfafee88c3103be70`.
The final source diff against that revision has SHA-256
`acf956ece85ca507785a79a7bdfd11ad39daf6861690ad8c78330a3211eae4f0`.
The simulations revision was `321af0da7231597ce1a279a67e7607f76213a5e4`.
The host used Julia 1.13.4 with one Julia, BLAS and FFT thread, CUDA.jl 6.6.0
and AMDGPU.jl 2.9.2 with `HSA_OVERRIDE_GFX_VERSION=10.3.0`. GPU scalar
indexing was disabled. The sibling local archives
`aos-numerics-20261210-NpGyjg` and `aos-spiders-overlap-20261210` hold
the replay drivers, source inputs or checksums, profiler outputs and logs.

The [small-grid test](../../../../test/shack_hartmann_fourier.jl) uses a
separate analytic integral of all pupil-sample pairs. It covers odd and
even FFT sizes, both half-pixel settings, masking, reset, finite-window
flux and high irradiance in both precisions. The [spectral tests](../../../../test/spectral_synthesis_range.jl)
exercise channel reordering, nulls, extreme gain and attenuation, and
complex residuals against high-precision results.

CPU selectors included `algorithm-graphs`, `spectral-synthesis`,
`wfs-shack-hartmann`, `wfs-pyramid-bi-o-edge`, `ka-cpu`, `quality`,
`direct-science`, `direct-imaging-batch`, `core-optics`, `atmosphere` and
`detector-ccd`. The last three include independent plane-wave phase and
power, measured mirror response, finite-screen modal power and CCD noise
covariance checks. Both GPUs passed the focused sensor and spectral checks,
the complete Shack–Hartmann CMOS camera adapter and external exposure tests.
CUDA also passed the streamed and captured spectral comparison.
