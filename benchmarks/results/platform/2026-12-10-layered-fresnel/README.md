# Layered Fresnel propagation on Classic and GPI2

Geometric propagation remains the default. For the five-layer Classic case
use `padding: 5` as a starting point for Fresnel accuracy checks. Changing
the propagation width affected the field much more than switching between
CPU and GPU. GPI2 was less sensitive to the same change. See the
[configuration guide](../../../../docs/runtime-dataflow.md#layered-fresnel-propagation).

## Independent numerical checks

A flat wave traversed 10 km at 800 nm with a 24 × 24 pupil, 0.6 m diameter
and 25% central obstruction. Previously, the aperture and FFT centering
phase propagated through the atmosphere. Total power was conserved, but
34.11% landed outside the aperture at width 1 and 57.44% at width 2. With
the telescope applied at reception, both fractions and the relative field
differences from geometric propagation were zero.

The [field tests](../../../../test/layered_fresnel.jl) use a phase grating
with analytic intensity 1 + sin(2a cos θ), explicit Fourier sums for three
screens in two orders, local pupil OPD, odd and even sampling, passband
limits, dark samples and full-grid power. Both Float32 and Float64 were
checked on CPU, CUDA and AMDGPU. The graph tests cover wind, off-axis
geometry, low-frequency completion, reset and sensor input binding. The
updated `atmospheric_fresnel_intensity.txt` is an AOS regression snapshot.
No external SPECULA measurement was used.

### Propagation width

The [width sweep](padding.csv) holds sample pitch, screens, wind and commands
fixed. Across frames 1, 6 and 12, the maximum relative ℓ₂ differences between
widths 3 and 2 were 0.07167 in the Classic field and 0.003550 in its Fourier
photon rate. For three-layer GPI2 these were 5.27 × 10⁻⁵ and 5.83 × 10⁻⁶.
Full-grid power drift stayed below 3.47 × 10⁻⁷ at widths 1–3. Pupil flux
can vary as only part of the grid reaches the receiver. A repeat CPU run
gave identical fields and at most 8.55 × 10⁻⁸ relative ℓ₂ change in the rate.

An [independent Float64 calculation](classic-guard.csv) used NumPy 2.2.4,
the saved Classic phase arrays and the first frame's 2 ms wind displacement.
It interpolated each period separately, multiplied by exp(i √w λ₀ φ / λ)
for each layer of fractional strength w, applied separable Fourier transfers
and cropped to the same receiver support. AOS Float32 differed by
1.77 × 10⁻⁵ and 1.75 × 10⁻⁵ relative ℓ₂ at widths 2 and 5 respectively.
Against width 8 the independent field changed by 6.29% at width 2, 3.28%
at width 3 and 0.022% at width 5. Widths 7 and 8 still differed by 0.011%.
This tests periodic boundary sensitivity. Wider grids repeat the same
screens and cannot establish convergence in pitch or atmospheric extent.

## Offline closed loop

The [20 trajectories](loop-summary.csv) used one seed, published calibration
receipts, 96 noisy UInt16 camera frames each and next-frame actuator feedback
on CPU. Means and [paired RMS centroid displacements](loop-paired.csv) use
frames 49–96. Every closed run reduced wavefront error (WFE) relative to
its open control. The table compares geometric and width-2 Fresnel
propagation on matched screens.

| Plant and sampling | Closed WFS WFE (nm) | On-axis Strehl | Science centroid RMS (λ/D) |
| --- | ---: | ---: | ---: |
| Classic, cell overlap | 52.731 → 50.905 | 0.84159 → 0.83260 | 0.03094 |
| Classic, Fourier | 53.200 → 52.305 | 0.83914 → 0.82511 | 0.03073 |
| GPI2, ground only | 52.705 → 52.705 | 0.95539 → 0.95539 | < 10⁻⁹ |
| GPI2, 0 and 10 km | 55.327 → 54.831 | 0.95095 → 0.94690 | 0.02172 |
| GPI2, 0, 4.5 and 10 km | 53.674 → 53.456 | 0.95378 → 0.95074 | 0.01893 |

Classic used a 480 × 480 pupil, 800 nm, 2 ms steps and low-frequency
completion. Heights were 0, 1, 5, 10 and 12 km with fractions 0.45, 0.10,
0.10, 0.25 and 0.10. At width 2, the Fresnel change shifted the 212 valid
pre-noise spot centroids by 0.16608 px RMS with cell overlap and 0.16361 px
with Fourier integration. Changing just the sampling method shifted the
closed-loop centroids by 0.02670 px for geometric propagation and 0.02622 px
for Fresnel. These include feedback.

Two [additional closed-loop runs](classic-loop-padding.csv) at width 5
gave 50.507 nm and 0.83628 Strehl for cell overlap, 51.863 nm and 0.82900
for Fourier. Both centroid shifts relative to width 2 were about 0.01 λ/D
RMS. The gains, screen hashes and calibrations matched. These single-seed
comparisons cannot rank the algorithms statistically.

GPI2 used a 240 × 240 pupil, 750 nm pyramid sensing and 0.5 ms steps.
Its ground-only control gave identical raw ADC streams in both open and
closed loops. Two-layer fractions were 0.55 and 0.45, with 10 and 15 m/s
winds at 0° and 90°. Three-layer fractions were 0.55, 0.20 and 0.25,
with 10, 12 and 15 m/s at 0°, 45° and 90°. The offline GPI2 controller
copy needed explicit metre-OPD port labels for FilterGraphAlgorithms
0.13.10. No gains, numerical conversions, production instrument files or
calibration arrays changed. This run did not use a physical HIL link.

WFE is piston-removed, unweighted RMS OPD over the aperture, including tip
and tilt. The phase branch is nearest the geometric OPD. WFE alone omits
scintillation. Strehl uses the zero-frequency sample of a twice-padded
direct PSF divided by the diffraction-limited peak at equal pupil flux.
Centroids use a ±4 λ/D square. GPI2's diagnostic propagated the same
screens independently at 1550 nm with the same commanded OPD, ahead of
the science relay and coronagraph. Three-layer science WFE changed from
53.674 to 52.220 nm.

## GPU replay

The five-node Classic and eleven-node GPI2 Float32 plant graphs used zero
mirror commands and moving screens copied from CPU at setup and restaged
after reset. [Parity](parity.csv) covers frames 1, 6 and 12. Each backend
reproduced its first camera frame, complex field and photon rate exactly
after reset. The cross-backend comparisons use pre-noise rates because
camera RNG streams can differ.

| Maximum relative difference from CPU | CUDA | AMDGPU |
| --- | ---: | ---: |
| Complex field ℓ₂ | 1.19 × 10⁻⁵ | 4.95 × 10⁻⁶ |
| Pupil power | 1.11 × 10⁻⁶ | 8.05 × 10⁻⁷ |
| Photon-rate image ℓ₂ | 2.77 × 10⁻⁶ | 2.26 × 10⁻⁶ |
| Total photon rate | 1.13 × 10⁻⁶ | 7.94 × 10⁻⁷ |

The [performance measurements](performance.csv) use complete captured steps.
Each graph ran 16 warmups and a two-step allocation warmup, 128 steps for
allocation totals and 64 individually timed steps. Timings exclude setup,
CPU comparison, controller execution and host staging. They describe one
run on a shared host. The integrated GPU was especially variable across
runs.

| Median completed step (ms) | CUDA | AMDGPU |
| --- | ---: | ---: |
| Classic, width 2, cell overlap | 1.969 | 20.855 |
| Classic, width 2, Fourier | 2.101 | 23.521 |
| Classic, width 5, Fourier | 10.527 | 89.346 |
| GPI2, ground only | 3.350 | 48.711 |
| GPI2, 0 and 10 km | 3.407 | 49.466 |
| GPI2, 0, 4.5 and 10 km | 3.437 | 50.591 |

Device allocator deltas were zero in all 12 cases. Julia GC deltas were
zero on CUDA. On AMDGPU the width-5 Classic and ground-only GPI2 runs each
recorded 112 host bytes in seven allocations across 128 steps. Other
AMDGPU runs also showed occasional 112-byte totals on other profiles.
The measurements do not establish an allocation-free AMDGPU runtime.

[Nsight Systems and ROCprofiler traces](traces.csv) cover four warmed
steps per instrument and GPU. Width-5 Classic launched 55 CUDA or 73 AMD
kernels with five screen applications and four transfer multiplications.
Three-layer GPI2 launched 54 or 64 kernels with three applications and two
transfers. Each marked step had one completion wait and no host transfers.
These counts apply to the captured plant between ingress and egress.

## SPIDERS readbacks

Four previously captured SPIDERS frames on each GPU had seven host reads
totaling 842 bytes and 12 completion waits per frame. These covered a
128-byte mirror equality check, three 4-byte pixel status flags and three
intensity checks of 320, 191 and 191 bytes. The last check follows a
callback that can modify the SCC input. A shared status buffer could combine
the flags at their existing boundary, saving two copies while leaving the
wait count unchanged. The first status read spent most of its time waiting
for optical propagation. No SPIDERS validation was removed.

## Reproduction

AOS base `bf9af201b205e8a7a504a3160bb005f09610b3aa`, simulations
`321af0da7231597ce1a279a67e7607f76213a5e4`. Julia 1.13.4 on a Ryzen 7 6800H,
one Julia, BLAS and FFT thread, GeForce RTX 3080 with CUDA.jl 6.6.0 and
Radeon 680M with AMDGPU.jl 2.9.2, ROCm 7.2.1 and
`HSA_OVERRIDE_GFX_VERSION=10.3.0`. GPU scalar indexing was disabled.

CPU selectors covered `algorithm-graphs`, `core-optics`, `atmosphere`,
`execution-strategies`, `spatial-ao-residual`, `ka-cpu`, `quality` and
`reference-tutorials`. The tutorial loader emitted Julia world-age warnings.
Each GPU passed 254 focused atmospheric checks and 16 standalone plane-wave
checks. A bounds-enabled reproducer exercised Float32 shifts that round to
indices 0 and 49 for a 48-sample screen.

The sibling local archives contain the following evidence.

- `aos-layered-20261210-tyEG2t` contains the resolved environments,
  source checksums, raw screens, `confirm.jl`, `sampling.jl`, `guard.py`,
  the width-5 replay, complete-step traces and summary scripts.
- `aos-layered-closed-loop-20261210` contains `run-validation.sh`, paired
  controller runs, per-frame records, calibration checks and screen hashes.
  The initial wrapper reported a shell parse error after Julia finished
  the first 16 trajectories. All stored histories and setup records passed
  integrity and pairing checks. The three-layer matrix exited successfully.
- `aos-layered-spiders-20261210` contains readback and wait ledgers from
  `aos-spiders-overlap-20261210`.
