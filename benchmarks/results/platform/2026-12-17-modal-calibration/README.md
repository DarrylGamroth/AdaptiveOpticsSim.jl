# Representative SPIDERS and CAL2 calibrations

The historical iterative comparison is reproducible at revision `4b1c8c7e`.
Current scripts omit that experiment and retain its recorded timings.


**Keep correction disabled for the proposed CAL2 maps.** The existing eight
modes exercise the interface. The larger experiments below measure physical
capacity, recovery and contrast. None meets the 5% reconstruction requirement
over both amplitudes. The SPIDERS bundle fixes three inconsistencies in a
separate copy and preserves the recorded SCC regularization. No controller,
frozen calibration or simulator default changed.

## 1. SPIDERS measured response

The original integrator projects the LOWFS basis almost entirely away. The
ratio ‖H A L‖ / ‖L‖ is 7.30 × 10⁻⁷ for the archived SCC synthesis H, analysis
A and LOWFS commands L. All 14 columns occur in the 27 rejected columns.
[The builder](spiders.jl) recovers them by column equality, keeps the 414
authorized SCC directions, and computes a joint inverse with the 13 other
directions present. The 468-actuator synthesis has 428 controlled columns.
A rank and cross-response check rejects overlapping input spaces.
The two gain vectors follow their original ordering.

650 Fourier probes and 22,080 masked pixels give a 424-column SCC fit. The
spectral filter σ/(σ² + λ²) at λ = σ₁₀₀ = 1170.817 reproduces the archived
actuator map to 2.12 × 10⁻⁷ relative Frobenius error. The 349 singular
values above 10⁻⁴ σ₁ are a diagnostic. The ridge uses all the singular values.
The SCC fit, authorized output and combined command counts differ.

The SCC service reinterprets 16-bit words as Float16 and multiplies by
10⁻⁶. The original FITS values are Float32. Project the original actuator
estimate with the archived A before synthesis and packing, preserving the
original high-order coefficients. Using the new joint inverse on the
unrestricted actuator fit instead changes that projection by 1.10 × 10⁻⁴.
The packed map has relative error 2.04 × 10⁻⁴ and low-order leakage
3.43 × 10⁻⁵. The LOWFS service transposes its input, so the generated file
stores 388 pixels × 14 modes. The archived LOWFS inverse agrees with the
ridge of three times its masked response at σ₁₀. This is an empirical
scale in archive units.

[Read-back checks](spiders-checks.txt) use eight mixtures on each backend.
The four entries are relative LOWFS, SCC, combined gain-weighted command
and low-order identity errors. Maxima were 5.24 × 10⁻⁶, 2.84 × 10⁻⁵,
5.68 × 10⁻⁶ and 3.82 × 10⁻⁷. Two builds produced byte-identical FITS files.
The derived TOML retains references to the other local calibration files.
It has only been checked offline. No live service or hardware was commanded.

## 2. CAL2 calibration and fidelity

The GPI2 active-to-full completion is identity on 1,412 selected actuators.
Order a connected nearest-neighbor Laplacian basis by roughness. Omit the
uniform command and normalize each remaining column by its simulated
piston-removed RMS on 44,456 pupil points. Keep the physical field including
piston in propagation. This gives a smooth low-order test basis, independent
of the earlier eight Fourier modes. It does not establish the exact basis
of a deployed instrument. Reserving 28 leaves 1,383 SCC directions. A
1,532-direction independent SCC fit is impossible with this selection.

The GPI2 mirror supplies 2,304 full commands. Transpose native OPD and
amplitude at the publisher boundary. The three CRED2 Float32 camera graphs
use 4,096-square propagation at 1.55 µm. Both GPUs checked capture of every
graph node. The full CUDA sweep took 582.46 s for 1,411 pairs of ±2.5 nm
probes, checking exact flat repeatability afterward. Each branch fits all
directions including the other branch's nuisance coordinates, then keeps
only its owned rows. The Float64 Gram eigensolve discards σ ≤ 10⁻⁴ σ₁.
Against the retained projector the worst numerical error was 1.69 × 10⁻⁹.
[Rank and projection checks](fits.csv) precede conversion to Float32.

| SCC outputs | Total | LLOWFS rank | SCC rank | Median modal error at 0.625 nm | At 2.5 nm | Ideal residual RMS (nm) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 28 | 28 | — | 2.39% | 15.31% | 52.78 |
| 128 | 156 | 156 | 156 | 55.63% | 375.30% | 50.28 |
| 256 | 284 | 263 | 284 | 115.06% | 354.31% | 48.98 |
| 512 | 540 | 419 | 540 | 128.24% | 295.43% | 47.03 |
| 1024 | 1052 | 642 | 1052 | 290.20% | 345.73% | 44.41 |
| 1383 | 1411 | 670 | 1411 | 410.77% | 325.97% | 42.62 |

[CUDA](recovery-cu.csv) uses four independent draws per amplitude per size.
[AMDGPU](recovery-amd.csv) repeats the first two per amplitude. Coefficients
are scaled to a fixed combined pupil RMS. At 28 modes all four small CUDA
draws pass and all four larger ones fail. Even a full-rank 156-column fit
amplifies nonlinear residuals. With a [simultaneous two-camera fit](paired-cu-156.csv)
and SCC weight 1,000, the four small overall errors fall below 5%, while
low-order errors alone remain above 7% and all larger mixtures fail.
This diagnostic assumes a common instantaneous field. The rolling camera
does not supply one. Weights were exploratory.

A [linear out-of-band challenge](aliasing.csv) uses one broad 2.5 nm draw.
The 540-column map aliases its omitted component into 104.54 nm RMS. The
full linear map leaves 0.053 nm, yet a nonlinear image of the same draw
leaves more than three times the input RMS on every backend. Both omitted
directions and the linearization matter. The [ideal bound](projection.csv)
projects 320 actual corrected screens onto each pupil span using QR,
without sensing error, delay or stroke limits. Its starting mean is 54.53 nm.

Across flat, four mixtures and one corrected screen, maximum raw image
and flux errors relative to CPU were 1.04 × 10⁻⁵ and 9.32 × 10⁻⁶ on CUDA,
2.59 × 10⁻⁶ and 2.60 × 10⁻⁶ on AMDGPU. The much smaller F−U image differs
by up to 2.71 × 10⁻⁴ and its signed sum by 0.242%. On identical CPU
measurements, Float32 map application differs from Float64 by at most
5.20 × 10⁻⁵. Independently propagated results show more sensitivity.
For the full reference draw the relative modal errors are 3.37 on CPU,
3.35 on CUDA and 3.41 on AMDGPU. Half-poke tests cover eight selected
columns. SCC errors at 1052 and 1411 exceed 5% on both GPUs, reaching
25.84% on CUDA and 29.20% on AMDGPU. All sampled LLOWFS derivatives
agree within 0.057%. See images-*, challenge-*, maps-* and half-*.csv.

## 3. Convergence and optical contrast

[SPIDERS](spiders-loop.csv) uses the measured differential responses
and recorded gains for 16 static disturbances at peak command 0.005,
with 2,000 updates. Combined remaining reconstructed signal is 1.60%
but remaining actuator disturbance is 49.65%. The low-only case converges
to numerical zero. High-only retains 50.01%. Small reconstructed residual
alone is misleading when regularization suppresses weak directions.
This model excludes unmeasured optical cross-responses, service latency,
dead-actuator and piston conditioning, and detector noise. Differential
data alone do not establish a SPIDERS absolute contrast curve.

[The fast-loop replay](upstream.jl) steps the captured GPI2 production
plant on AMDGPU at simulated 2 kHz, using its UInt16 camera, previous
mean, 1,509-row reconstructor, modal reference, −0.3 integral feedback,
woofer, tweeter and filtered tip/tilt. [Clipping occurred](fast-loop.csv)
and remains in the screens. Discard 128 samples and keep 320. This is
a numerical controller replay without the RTC transport.

[CAL2 feedback](replay.jl) uses the first 160 retained samples for each
CUDA case. Average integrated image intensity over four samples for
LLOWFS and 20 per SCC state. Prime with F₁ and use F₁−U₂, F₃−U₂, F₃−U₄
and so on. Subtract the matching flat. Each update applies −0.05 times
the estimate starting at the next sample. The diagnostic clamps integrated
coefficients at ±0.2 nm, counting every excursion. The provisional receiver
would reject invalid updates. This replay adds the mirror contribution to
a fixed upstream trajectory. It omits matched reference injection back
into GPI2, final combined command conditioning and extra CAL2 noise.

| SCC outputs | Mean RMS (nm) | Mean contrast × 10⁴ | LLOWFS clips | SCC clips |
| ---: | ---: | ---: | ---: | ---: |
| Open | 55.899 | 1.02822 | 0 | 0 |
| 0 | 55.882 | 1.02833 | 1,079 | 0 |
| 128 | 55.915 | 1.02864 | 1,116 | 825 |
| 256 | 55.940 | 1.02972 | 1,109 | 1,776 |
| 512 | 56.014 | 1.02863 | 1,109 | 3,580 |
| 1024 | 56.143 | 1.02726 | 1,109 | 7,167 |
| 1383 | 56.262 | 1.02882 | 1,108 | 9,681 |

Contrast is mean unfringed intensity between approximately 4 and 9 λ/D,
divided by the peak through the same optics at 10 waves of tilt across the
input grid. The displaced peak gives 9.35 pixels per wave. Every case has
80 unfringed frames and seven available SCC updates. The 1024 case's
0.093% decrease comes with worse RMS and 7,167 of 7,168 SCC coefficients
clipped across those updates. No robust improvement follows from this
one 80 ms track. For 128 outputs AMDGPU repeated the first 60 samples.
Maximum relative discrepancies were 1.35 × 10⁻⁸ in RMS and 1.02 × 10⁻⁶
in contrast. The CPU checks cover individual optical fields at the camera
inputs, output images and map application. Only CUDA ran the full sweep.

The next informative experiment is to calibrate around a distribution of
corrected GPI2 residuals with temporal averaging and measured noise,
reserve independent tracks for testing, and evaluate a regularized
estimator against both branches' authority limits before closing the loop.

## 4. Dense or iterative

All tested Float32 maps are fully populated. Exact CSC with 32-bit indices
approximately doubles storage (362,545,152 to 725,095,840 bytes for the
largest SCC map). Keep the dense map restricted to owned outputs. The
comparison uses device-resident arrays, one fixed in-band draw with 1%
white noise, four CPU BLAS threads, a warmup and medians of five batches.
Each batch uses 12 dense calls or one solve, synchronized at the end.
Right-scaled CGLS gets the same ridge on SPIDERS. CAL2 uses zero damping
and compares against the retained map. Truncation and early stopping are
different filters on the rank-deficient low branch. The full-rank SCC
case avoids this ambiguity. Solver timing excludes final projection.

| Backend | SPIDERS dense / 32 iterations (ms) | Largest CAL2 SCC dense / 32 iterations (ms) | CAL2 solver relative error |
| --- | ---: | ---: | ---: |
| CPU | 1.211 / 73.13 | 15.37 / 875.50 | 1.296 |
| CUDA | 0.066 / 12.12 | 0.999 / 364.37 | 1.294 |
| AMDGPU | 1.216 / 53.80 | 6.93 / 496.27 | 1.294 |

SPIDERS CGLS agrees within 2 × 10⁻⁷ after 32 iterations but costs more.
The largest SCC disagreement exceeds the 10⁻³ target on every backend.
The numbers in solver-*.csv are indicative, as host work and GPU runs
overlapped. Do not infer throughput from these timings.

Prefer the [separate CUDA rerun](repeat-cu.csv) for scaling. Dense SCC
application took 0.061, 0.206 and 0.536 ms at 128, 512 and 1,383 outputs.
The largest 32-iteration solve took 43.69 ms and still had relative error
1.294. Map validation results were byte-identical. A [second CPU
process](repeat-cpu.csv) measured 12.91 ms dense and 915.36 ms iterative
at full size. Other users of the machine were not controlled.

## Reproduction and files

See [the plan](ANALYSIS_PLAN.md) and the two input SHA-256 lists. AOS
51c4998d, simulations 63de441 with local edits, Proper 9df4ed4 (0.4.7),
PipeWireAORTC 0.9.1, HIL 0.6.1, Julia 1.13.5, CUDA.jl 6.6.0 on RTX 3080,
AMDGPU.jl 2.13.1 on Radeon 680M. The project's Julia 1.13 floor excludes
the 1.10 LTS. Local SPIDERS service checkouts had existing edits. Relevant
revisions are spiderman f10502e, integratorservice b1cf30b, lowfsservice
a3a3f85 and sccservice 1ba895b. Service equations are in their respective
src/state-machine.jl files. The study uses FITS read-back and numerical
replay only.

Use separate GPU application environments with the above packages,
FITSIO, YAML and standard libraries. Set APP to the CPU/CUDA environment,
AMD to the AMDGPU environment and PIPEWIREAO_PREFIX to the local PipeWire
artifact. Allow about 4 GiB of free storage. From the repository root run

```sh
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_LOAD_PATH="@:@stdlib"
export HSA_OVERRIDE_GFX_VERSION=10.3.0 ROCM_PATH=/opt/rocm
B=benchmarks/results/platform/2026-12-17-modal-calibration
S=../adaptive-optics-simulations
work=$(mktemp -d)
mkdir "$work/results" "$work/out"
julia --startup-file=no --project="$APP" "$B/check.jl"
julia --startup-file=no --project="$APP" "$B/build_spiders.jl" \
    /mnt/datadrive/DATA "$HOME/spiders-working/spiderman/spiderman-config.toml" \
    "$work/out/spiders" "$work/results" "$work"
for stage in images solver
do
    for backend in amd cpu cu
    do
        project=$APP
        if [ "$backend" = amd ]
        then
            project=$AMD
        fi
        STUDY_STAGE="$stage" julia --startup-file=no --compiled-modules=existing \
            --project="$project" "$B/run.jl" "$backend" "$S" "$work" \
            "$work/out" "$work/results"
    done
done
```

The ordered driver consolidates the steps executed in persistent sessions.
It shares [the earlier registration and frame helpers](../2026-12-17-calibration-convergence/measure.jl).
The initial AMD stage supplies the basis and corrected screens. CPU supplies
the reference images. CUDA builds the interaction matrix and all maps.
The solver stage reads those products. Compare numerical metrics because
degenerate eigenvectors can rotate across BLAS builds. The original run
also compared independently built host bases byte for byte.

The retained local bundle occupies about 1.5 GiB. The hashes in
[bundle.sha256](bundle.sha256) are for this exact copy, including absolute
paths in the SPIDERS config. CAL2 directories are named by SCC count.
Use the first 28 + count columns of commands.fits, multiply by coefficients
in metres, then apply the GPI2 tweeter response. Interaction rows contain
50,176 LLOWFS followed by 65,536 SCC intensities per nm. Subtract low-flat
from LLOWFS or scc-flat from F−U. Use row-major camera order and multiply
by the transpose of the corresponding FITS map as read by Julia to obtain
nm. Maps, flats and command columns must stay together. No matched
GPI2 reference maps are supplied for these rejected candidates.
