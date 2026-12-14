# CAL2 and SPIDERS camera propagation

This study follows the [instrument sampling measurements](../2026-12-14-instrument-sampling/README.md).
It retains the optical prescriptions, camera windows and model clocks. All
measurements are offline. They exclude the RTC, transport, GUI and scheduling.

The [follow-up study](../2026-12-14-sampling-validation/README.md) tests a
separately calibrated broadband main beam, spatial and temporal refinement,
and a transposed FFT on the original CAL2 grids.

## CAL2

The first experiment applied the existing fixed-plane cache with an
experimental 3,500 MiB limit per train. On LLOWFS the 4096² grid retained
1,249.22 MiB of phases and 1,024.88 MiB of masks. Median time was about
86 ms, down from 94 ms. On the 3072² fringed SCC grid, the cache retained
865.13 MiB of phases and 648.75 MiB of masks. Median time fell from
62.6 to 57.0 ms. This experiment exceeded the ordinary 128 MiB budget.
The higher limit is excluded from the implementation.

The compact version retains the two one-dimensional arrays that PROPER
used to generate each phase. At preparation it puts the scale on the
horizontal axis and checks every table entry at field precision.

```text
P[i,j] = (scale × x[j]) × y[i]
```

The test uses ordinary multiplication with no complex conjugation. A
mismatch falls back to the ordinary train. PROPER still selects waist
transitions, generates phases and plans FFTs. The cached train retains
its entrance, sampling and each aperture or lens calculation. Phase
storage here excludes FFT workspaces, other fixed optical maps and
transient preparation storage.

Each branch used its original sampling, a circular entrance pupil and three
OPD ramps, 0 and ±400 nm × (u − 0.4v) in normalized pupil coordinates.
The test compares the final complex field, pixel-integrated intensity and
total flux, resets the graph and checks that the original output returns.
All nine optimized CUDA results matched ordinary CUDA exactly in those
metrics. Maximum errors against CPU were 7.44 × 10⁻⁶ in relative field
norm, 1.14 × 10⁻⁵ in relative image norm and 1.04 × 10⁻⁵ in relative flux.

| Branch | Kernels before → after | Median ms before → after | p95 ms after | Median reduction | Cached phase bytes |
| --- | ---: | ---: | ---: | ---: | ---: |
| LLOWFS | 241 → 187 | 94.172 → 88.677 | 89.043 | 5.84% | 1,278,576 |
| Fringed SCC | 291 → 227 | 61.808 → 58.800 | 58.868 | 4.87% | 1,180,416 |
| Unfringed SCC | 291 → 227 | 61.796 → 58.798 | 58.917 | 4.85% | 1,180,416 |

Each measurement uses one captured camera graph. After 12 warm-ups and
eight counter warm-ups, the two implementations alternate first position
over eight blocks of eight steps. Both measured zero warmed host and
device allocation bytes. The times include step completion and exclude
illumination generation and staging. These individual camera service times
exceed the 0.5 ms source interval. Reducing FFT sizes would need a separate
optical convergence and calibration study.

See [timings](cal2.csv), [raw samples](cal2-samples.csv) and
[numerical comparisons](cal2-parity.csv).

## SPIDERS nominal cameras

The nominal relay uses the ZEMAX configuration 5 prescription as authored
in the simulation checkout. PROPER propagates a 1024² grid at 1.55 µm.
This route retains the aperture, masks, measured BAX307 mirror and camera
pixels. It omits fitted screens, ghosts and finite bandwidth. It uses an
authored scalar prescription, with no live ZEMAX dependency.

The joint graph can use the same prepared propagation as a standalone
train up to the optical fork. Each suffix receives its own copy of the
raw complex field and resumes at the original surface. The suffix owners
no longer prepare unused whole-train caches. Both SCC phases and LLOWFS
are still published on every matched step. Unequal mirror inputs select
the independent route.

| One held pupil per 10 ms exposure | Kernels before → after | Median ms before → after | p95 ms after |
| --- | ---: | ---: | ---: |
| Shared relay | 203 → 171 | 4.095 → 3.506 | 3.546 |
| Independent control | 152 → 152 | 3.883 → 3.871 | 3.899 |

The [previous run](../2026-12-14-instrument-sampling/paired.toml) and
[this replay](paired.toml) use the same GPU, simulation revision and
dependency versions. The shared median fell 14.4%. It was faster than
the current independent control in all eight alternating pairs of 32
measured submissions per route, with 64 warm-ups before each block.
A private unequal buffer forces the control route without changing
either camera's optical inputs. Both routes measured zero host and
device allocation bytes. The maximum paired relative image difference
was 1.39 × 10⁻⁷ and the maximum relative flux difference was 2.54 × 10⁻⁸.

After timing, [Nsight Systems](kernels.csv) attributed every kernel in
four matched and two independent samples to one CUDA graph launch each.
The shared train still uses 60 FFT kernels and three pixel integrations.
Quadratic phase fills and applications each fell from 37 to 20 and field
scales from 14 to seven. The independent route uses 78 FFT kernels and
only two integrations.

Three matched inputs and one deliberately unequal mirror input exercise
both chopping phases. The [11 complex field comparisons](fields.csv)
against independently stepped CPU branches had maximum relative L₂ error
3.18 × 10⁻⁶ and maximum fractional energy error 2.71 × 10⁻⁶. The 19 image
and detector comparisons had maximum relative L₂ error 2.81 × 10⁻⁶ and
maximum fractional flux error 2.71 × 10⁻⁶.

### Exposure sampling

The default `spiders/simulation/configuration.yaml`
uses ten distinct 1 ms pupil samples per 10 ms exposure. The replay stages
ten precomputed pupils in sequence, holds the mirror fixed, and emits
LLOWFS plus the active SCC detector. It excludes source evolution and RTC
feedback. After eight warm exposures, 64 [exposures](exposures.toml) took
35.274 ms median and 35.304 ms p95, down from 41.199 and 41.249 ms in
the [earlier run](../2026-12-14-instrument-sampling/exposures.toml).
Warmed host and device allocations were zero. Both chop phases reproduced
exactly after reset. Maximum relative image and total flux errors against
CPU were 2.96 × 10⁻⁶ and 2.66 × 10⁻⁶.

At this median, GPU camera service alone supports about 28 exposures/s.
The held-pupil PROPER profile fits the 10 ms interval for optical replay,
but changes the simulated temporal response. The two controller choices
in the simulation checkout are `spiders/profiles/simulator/cpu.yaml` and
`spiders/profiles/proper-controller/cpu.yaml`, with their corresponding
host examples and optical calibrations. For the held option see
`spiders/profiles/proper-controller/host.cuda.example.yaml`. The authored
source and atmospheric step both advance by 10 ms in this profile.
Changing wall pacing alone leaves the source and exposure clocks intact.

## SPIDERS fitted SCC

The fitted controller uses the imported `spiders-sim` and `spectre`
sky model. Its empirical SPEC/iFTS window is 221² at 7.86 pixels per
λ/D. The nominal PROPER camera above uses about 6.55 pixels per λ/D.
Direct pixel subtraction across those two prescriptions would conflate
optical and sampling differences. LLOWFS uses the nominal relay in both.

The [three fitted configurations](models.csv) keep the 512² propagation
grid, detector window, fitted screens, source and live mirror sampling.
All omit the signed fitted pixel MTF. The frozen medium model has 13
coherent paths, including the main beam, optical ghosts, fitted copies
and a fixed empirical ghost. The first comparison removes the ghosts
while retaining three propagation anchors and eight wavenumber channels
across the 1.5% band. The second also selects the fast monochromatic preset.
The full 1024² fitted preset was outside this comparison.

| Fitted SCC optics | Fringed median / p95 ms | Unfringed median / p95 ms | Kernels F / U | Change in selected F − U |
| --- | ---: | ---: | ---: | ---: |
| Medium, ghosts | 10.222 / 11.002 | 9.468 / 10.277 | 1,596 / 1,596 | Reference |
| Medium, main beam | 3.007 / 3.014 | 2.876 / 2.882 | 488 / 488 | 0.765% |
| Fast, main beam | 1.561 / 1.567 | 1.129 / 1.134 | 207 / 186 | 3.615% |

Each row measures **one SCC intensity graph per phase**. Excluded costs
include staging, source, LLOWFS, temporal accumulation, detector and RTC.
The graphs ran for eight warm-up and 64 measured steps after numerical
checks and a reset. The [timings and errors](fitted.csv) compare CUDA
against CPU within each optical model. Maximum relative image error was
7.09 × 10⁻⁶ and maximum relative total flux error was 3.03 × 10⁻⁶.
The captured graph stages the six validation flags on its own stream
before the existing completion wait. The previous synchronous read after
the wait cost 1,024 host bytes per 64 steps in every case. Repeating all
six runs measured zero host and device bytes with identical CPU parity
metrics.

[Model differences](fitted-differences.csv) are computed on CPU. Each
model receives the same three source snapshots with mirror actuator 100
set to 0, 0.01 and −0.015 and actuator 200 at −2 times that value. Each
fringed and unfringed pair uses identical inputs. For each pair, compare
the signed difference D = F − U over the 12,703 pixels selected by the
fitted calibration mask. The table reports the maximum across probes of
‖Dtrial − Dmedium‖₂ / ‖Dmedium‖₂. Removing ghosts changes the full-window
difference by at most 0.541%. Restricting to the selected pixels and
switching from broadband main beam to fast changes it by up to 3.49%.

The two new exports were temporary, in-memory graph substitutions.
The fitted asset hashes and source revisions matched. With relative paths
normalized, the three main-beam propagation records matched the frozen
model. All 84 shared numerical FITS arrays matched element for element
across both broadband models, including imaginary extensions. Removing
paths changed the coefficient, anchor and visibility arrays. The exporter
emitted JAX static-array warnings during cold compilation. Array comparison,
graph replay and reset check the resulting data. They do not validate the
optics against an independent physical measurement.

Keep the matched calibration for each existing profile. The reduced
models are useful for speed studies. Selecting one for feedback calls for
its own calibration and held-out reconstruction and contrast checks.
No calibration, controller profile or application was changed.

## Earlier timing results

The [December 12 single-graph measurement](../2026-12-12-optical-validation/spiders-frame-summary.csv)
on the RTX 3080 took 3.904 ms per matched SPIDERS submission over 2,000
timed frames. It included both detectors with one pupil per exposure.
The comparable held replay here takes 3.506 ms. The ten-input clocked
measurement covers ten propagations per exposure. On the separate fitted
path, [December 9 fringed SCC timing](../2026-12-09-sh-mosaic-fitted-spectral/fitted.md)
was 10.268 ms for the ordinary implementation and 10.223 ms for a spectral
table experiment. The current 10.222 ms is close to those results. These
comparisons across dates are historical context. The paired and fixed-input
runs above provide the controlled comparisons.

In the simulation checkout, `cal2/ANALYSIS_PLAN.md` records the October 29
optical-only replay. On the RTX 3080 its experimental Float32 LLOWFS and
SCC medians were 8.01 and 6.81 ms over 20 samples. Both optical grids
were 1024². The measurement excluded pixel integration and detector
response. Simulation commits `22a4c15` and `59afb01` subsequently introduced
the camera grids and selected the matched Float32 calibration. The 4096²
LLOWFS and 3072² SCC arrays have 16 and nine times as many samples per
plane. The [prior profile](../2026-12-14-instrument-sampling/kernels.csv)
attributes most of the time to optical transforms and phase operations.

### CAL2 grid check with current optics

The [coarse-grid replay](cal2-grids.csv) changes propagation size in
memory and derives the corresponding optical pitch. The 240² pupil,
15 µm detector pitch, 224² LLOWFS and 256² SCC camera windows stay
fixed. The authored reference retains its calibrated input pitch.
There were eight warm-ups and 32 measured steps per graph, with zero
host and device allocations. Times are per camera for a single input.

| Grid | LLOWFS ms | Fringed / unfringed ms | LLOWFS response change | Fringed response change | SCC difference response change |
| --- | ---: | ---: | ---: | ---: | ---: |
| 4096² LLOWFS, 3072² SCC | 88.49 | 58.77 / 58.87 | Reference | Reference | Reference |
| 2048² both | 20.50 | 25.14 / 25.14 | 25.21% | 1.39% | 7.04% |
| 1024² both | 5.11 | 6.49 / 6.20 | 75.39% | 10.97% | 40.84% |

Response is the tilted image minus the flat image, measured by relative
L₂ difference from the authored grid. For SCC the last column uses
(Ftilt − Utilt) − (Fflat − Uflat). At 1024² the LLOWFS total flux differs
by at most 2.08% despite a 75% change in response. The SCC optical
sample pitch reaches 31.43 µm at 1024². Even at 2048² its 15.72 µm
pitch exceeds the detector pitch. These comparisons quantify changes
to the calibrated model. The authored grid itself has discretization
error. Keep the current sizes for feedback and use the smaller grids
only for exploratory work.

## Reproduction

AOS started on `main` at `d762a58a4f74638501d2be9ade0ebf8a3ecc70ec`
in `~/workspaces/codex/AdaptiveOpticsSim.jl`. This includes the local
uncommitted work from the preceding instrument sampling and interface
changes, including removal of the FilterGraphs pilot. The sibling
`adaptive-optics-simulations` checkout was on `main` at
`5492cc113422921fdd9250a29c7d8c111b3c7aa0`. Its pre-existing untracked
CAL2 documentation and Copper RTC files were left alone.

Julia 1.13.5, CUDA.jl 6.6.0, Proper.jl 0.4.6, PipeWireAORTC 0.9.0,
RTX 3080 10 GB, driver 620.70.06, default CUDA math. One Julia thread
and one BLAS and host FFT thread. The project excludes Julia LTS 1.10.
The run used an isolated copy of the instrument benchmark environment
with AOS pointing to this working tree. Equivalent commands from AOS
with the sibling checkouts and generated optical assets in place follow.

```bash
envdir=benchmarks/cuda/instruments
sim=../adaptive-optics-simulations
out=$(mktemp -d)
julia --startup-file=no -t1 --project="$envdir" -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no -t1 --project="$envdir" "$envdir/camera_replay.jl" "$sim"
julia --startup-file=no -t1 --project="$envdir" "$envdir/camera_grids.jl" "$sim" coarse
nsys profile --trace=cuda,nvtx --sample=none --cpuctxsw=none \
  --capture-range=cudaProfilerApi --capture-range-end=stop \
  --cuda-graph-trace=node --cuda-trace-all-apis=true --export=sqlite \
  --output="$out/relay" julia --startup-file=no -t1 --project="$envdir" \
  "$envdir/branches.jl" cuda "$sim" trace
python3 benchmarks/check_cuda_capture.py --timings "$out/relay.sqlite"
julia --startup-file=no -t1 --project="$envdir" "$envdir/exposures.jl" cuda "$sim"
for variant in noghost fast; do
  preset=medium
  if [ "$variant" = fast ]; then preset=fast; fi
  JAX_PLATFORMS=cpu OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
    ../spectre/.venv/bin/python tools/export_optical_paths.py \
    --spectre-revision 336ba8db23a14b75e500c95f1472f102b1257b87 \
    --spiders-sim-revision 5b9bdb92703d303aa9dc85e23c3e716162297fac \
    --artifact-manifest-sha256 7518b28527e3923a1f94e56f0e8e395719abae76074ac3cbe97abe0b5273a6b7 \
    --no-mtf --mode sky --preset "$preset" --no-ghosts --output "$out/$variant"
done
julia --startup-file=no -t1 --project="$envdir" "$envdir/fidelity.jl" "$sim" "$out"
```

## Regression checks

The CPU prepared-train and shared-prefix selectors reported 535 passes.
The CUDA optical-train selector reported 943 and the compiled-path
selector 6,663. The camera and fitted benchmarks passed 66 and 135
checks respectively. The CUDA graph trace produced the expected Nsight
library-path diagnostics. Timings were collected outside the capture
range. The AMDGPU 2.9.2 compiled-path suite reported 6,550 passes as a
portability check. No AMDGPU timing claim is made.

The new phase test rejects stale factors that agree along the axes but
differ at an interior point. A non-power-of-two grid exercises Float32
normalization rounding. The status test supplies a host error with a
clean device buffer to catch a second read after synchronization. Both
GPU suites also check six invalid input conditions, failure before step
publication, reset and subsequent valid replay.

```bash
julia --startup-file=no -t1 --project="$envdir" -e '
    using AdaptiveOpticsSim, LinearAlgebra, Test
    BLAS.set_num_threads(1)
    AdaptiveOpticsSim.Backends.set_fft_provider_threads!(1)
    include("test/proper/prepared_train.jl")
    check_prepared_train(Array, AdaptiveOpticsSim.Backends.HostComputeDevice())
    include("test/proper/shared_prefix.jl")'
julia --startup-file=no -t1 --project="$envdir" test/cuda_proper_optical_train.jl
julia --startup-file=no -t1 --project="$envdir" test/cuda_compiled_paths.jl
# ROCm on the Radeon 680M. Use the test/proper environment with AMDGPU added.
HSA_OVERRIDE_GFX_VERSION=10.3.0 ROCM_PATH=/opt/rocm \
  julia --startup-file=no -t1 --project="$amd_env" test/amdgpu_compiled_paths.jl
```
