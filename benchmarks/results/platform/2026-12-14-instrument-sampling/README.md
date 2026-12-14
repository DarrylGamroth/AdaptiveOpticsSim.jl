# Instrument sampling and CUDA replay

Follow-up to the [instrument baselines](../2026-12-14-instrument-replay/README.md).
The goal is to preserve the optical response while reducing time per frame.
Pacing sets wall-clock scheduling. Changing it does not change the number of
optical samples in a modeled exposure.

## GPU profiles

[Nsight Systems results](kernels.csv) report summed kernel duration per
submission. The percentages below refer to kernel time within each trace.
Use the unprofiled measurements for elapsed time. Every recorded kernel in
the 24 configured plant and camera steps belonged to its step's single
CUDA graph launch. The CAL2 cases include external illumination and the
other three cases retain their configured noise models.

| Configuration | Kernels per step | Main costs |
| --- | ---: | --- |
| REVOLT Copper | 27 | Pyramid 98.4%, including FFTs at 64.1% of the total |
| CAL2 LLOWFS | 241 | FFTs 60.9%, quadratic phase 19.8%, field scaling 9.7% |
| CAL2 SCC, fringed | 291 | FFTs 59.7%, quadratic phase 19.0%, field scaling 10.5% |
| CAL2 SCC, unfringed | 291 | Same FFT, phase and scaling counts as fringed |
| GPI2 optical reference | 177 | Pyramid 78.2%, science relay 20.1% |
| REVOLT Classic | 24 | FFTs 46.8%, moving screens 17.1%, pupil packing 13.4% |

For Copper the nine kernels from pupil phase through binning take 4.89 ms
of 4.97 ms summed GPU time. For GPI2 the 141 kernels from optical entrance
through the final centered copy take 0.87 ms. Its nine Pyramid kernels
take 3.37 ms. Removing launches alone is a poor predictor of frame time.

## CAL2 camera sampling

The [grid study](camera.csv) holds the entrance pupil at 240², wavelength
at 1.55 µm and detector pitch at 15 µm. It preserves the centered 224²
LLOWFS and 256² SCC windows selected by the calibrated C-RED 2 profile.
Each graph receives a flat pupil and 400 nm of OPD times (x − 0.4y), with
x and y in pupil diameters. Response error compares the signed difference
of the two images. Flux error is the larger absolute fractional change.
The reference is a finer grid with the same prescription. It measures
sampling sensitivity and carries its own discretization error.

| Camera | Grid | Median ms | Flat image error | Response error | Flux error |
| --- | ---: | ---: | ---: | ---: | ---: |
| LLOWFS | 3072 | 50.47 | 6.68% | 13.91% | 0.0147% |
| LLOWFS, authored | 4096 | 94.49 | 0.153% | 1.54% | 0.0128% |
| LLOWFS reference | 5120 | 193.26 | — | — | — |
| SCC fringed | 2048 | 25.15 | 0.825% | 1.06% | 0.282% |
| SCC fringed, authored | 3072 | 62.56 | 0.743% | 1.13% | 0.124% |
| SCC fringed reference | 4096 | 117.23 | — | — | — |
| SCC unfringed | 2048 | 25.16 | 0.824% | 1.06% | 0.282% |
| SCC unfringed, authored | 3072 | 62.57 | 0.745% | 1.13% | 0.124% |
| SCC unfringed reference | 4096 | 117.32 | — | — | — |

Keep both calibrated grids. At 2048 the SCC optical cells are 15.72 µm
wide, larger than a detector pixel. The faster case needs a differential
fringe and held-out reconstruction check before adoption. A smaller
detector window would address little of the cost. Pixel integration plus
validation accounts for about 0.11% of GPU time in the current windows.

The frozen pixel integrators use input pitches of 11.810048 µm for
LLOWFS and 10.47694 µm for SCC. Recomputing the optical geometry at the
same resolutions gives 11.810110 and 10.477240 µm. Changing only this
binding changed the images by up to 0.0296% and 0.0186%, respectively,
and flux by at most 0.000106%. Refresh the pitches with the next camera
export and validate the corresponding calibration together. The comparison
keeps the original files intact.

## Pyramid sensitivity and Copper settings

The [sensor sweep](pyramid.csv) uses unit irradiance and preserves the
instrument's wavelength, aperture, detector geometry and modulation radius.
It varies pupil resolution and angular quadrature separately, then combines
the changes for Copper. Each reported sensitivity is a signed difference
between the images for opposite wavefronts. The perturbations in waves
are ±(x − 0.4y)/32 and ±sin(2π(7x − 3y))/32. Coordinates span one pupil
diameter. The metric is ‖trial − reference‖₂ / ‖reference‖₂ over the full
detector. No image normalization or centroid fit can hide an orientation
or gain error. Flat-field flux uses Float64 sums. All 25 cases replayed both
probes identically after reset.

Two complete sweeps returned identical numerical errors. For the three
presets the same probes were also evaluated on CPU. Comparing CUDA to CPU
at fixed sampling gives the following relative errors.

| Preset | Flat | Tilt response | Ripple response | Flat flux |
| --- | ---: | ---: | ---: | ---: |
| Copper 480 / 32 | 4.06 × 10⁻⁷ | 2.07 × 10⁻⁵ | 9.29 × 10⁻⁷ | 3.56 × 10⁻⁷ |
| Copper 240 / 96 | 1.61 × 10⁻⁷ | 1.57 × 10⁻⁵ | 6.93 × 10⁻⁷ | 9.34 × 10⁻⁸ |
| GPI2 240 / 24 | 1.45 × 10⁻⁷ | 7.25 × 10⁻⁶ | 5.45 × 10⁻⁷ | 5.99 × 10⁻⁸ |

The next table compares sampling choices on CUDA against 960 / 128.

| Copper pupil / angles | Sensor median ms | Flat error | Tilt response error | Ripple response error |
| --- | ---: | ---: | ---: | ---: |
| 480 / 32, default | 4.887 | 0.626% | 19.98% | 0.856% |
| 240 / 64 | 2.429 | 0.517% | 0.336% | 0.386% |
| 240 / 96, fast | 2.552 | 0.517% | 0.336% | 0.386% |
| 480 / 64 | 9.726 | 0.192% | 0.132% | 0.161% |
| 960 / 128, reference | 84.317 | — | — | — |

At the original 480 samples, changing only the angle count from 32 to 64
reduces tilt-response error against 128 angles from 19.97% to 0.0013%.
All three agree in flat flux within 10⁻⁷. More angular samples matter even
when the pupil is well resolved. The combined comparison favors the existing
fast preset for the next calibration. Its smaller pupil changes spatial
sampling of the DM and atmosphere, so these idealized sensor probes cannot
establish closed-loop tracking or high-order turbulence accuracy.

The two full production plants include detector noise and the same five
atmospheric layers. Both executed one captured graph, with zero Julia heap
and CUDA.jl device allocation bytes over 256 warmed steps each.

| Copper preset | Pupil | Angles | Kernels | Median ms | p95 ms |
| --- | ---: | ---: | ---: | ---: | ---: |
| Default | 480 | 32 | 27 | 4.957 | 4.976 |
| Fast | 240 | 96 | 356 | 2.583 | 2.593 |

The 47.9% reduction comes with more kernels in a single graph. The existing
CUDA batch policy groups the 512² transforms two at a time for 96 angles.
The 500 Hz model advances by 2 ms per exposure. The simulation configuration
requests 500 Hz pacing, whereas the standalone scenario requests 80 Hz.
These measurements exclude RTC transport, controller work and scheduling.
A second 256-step run gave medians of 4.951 and 2.576 ms respectively,
again with zero measured host and device bytes.

For GPI2, 24 angles at 3 λ/D give 0.150% tilt error against 96 angles.
Dropping to 18 gives 12.2%. At 24 angles the 240-sample pupil has 0.693%
tilt and 1.24% ripple error against a 480-sample pupil. At 120 samples
these grow to 1.77% and 3.63%. Preserve the current detector lattice and
24-angle quadrature. The optical reference uses the authored ground layer.
The earlier three-layer Fresnel replay changes the optical model as well
as the number of layers.

## Copper calibration

Built an isolated application from the committed Copper instrument with
only the scenario's plant mode changed to `fast`. The registered Copper
environment used AOS 0.4.3, AdaptiveOpticsCalibration 0.18.1 and
PipeWireAORTC 0.9.0. The built runtime graph specifies 240 pupil samples,
96 modulation angles and the original 2 ms exposure.

The simulated lamp campaign used 57,878 illuminated exposures and 32
separate dark frames. The recipe selected Hadamard at rank 248 with
cutoff 0.82444208 on the validation probes before opening either locked
repeat. The background and negative correction matrix are bound to the
built RTC graph. The [held-out comparison](locked.csv) replays both
matrices through the same acquisition graph on the new captures. The
original matrix digest matches the source digest of the RTC FITS binding.

| Locked repeat | Zero command | Original matrix | New matrix | SSE reduction |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 0.70247 | 0.06883 | 0.02477 | 64.0% |
| 2 | 0.70247 | 0.06725 | 0.02331 | 65.3% |

The errors are sums of squared physical actuator errors in µm² OPD. The
comparison measures transfer of the old calibration onto the new plant.
It does not compare the two plants at their respective calibrations.
The sibling checkout retains the separate candidate under
`build/copper-fast-20261214/`. The acquisition metadata and raw frame
hashes are in `capture-provenance.json`. Regenerate the simulated
captures to replay the fit. The selection SHA-256 is
`786d8efd4355b575604e220d3816a3d99de5432890be7c8a28c9606fec7ba425`.

The [tracking comparison](tracking.csv) uses the captured noisy fast
plant, the instrument's controller equations, the same background and
one exposure of command delay. The original gain, pole, anti-windup and
command limits apply to both matrices. Each trajectory lasted 512 frames
at 2 ms per frame. After reset, the two matrices saw identical incident
variance sequences and identical first detector words for each seed pair.
The table reports piston-removed pupil RMS pooled over frames 129–512.

| Seeing / detector seeds | Incident nm | Original residual nm | New residual nm | Reduction |
| --- | ---: | ---: | ---: | ---: |
| 17 / 117 | 297.68 | 243.33 | 242.82 | 0.21% |
| 23 / 123 | 350.28 | 264.80 | 263.89 | 0.34% |

No command clipped and no detector reached its upper rail. The smaller
closed-loop change limits the conclusion from the static scores. Keep
the candidate separate until longer disturbance and recovery runs check
the new sampling. No running service, deployed calibration, pacing or
controller tuning changed. The initial map directory contained a different
system flat. The digest check rejected it. The tracking run used the
documented map set with its verified zero flat.

## GPI2 optical relay

The [relay trial](relay.csv) holds the optical model and all graph ports
fixed. The benchmark first supplied the existing prepared scalar train
explicitly. The ordinary noise-disabled graph used 171 kernels in one
launch and took 4.066 ms median. The prepared graph used 128 kernels and
took 3.816 ms. It was faster in all 12 paired blocks. Across three further
steps the largest relative science-image difference was 8.56 × 10⁻⁷ and
the largest fractional flux change was 3.61 × 10⁻⁸. Pupil fields, sensor
rates and ADC codes were identical. Both passed CPU and reset checks.

The CUDA extension now selects the same fixed-phase preparation for 480²
ComplexF32 fields as for 1024² fields, on SM 8.6 with 5 MiB of L2 and
default CUDA math. The existing per-train cache budget of 128 MiB and
ordinary fallback remain in force. Selection uses no instrument name.

With the production policy enabled the comparison uses the ordinary
propagator as a benchmark control on the same GPU. Each path runs 12
blocks of 24 steps, rotating the first path. All blocks favored preparation.

| GPI2 model | Ordinary kernels | Prepared kernels | Median ms, ordinary → prepared | p95 ms, ordinary → prepared |
| --- | ---: | ---: | ---: | ---: |
| Noise disabled | 171 | 128 | 4.066 → 3.817 | 4.084 → 3.836 |
| Configured | 177 | 134 | 4.098 → 3.847 | 4.115 → 3.866 |

The configured plant saves 6.1% of median time per frame. All four
paths captured all 12 nodes in one CUDA graph and measured zero host
and device allocation bytes. An additional allocation profile of 2,000
prepared configured steps found no Julia heap allocations. The 164 checks
include CPU comparisons with noise disabled, reset and a separate noisy
comparison between the two CUDA paths. The largest science image and flux
errors against CPU were below 2.72 × 10⁻⁶ and 1.72 × 10⁻⁶ respectively.

## SPIDERS routing

The [paired replay](paired.toml) holds all optical inputs fixed. The
independent control substitutes a private mirror buffer only for the
equality test. The branch inputs remain identical. Both routes check
the same input roles and publish LLOWFS and the active SCC phase.
This uses the alternate 10 ms single-sample configuration in
`simulation/configuration-proper.yaml`. Timing precedes trace capture.

| Route | CUDA kernels | Median ms | p95 ms | FFT kernels | Pixel integrations |
| --- | ---: | ---: | ---: | ---: | ---: |
| Shared prefix | 203 | 4.095 | 4.106 | 60 | 3 |
| Independent | 152 | 3.883 | 3.895 | 78 | 2 |

Each of eight alternating pairs used 64 warm-up and 32 measured
submissions per route. The independent route was faster in every pair.
Both used one CUDA graph per sample and zero warmed host and device
allocation bytes. Maximum relative L₂ image and fractional flux differences
between routes were 3.12 × 10⁻⁷ and 1.65 × 10⁻⁸ respectively. The 19 CPU
checks across both chopping phases stayed within 2.79 × 10⁻⁶ for images
and 2.70 × 10⁻⁶ for flux.

Sharing saves FFTs. The shared route also computes the inactive SCC
product and runs 37 phase fills, 37 phase applications and 14 field
scales. The independent route uses prepared propagation joins on the
two active paths. The experiment changes both the amount of work and
the propagation implementation, so it cannot assign the 0.212 ms
difference to either factor alone. Keep the shared product contract.
Skipping inactive outputs would require callers to declare which
products they consume.

The [default clocked replay](exposures.toml) uses
`simulation/configuration.yaml`. It takes ten distinct 1 ms pupil
samples per 10 ms exposure. Two successive exposures checked the LLOWFS
camera and both SCC phases against the CPU coordinator. Maximum image
error was 2.96 × 10⁻⁶ and flux error was 2.66 × 10⁻⁶. After eight
warm-up exposures, 64 measured exposures took 41.199 ms median and
41.249 ms p95, with zero host and device allocation bytes. Timing
includes staging the ten host pupils and counting the emitted frames.
It excludes source generation. Repeating the same ten-sample sequence
controls the workload. Replacing it with a single held sample would
change the modeled exposure.

## Pacing and configuration

These are service times for isolated simulations on CUDA. Transport,
controller work, readout by an application and scheduling would consume
more of each wall-clock budget. They have no bearing on the physical
sampling interval used in the simulation equations.

| Plant | Modeled interval | Median CUDA work | Scheduling implication |
| --- | ---: | ---: | --- |
| Classic | 2 ms | 0.377 ms | The configured plant fits inside 2 ms. Keep the existing detector sampling. |
| Copper | 2 ms | 4.957 ms default, 2.583 ms fast | Neither fits at 500 Hz. The 80 Hz scenario allows 12.5 ms. |
| GPI2 | 0.5 ms | 3.847 ms | The configured 10 Hz wall pace allows 100 ms. Real-time 2 kHz exceeds the measured capacity. |
| CAL2 | 0.5 ms per input sample | 94.49 ms LLOWFS, 62.56–62.57 ms SCC | External inputs drive these branches. Throttle the source when evaluating the full prescription. |
| SPIDERS | 1 ms per source step | 41.199 ms per ten steps | Real-time exposures require 10 ms. The configured wall pace is 10 Hz per source step. |

The Classic repeat passed 240 checks and used one launch with 24 kernels
for its configured cell-overlap detector. In the separate Fourier replays
the 240- and 480-sample AOS medians were 1.511 and 5.772 ms. MathDx
took 1.510 and 5.744 ms, and cuTile took 1.553 and 6.062 ms. All seven
graphs recorded zero warmed host and device bytes. Keep the current
implementation given the small, inconsistent gains across runs.

CAL2 rows are individual camera measurements. The default SPIDERS, Copper
and GPI2 simulation configurations declare CPU as the backend. The CUDA
runs explicitly selected the GPU. Preserve model periods and sample
counts when changing wall-clock pacing.

## Reproduction and limits

The AOS worktree was `AdaptiveOpticsSim.jl` on `main` at
`d762a58a4f74638501d2be9ade0ebf8a3ecc70ec`, with local pilot removal,
interface and replay changes already present. The sibling checkout
`adaptive-optics-simulations` was on `main` at
`5492cc113422921fdd9250a29c7d8c111b3c7aa0`. Its untracked CAL2 documents
and Copper RTC project and notes were left alone. Copper calibration
used a clean export of that commit. Graph benchmarks used local AOS
with registered PipeWireAORTC 0.9.0, Proper 0.4.6 and CUDA.jl 6.6.0.
The host used an RTX 3080 10 GiB, driver 620.70.06, CUDA runtime 13.5
and Nsight Systems 2026.3.2. Julia 1.13.5, BLAS and host FFTs each used
one thread. The project excludes Julia 1.10.14 LTS.

Run from the AOS root. Each Julia process runs separately. The GPI2
profile in the first table predates activation of 480² preparation.
The relay benchmark retains an ordinary control on the current code.

```bash
root=../adaptive-optics-simulations
env=benchmarks/cuda/instruments
jl=(julia --startup-file=no -t1 --project="$env")
"${jl[@]}" -e 'using Pkg; Pkg.instantiate()'
"${jl[@]}" "$env/pyramid.jl" "$root"
"${jl[@]}" "$env/camera_grids.jl" "$root"
"${jl[@]}" "$env/relay.jl" "$root"
"${jl[@]}" "$env/replay.jl" "$root" revolt-classic
"${jl[@]}" "$env/exposures.jl" cuda "$root"
"${jl[@]}" test/cuda_proper_optical_train.jl

trace=$(mktemp -d)
profile=(nsys profile --trace=cuda,nvtx --sample=none --cpuctxsw=none
    --capture-range=cudaProfilerApi --cuda-graph-trace=node
    --cuda-trace-all-apis=true --export=sqlite)
"${profile[@]}" --capture-range-end=repeat --output="$trace/plants" \
    "${jl[@]}" "$env/profile.jl" "$root"
"${profile[@]}" --capture-range-end=stop --output="$trace/paired" \
    "${jl[@]}" "$env/branches.jl" cuda "$root" trace
python3 benchmarks/check_cuda_capture.py --timings "$trace"/*.sqlite
```

The 30 trace ranges include the six SPIDERS submissions. All 5,320
kernels were attributable to a single graph launch in their own range.
The timing report accepts individual profiles. The default capture gate
still requires the full suite including the separate GPI2 optical parity
case. Traced device durations exclude inter-kernel gaps and can overlap.

The CAL2 sweep used 32 timed steps per case and measured zero host and
device bytes. Each isolated Pyramid sweep used 64 steps per case and
measured zero device bytes. The process-wide counter recorded 288 host
bytes in one 24-angle GPI2 block and one 32-angle Copper block on the
repeat. Separate [allocation profiles](allocations.txt) of 4,096
consecutive steps at each of those two settings reproduced one
288-byte counter increment per run and zero device bytes. Julia's
profiler recorded a 272-byte allocation when `preserve_handle`
rehashed its table in CUDA.jl's `drain_retired_periodically` timer.
The allocation stack runs on the timer task. The earlier short sweeps
recorded only totals, so their exact stacks are unknown. Leave periodic
cleanup and GC enabled.

To reproduce the profiles, use `pyramid_graph` at each sensor's configured
resolution and angle count. Run `probe_sensor`, reset and repeat the
probe. Warm `record_steps!` on 8- and 64-entry views of a preallocated
4,096-entry vector. With the same view type, profile one whole block
using `Profile.Allocs.@profile sample_rate=1.0`. The retained stacks
select the 272- and 288-byte events. The full plant measurements are
separate.

The CPU and CUDA optical train suite passed 917 checks, including 59
for the 480² relay across focus. The configured plant traces passed
42 checks. Copper's two application suites passed 44 calibration,
detector and illumination checks.

For Copper, make an isolated export of `revolt-copper` and select
`plant.mode: fast` in its scenario. Instantiate the instrument project
with its CUDA weak dependency enabled in a separate environment. Set
`OPENBLAS_NUM_THREADS=1`. Use the simulator profile and example host with
the sibling's `tools/build.jl`. Use its documented Copper command and
feedback map directory and historical controller. Keep the original
`generated/pyramid-calibration` intact in the built application. With
`app`, `maps`, `historical`, `capture`, `selected` and `copper_env` set to
the corresponding absolute paths, run the following from the AOS root.

```bash
copper=(julia --startup-file=no -t1 --project="$copper_env")
"${copper[@]}" "$root/tools/capture-pyramid-calibration.jl" \
    "$app/calibration/pyramid-replay.yaml" "$maps" "$capture" cuda --application "$app"
"${copper[@]}" "$root/tools/calibrate.jl" "$app" "$selected" --backend cuda \
    --rtc-calibration "$maps" --historical-controller "$historical" --capture "$capture/capture.json"
"${copper[@]}" "$env/compare_calibration.jl" "$root" "$app" "$maps" "$capture" "$selected"
"${copper[@]}" "$env/correction.jl" "$root" "$app" "$maps" "$selected" "$historical"
"${copper[@]}" "$root/test/pyramid_calibration_replay.jl" "$app"
"${copper[@]}" "$root/test/copper_simulation_graphs.jl" "$app"
```
