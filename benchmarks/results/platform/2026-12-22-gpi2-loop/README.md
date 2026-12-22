# Pyramid FFT sampling in a calibrated loop

[AOS #449](https://github.com/DarrylGamroth/AdaptiveOpticsSim.jl/issues/449)
extends the [optical comparison](../2026-12-22-gpi2-grids/README.md)
through the GPI2 controller. The grid changes in a disposable simulation
only. Each case keeps the same 240² incident pupil, modulation, 4 × 4
integration and 240² illuminated detector area. The transport image
includes two additional rows. Camera timing, command limits, frame
delay, stage response and controller parameters are unchanged.

**1000² gave the lowest latency on this RTX 3080.** With a matched
calibration the complete simulated loop took 4.508 ms, 7.6% less than
960². The mean residual was 53.80 nm at 1000² and 53.12 nm at 960².
The four trajectories give no consistent accuracy advantage to a larger
grid. Keep the production settings until a calibration identity can
bind the grid and an application-specific error budget is available.

Recalibration improved the static probes on both larger grids. In the
noisy runs the paired change from recalibration ranged from −0.87 to
+2.24 nm at 1000² and −0.76 to +1.09 nm at 1024². Holding the 960²
calibration fixed, the largest per-seed change caused by switching
grids was only 0.032 nm or less. This short-run agreement alone cannot
qualify reuse across grids.

## Calibration

The shared interaction procedure measured all 1,509 modes on each
CUDA grid with ±20 nm probes, 11,104 RTC measurements, pupil-RMS mode
weighting and a 0.05 relative TSVD cutoff. It used the noise-disabled
calibration detector and the actual pixel normalization. The 960²
baseline is a fresh acquisition. The archived GPI2 calibration has a
different prescription identity and was left untouched.

| Grid | Retained rank | Change in D | Matched inverse error | 960² inverse error |
| --- | ---: | ---: | ---: | ---: |
| 960² | 1,444 | 0 | 5.07% | 5.07% |
| 1000² | 1,448 | 11.19% | 4.65% | 7.25% |
| 1024² | 1,447 | 11.41% | 4.59% | 7.17% |

[Matrix diagnostics](response.csv) report ‖D − D₉₆₀‖F / ‖D₉₆₀‖F and
‖D R D − D‖F / ‖D‖F for each acquired response D with matched and reused
reconstructors R. The script checks mode scale, controller graph and recipe
equality. The inverse error measures fit on the calibration columns.
The following tests use independent disturbances.

The CUDA tuning cache selected fused cuFFT callbacks at 960² and
the hybrid cuFFTDx path at 1000² and 1024². The 720² atmospheric
inverse transform kept its native layout. The grid comparison includes
these choices. The earlier optical comparison controlled the layout
separately.

## Feedback tests

[Standard qualification](validation.csv) applies the same CUDA-trained
bundles to the CPU stream and captured CUDA plants. The controller runs
on the CPU in both cases. The shared validator runs 48 steps per static
probe, averages the final eight piston-removed RMS values and requires
each to be below 80% of its injected value. A separate production run
pairs the residual with the incident atmosphere over frames 24–48.
It checks that the mean decreases, commands remain in bounds and a
rejected dark frame holds commands until recovery. The static step
timings include diagnostics and command processing. CPU and CUDA
qualification overlapped on the host. Use the separate longer runs
for latency comparisons.

| Grid | Calibration | Worst CPU static (nm) | Worst CUDA static (nm) | CPU moving (nm) | CUDA moving (nm) |
| --- | --- | ---: | ---: | ---: | ---: |
| 960² | Matched | 0.176 | 0.176 | 58.68 | 58.54 |
| 1000² | Matched | 0.193 | 0.192 | 62.94 | 62.91 |
| 1000² | 960² | 0.261 | 0.261 | 57.47 | 58.56 |
| 1024² | Matched | 0.182 | 0.182 | 60.85 | 59.58 |
| 1024² | 960² | 0.349 | 0.349 | 57.39 | 58.53 |

All ten checks passed, including rejection and recovery. Worst static
denotes the largest trailing RMS among tip/tilt, focus, astigmatism and
a mixed pattern. The incident static RMS range is 19.26–28.37 nm.
The short moving run has 1,328.35 nm mean incident RMS. The injected
static patterns and first atmosphere seed are common to both backends.
CPU and CUDA do not have to produce identical noisy trajectories.

[Longer production runs](feedback.csv) replay four atmosphere seeds,
each with the same detector RNG seed of 2. The first grid supplies the
reuse baseline. A matched case uses the whole bundle for its grid,
including the modal reference. Each combination starts with a fresh
plant and reset controller. Hashes check every incident OPD sample
across the cases for each seed. The controller sees only detector
frames and delayed constraint feedback. Model time advances by 0.5 ms
per adopted command. The controller gain remains −0.3.
Each row gives the unweighted mean and range of the four trailing
mean residuals and the mean of the four residual ratios. Times are
medians of the per-seed frame medians in milliseconds.

| Grid | Calibration | RMS (nm) | Range (nm) | Residual ratio | Plant | Controller | Total |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 960² | Matched | 53.12 | 51.92–54.70 | 5.29% | 2.498 | 2.364 | 4.879 |
| 1000² | Matched | 53.80 | 52.19–55.76 | 5.33% | 2.129 | 2.360 | 4.508 |
| 1000² | 960² | 53.13 | 51.93–54.72 | 5.29% | 2.130 | 2.363 | 4.512 |
| 1024² | Matched | 53.19 | 51.61–55.82 | 5.28% | 2.203 | 2.365 | 4.589 |
| 1024² | 960² | 53.13 | 51.95–54.73 | 5.29% | 2.204 | 2.358 | 4.579 |

For each 512-frame trajectory, the table uses frames 257–512. The ratio
is the mean piston-removed pupil RMS divided by the paired mean
incident RMS. Feedback entries count nonzero mirror constraint feedback
over all 512 frames. Each entry counts a channel on a frame, so this
is distinct from the number of frames with active constraints.
The seeds sample a single atmosphere model. A finite test cannot
establish long-term stability, hardware accuracy or performance on
other instruments.

## Timing and optimization

The tuned 1000² optical plant took 14.8% less time than 960². The
controller still took about 2.36 ms per frame. The next target is the
generic dense reconstruction operation. The Float32 matrix contains
16,755,936 coefficients (about 64 MiB) for one matrix-vector product per
frame. Measure data movement and the complete handoff when comparing
a host implementation with a device-resident controller. Reconstruction
accounted for 1.683 ms, 75% of the sum of node medians in the separate
CPU 15 profile. Tweeter feedback and projection followed at 0.325 and
0.136 ms. An earlier profile concurrent with other qualification work
measured 2.341 ms for reconstruction. The retained node table uses the
repeat after the other runs finished. Even the
fastest loop here exceeds the 0.5 ms model period.

The plant time ends at the completed host image, including the captured
CUDA graph and camera transfer. Controller time includes copying the
camera input and processing the complete host graph. Total time also
includes staging commands and constraint feedback through adoption.
Diagnostic OPD copies, hashing, preparation, tuning and live transport
are outside the timer. The replay is unpaced. A second diagnostic times
[controller nodes](nodes.csv) over 100 repetitions of the calibrated
flat image with one BLAS thread, checking the first output against
ordinary controller processing. Its node medians describe a separate
workload and should not be added to the frame times.

## Reproduction

The run used AOS 061ef03b with the same numerical source snapshot as
#448 (98e0641e), adaptive-optics-simulations e849bfd, Proper.jl 68169ce
and AdaptiveOpticsCalibration 8ab9395 in sibling directories. The host
was a Ryzen 9 9950X3D and RTX 3080 with driver 620.70.10, Julia 1.13.5,
CUDA.jl 6.6.0, MathDx 0.1.2, PipeWireAORTC 0.10.0,
AdaptiveOpticsSimPipeWireHIL 0.6.2 and FilterGraphs 0.12.1.
Use a fresh private directory on a machine with the required registries.
Run from the AOS root with at least 2 GiB free for application and
bundle files, plus Julia caches.

```bash
export JULIA_NUM_THREADS=1 JULIA_KA_CPU_THREADS=1 OPENBLAS_NUM_THREADS=1
work=$(mktemp -d)
mkdir "$work/run"
sim=$(realpath ../adaptive-optics-simulations)
dir=benchmarks/results/platform/2026-12-22-gpi2-loop
taskset -c 8-15 julia --startup-file=no "$dir/../2026-12-22-gpi2-grids/setup.jl" \
    "$work/run" "$sim" "$sim/gpi2/Project.toml"
j=(julia --startup-file=no --project="$work/run/env")
export PIPEWIREAO_PREFIX=$(taskset -c 8-15 "${j[@]}" -e 'using PipeWireAO_jll; print(PipeWireAO_jll.artifact_dir)')
taskset -c 8-15 "${j[@]}" "$sim/tools/build.jl" "$sim/gpi2" "$work/app" \
    "$sim/gpi2/profiles/simulator/profile.yaml" --host "$sim/gpi2/profiles/simulator/host.cuda.example.yaml"
taskset -c 8-15 "${j[@]}" "$dir/geometry.jl"
out="$work/results"
args=("$sim" "$work/app" "$out")
grids=(960 1000 1024)
taskset -c 8-15 "${j[@]}" "$dir/acquire.jl" "${args[@]}" cuda "${grids[@]}"
taskset -c 13 "${j[@]}" "$dir/matrices.jl" "$out" "${grids[@]}" > "$out/response.csv"
for device in cpu cuda; do
    taskset -c 8-15 "${j[@]}" "$dir/qualify.jl" "${args[@]}" "$device" "${grids[@]}"
done
taskset -c 15 "${j[@]}" "$dir/controller.jl" "${args[@]}" cpu "${grids[@]}"
taskset -c 8-15 "${j[@]}" "$dir/summarize.jl" "$out" > "$out/validation.csv"
```

Only the export uses a host profile. The run uses no live PipeWire daemon,
isolated realtime workers or physical instrument. The parser prefix in the two upstream modal
tools is redirected to the selected installation in a temporary copy.
The grid override is local to preparation. The original detector width
comes from the sensor geometry. A 48² test pupil checks the cropped
result against an independently enlarged detector on CPU and CUDA.

The same harness accepts another project file, built application and
list of grid sides for compatible Pyramid recipes. It requires the shared
interaction controller, calibrated pupil support, atmosphere and residual
OPD ports. All affected sensors must fit symmetrically inside the
requested grid. This experimental override is outside the prescription
identity. Keep the bundles separate by side and never deploy them.
