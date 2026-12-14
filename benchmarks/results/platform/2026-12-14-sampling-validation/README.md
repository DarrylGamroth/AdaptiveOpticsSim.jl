# SPIDERS sampling and CAL2 Fourier propagation

These are offline tests of optical and detector graphs on a GeForce RTX 3080
(10 GiB, driver 620.70.06). The timing boundaries exclude live RTC transport,
operator interfaces and scheduling. The two instruments use separate optical
prescriptions. All changes to instrument definitions and calibrations belong to
the simulations checkout.

## SPIDERS broadband main beam

The new profile keeps the frozen fitted screens, band, nominal reflected
LLOWFS, detector window and angular selection. It omits ghost paths. The
[preceding fixed-input study](../2026-12-14-camera-propagation/README.md)
measured 3.007 and 2.876 ms for the two individual main-beam SCC camera
graphs, versus 10.222 and 9.468 ms with ghosts. The maximum change in
selected F − U for those probes was 0.765%. The following checks vary
sampling **within** the main-beam model.

### Spatial and spectral sensitivity

The 221² window contains the on-axis sample at index 111 on each axis.
Zero-based crop offsets of 146 and 402 place that pixel at the center of
the respective 512² and 1024² grids. The fitted calibration uses 7.86
pixels per λ/D and maps one fitted sample to one 15 µm detector pixel.
The raw optical output pitch is 12.4963 µm. This mapping is an empirical
plate scale. It does not establish absolute registration on the sensor.
The nominal PROPER camera has a separate plate scale. The 1.5% band is
centered at 1.55367274 µm. Reciprocal wavelengths match the midpoints of
equal wavenumber bins between the two band edges at 10⁻¹² relative tolerance.

The entrance OPD is zero. The measured mirror model takes native inputs
u = 0, +0.01 and −0.015 at actuator 100, with −2u at actuator 200. For
each phase we compare the output I and the finite difference
[I(+0.01) − I(−0.015)] / 0.025. The selected signal is the difference
D = (F − U) on the same 12,703 pixels, with F and U evaluated using identical
inputs. Changes are relative L₂ norms against the 512², three-anchor,
eight-channel result on CPU. Image columns take the largest of the three
probes. The flux column takes the largest absolute fractional change over
both complete images and all probes.

| Refinement | F image | U image | Selected D | D response | Flux |
| --- | ---: | ---: | ---: | ---: | ---: |
| 8 → 16 channels | 0.0131% | 0.00982% | 0.0411% | 0.0324% | 0.00158% |
| 3 → 5 anchors | 0.0634% | 0.0587% | 0.123% | 0.0958% | 0.0239% |
| 512² → 1024² export | 7.81% | 7.52% | 18.22% | 7.93% | 2.02% |

The [measurements and model hashes](sampling.csv) include 24 pairs of
Float32 CPU and captured CUDA images. Maximum relative disagreement was
6.63 × 10⁻⁶ in image norm and 4.81 × 10⁻⁶ in flux. All 151 checks passed.
The public 102² pupil and 128² DM inputs are fixed. The finer export changes
its native entrance from 72 to 143 samples and its DM from 128 to 256.
Both native pitches halve. This is a sensitivity test of the exported
model as a whole. Neither grid establishes spatial convergence. Retain
the calibrated sampling for replay. Before inferring a contrast floor,
check convergence of the fitted masks and wavefront resampling separately
from propagation and validate the calibration on independent inputs.

### Calibration

The dedicated simulation selection is `fitted-no-ghosts-controller`.
Its optical calibration used the registered packages and CUDA device 0.
All eight modes survived the truncated SVD with condition number 2.363.
The derivative error was 5.74 × 10⁻⁵ and the recovery error was
4.66 × 10⁻⁷. Three held-out reconstruction errors were 0.0389%, 0.1565%
and 0.0138%, below the declared 5% limit. The largest residual-to-input
pupil RMS ratio was 0.00151. The source fast loop was held. These results
test the reconstructor inside its own optical model. Application acceptance
remains false. There is no hardware or closed-loop qualification.

The controller build selected calibration
`sha256:575d2d554fa3bfed5b46188e6e0f6b785d04f524ea6b0c3ab6e8a6311e625afa`.
The main-beam and ghost-inclusive selections use separate programs,
receipts, parameter files and reconstruction matrices.

### Held-pupil replay

With the new controller's simulated optical selection, the offline external
pupil test stages a fixed measured DM input and one facility residual per
10 ms exposure. It checks the nominal LLOWFS image and alternating
fringed and unfringed SCC images against CPU. Reset returned the same
images exactly. Maximum relative image and flux errors were 5.28 × 10⁻⁶
and 2.72 × 10⁻⁶. After eight warm-ups following reset, 64 measured
two-camera submissions took **4.879 ms median and 5.173 ms p95**.
Fringed and unfringed medians were 4.923 and 4.792 ms. Both allocation
counters remained zero. [Raw durations](exposures.toml) include optical
propagation, both detector responses and completion. They exclude source
generation, host image readback, control, transport and scheduling.
This does not establish a 100 Hz closed loop.

### Exposure sampling

Use 32 consecutive 10 ms exposures, the declared illustrative facility
residual (seed 1, wind 10 m/s), zero applied DM and alternating phases
starting fringed. Replay each source state through the captured main-beam
optical graph. Accumulate selected intensities in Float64. Exposure
duration and a common detector gain cancel in the relative norms.
Detector quantization, noise and feedback are outside this comparison.
Use all 31 rolling pairs, maintaining the sign F − U. The dynamic column
subtracts each pixel's temporal mean separately in each series. It
measures the fluctuating part of the signal and is especially sensitive
to motion when the static background dominates.

The source pitch is 7.92 m / 102 = 7.76 cm. At the prescribed wind speed
the screen moves 10 cm per 10 ms exposure. The atmosphere advances before
rendering. Sample the common trajectory at the end of each subinterval,
so N = 2 selects 5 and 10 ms. Compare with a separately prepared 10 ms
source and with the earlier convention of taking only the 1 ms state.

With a 1 ms master trajectory, the 10 ms clock's relative OPD disagreement
was 3.70 × 10⁻⁵ at the **last** pupil and 1.21 at the first. Holding the
10 ms pupil changed the rolling signal by 20.45% relative to ten equally
weighted states. Repeating on a 0.25 ms master trajectory gives the
following relative Frobenius differences against 40 end samples. Each
row except the actual clock uses a subset of that same trajectory.

| States per exposure | Selected intensities | Rolling F − U | Dynamic F − U |
| --- | ---: | ---: | ---: |
| Actual 10 ms clock | 12.63% | 21.68% | 90.78% |
| 1 | 12.62% | 21.68% | 90.76% |
| 2 | 5.53% | 9.40% | 39.51% |
| 5 | 1.97% | 3.33% | 14.02% |
| 10 | 0.83% | 1.40% | 5.91% |
| 20 | 0.28% | 0.47% | 2.00% |

### Moving the samples within an exposure

A separate 0.125 ms master trajectory supplies both rules at exactly the
same computational cost in optical evaluations. Compare both against
40 midpoints using the same screen states and exposure boundaries.
With N subintervals of length Δt = 10 ms / N, the end rule uses jΔt
and the midpoint rule uses (j − ½)Δt, for j = 1, …, N.

| Samples | End, rolling F − U | Midpoint, rolling F − U | End, dynamic F − U | Midpoint, dynamic F − U |
| --- | ---: | ---: | ---: | ---: |
| 1 | 22.09% | 6.80% | 92.51% | 28.07% |
| 2 | 9.85% | 1.60% | 41.44% | 6.64% |
| 5 | 3.80% | 0.259% | 16.01% | 1.08% |
| 10 | 1.88% | 0.0618% | 7.90% | 0.257% |
| 20 | 0.948% | 0.0142% | 3.99% | 0.0596% |

Five midpoints at 1, 3, 5, 7 and 9 ms are a promising next experiment.
Two midpoints also beat ten end samples on this trajectory. The current
single held pupil is useful for fast replay. Its large effect on the
dynamic component limits its value for controller predictions. The
40-midpoint result is a finer numerical reference with residual sampling
error. This study uses one seed, illustrative wind and fixed commands.
It does not qualify a new clock, closed-loop error or contrast. Before
changing clock semantics, verify physical sample times, command adoption
at exposure boundaries, calibration and capture on the full plant.

The [exposure measurements](exposure-sampling.csv) use the finest end
sample rule as reference for the 10- and 40-step master trajectories
and the 40-midpoint rule for the 80-step trajectory. All comparisons
use time-averaged intensities. [Clock comparisons](source-clock.csv)
give relative OPD norms against the actual held-clock pupil at the
first millisecond and at the exposure boundary. Residual disagreement
at that boundary rises to 7.28 × 10⁻⁴ on the finest time grid. The
quadrature comparisons within each trajectory avoid this cross-clock
difference. All 8,759 assertions passed, including per-state finite
intensities, zero applied DM and graph capture.

## CAL2 at the calibrated sampling

The earlier [sampling study](../2026-12-14-instrument-sampling/README.md)
found that the 4096² LLOWFS and 3072² SCC grids changed tilt response
by 1.54% and 1.13% relative to finer grids. Reducing LLOWFS to 3072²
raised that difference to 13.91%. The 2048² SCC grid has 15.72 µm optical
cells for a 15 µm detector. The frozen detector pitches differ slightly
from values recomputed from the propagation geometry. That study measured
at most 0.0296% image change from updating those bindings. Keep the current
grids and recheck the pitches with the next export and matched calibration.

The [benchmark](../../../cuda/instruments/camera_fft.jl) uses the existing
AOS transposed transforms for plane-to-plane pairs, preserving the
frequency-domain transfer, normalization order, final field orientation
and detector integration. Other transforms use ordinary PROPER. Each
implementation uses one captured graph per branch. A flat pupil and
±400 nm × (u − 0.4v) ramps in pupil-diameter coordinates test fields,
images and total flux against CPU. Both graphs reproduced the initial
output exactly after reset. All 96 checks passed. Maximum error for
the transposed path relative to CPU was 7.71 × 10⁻⁶ in complex field
norm, 1.19 × 10⁻⁵ in image norm and 1.10 × 10⁻⁵ in flux.

| Camera | FFT pairs | Extra spectrum | Kernels, native → trial | Native median / p95 ms | Trial median / p95 ms |
| --- | ---: | ---: | ---: | ---: | ---: |
| LLOWFS | 9 | 128 MiB | 187 → 205 | 88.673 / 88.850 | 88.588 / 88.691 |
| SCC fringed | 13 | 72 MiB | 227 → 253 | 58.799 / 58.933 | 59.960 / 60.034 |
| SCC unfringed | 13 | 72 MiB | 227 → 253 | 58.765 / 58.892 | 59.925 / 60.015 |

After 12 warm-ups and eight allocation counter warm-ups, each path ran
eight blocks of eight completed steps with alternating first position.
All six paths measured zero warmed host and device allocation bytes.
The extra storage column counts the new ComplexF32 plane only. A
one-second CPU diagnostic sampled the fringed process near the end of
that branch. All eight paired block medians favored the native SCC path
(58.755–58.896 vs 59.917–60.021 ms), as did the unfringed comparison
without sampling. The LLOWFS improvement was about 0.10% with 18 extra
kernels. Keep this alternative benchmark-only.

See [timings](fft.csv), [all samples](fft-samples.csv) and
[parity checks](fft-parity.csv).

## Reproduction and scope

Both checkouts were on local `main` in `/home/dgamroth/workspaces/codex`.
AdaptiveOpticsSim.jl started at `d762a58a4f74638501d2be9ade0ebf8a3ecc70ec`
with the earlier instrument benchmarks, optical, CUDA and graph changes,
tests and documentation pending. The simulations checkout started at
`5492cc113422921fdd9250a29c7d8c111b3c7aa0` with two untracked CAL2
documents and the untracked revolt-copper RTC project and README.
Qualification used a temporary copy of the SPIDERS inputs. The original
fitted calibration and large prepared program stayed in place.

Use Julia 1.13.5 with one thread, one BLAS thread and one FFT provider
thread. The project excludes the 1.10 LTS line. The registered environment
used AdaptiveOpticsSim 0.4.3, AdaptiveOpticsCalibration 0.18.1, Proper
0.4.6, PipeWireAORTC 0.9.0, AdaptiveOpticsSimPipeWireHIL 0.6.1, FilterGraphs
0.11.8, FilterGraphAlgorithms 0.13.13 and CUDA 6.6.0. For the benchmark
environment develop the AOS checkout in a copy of that environment.
The calibration and application builds use the registered packages.
The exporter emitted JAX static-array warnings during cold generation.
The four exports loaded successfully on CPU and CUDA. No Python is used
in the runtime graphs.

From AOS, point `sim` to the prepared simulations checkout and `out`
to a fresh directory. Use the frozen upstream data and the local spectre
Python environment. The sampling comparison also needs the original
fitted model's graph templates and angular mask.

```sh
export OPENBLAS_NUM_THREADS=1 JAX_PLATFORMS=cpu PYTHONDONTWRITEBYTECODE=1
python="$(realpath ../spectre/.venv/bin/python)"
export_main_beam() {
    name=$1
    shift
    "$python" tools/export_optical_paths.py \
        --spectre-revision 336ba8db23a14b75e500c95f1472f102b1257b87 \
        --spiders-sim-revision 5b9bdb92703d303aa9dc85e23c3e716162297fac \
        --artifact-manifest-sha256 7518b28527e3923a1f94e56f0e8e395719abae76074ac3cbe97abe0b5273a6b7 \
        --mode sky --no-mtf --no-ghosts --output "$out/$name" "$@"
}
export_main_beam medium --preset medium
export_main_beam channels --preset medium --channels 16
export_main_beam anchors --preset medium --anchors 5
export_main_beam grid --preset full
bench=benchmarks/cuda/instruments
julia --startup-file=no -t1 --project="$active" "$bench/sampling.jl" "$sim" "$out"
julia --startup-file=no -t1 --project="$active" "$bench/camera_fft.jl" "$sim"
```

Use the simulations repository's numerical environment and PipeWireAO
prefix. Supply an application manifest resolved from the SPIDERS project
in a temporary directory. Run preparation and calibration in a fresh
copy of the instrument to preserve any existing selections.

```sh
cd "$sim"
run_tool() { julia --startup-file=no -t1 --project="$registered" "$@"; }
profile=spiders/profiles
model=generated/fitted-no-ghosts
run_tool tools/prepare-spiders-fitted.jl spiders --compiled "$out/medium" --python "$python" --no-ghosts
run_tool tools/build.jl spiders "$out/optical" "$profile/fitted-no-ghosts-optical-calibration/cpu.yaml" \
    --host "$profile/fitted-optical-calibration/host.cpu.example.yaml" --manifest "$manifest"
run_tool tools/calibrate-optical.jl "$out/optical" "$out/optical" "$out/bundle" \
    --recipe "$model/optical.yaml" --configuration "$model/materialize.yaml" --backend cuda --device 0
run_tool tools/materialize-calibration.jl spiders "$out/optical" "$out/bundle" "spiders/$model/materialize.yaml"
run_tool tools/build.jl spiders "$out/controller" "$profile/fitted-no-ghosts-controller/cpu.yaml" \
    --host "$profile/fitted-controller/host.cpu.example.yaml" --manifest "$manifest"
run_tool tools/run.jl "$out/controller" --check
run_tool test/spiders-fitted-no-ghosts.jl
cd "$aos"
julia --startup-file=no -t1 --project="$active" "$bench/exposures.jl" cuda "$sim" "$model/simulation.yaml"
julia --startup-file=no -t1 --project="$active" "$bench/exposure_sampling.jl" "$sim"
```

The offline controller configuration check and all 22 profile assertions
passed after materialization. Repeating the main-beam preparation in
a fresh copy reproduced the program and authoring derivatives byte for
byte. Under the same environment the original and refactored generators
also produced identical files for the existing ghost-inclusive exposure
profile. The older checked-in definition spells 1.0e+6 as 1.0e6, so a
fresh serialization changes its file hash. Its checked-in bytes and
receipt were preserved.

Repository formatting passed with a temporary environment resolved
offline from `tools/Project.toml` (JSON 1.13.4). The ignored local tools
manifest referenced unavailable JSON 1.12.2. No local manifests were
added or updated in either checkout.
