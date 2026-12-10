# GPI 2 Proper propagation control

The GPI 2 simulator configuration selects `optical-reference`, which uses the
1.55 µm Proper relay from the woofer pupil (surface 48) to the pre-apodizer pupil
(surface 77) and a separate analytic pyramid wavefront sensor (PWFS). The graph
named `production` uses the analytic sensor and contains zero Proper nodes.
The opt-in `pwfs-dm-planes` graph uses one 750 nm Proper relay from surface 48
to surface 64. Its complex field feeds the analytic PWFS through the authored
ideal pupil relay. `dm-plane-reference` opts into a different OPD placement for
the science diagnostic and still contains one Proper node. The instrument
compiler inventory covers every graph selected by the main definition. The
separate `pwfs-dm-planes-calibration` source uses the same single guide relay.
Each graph has at most one Proper train. Coordinated propagation requires
multiple eligible optical branches in the same prepared owner. The two branches
named in the Zemax recipe are distinct component preparation inputs with their
own wavelength and OPD bindings.

The optional GPI 2 → CAL2 application passes its pupil OPD and amplitude to
a separate CAL2 external-pupil consumer. The configured CAL2
`camera-cred2-f32` model uses a 3072² grid for both SCC chopping states and a
4096² grid for LLOWFS. The current coordinator checks the entrance grid across
the entire group, so that selection keeps independent propagation.

The GPU A/B comparisons use the complete authored `pwfs-dm-planes` and
`optical-reference` graphs with the default 240-sample pupil and 480-sample
relay grids. A invokes the ordinary Proper train and B runs the existing
prepared train builder for that one relay where it is admitted within the
128 MiB cache budget. The benchmark process overrides only automatic admission,
which currently targets qualified 1024-sample CUDA arrays. The configured
`optical-reference` science relay publishes pupil-plane intensity. The authored
relay ends before the coronagraph masks and IFS lenslets, and its optics are
a provisional centered prescription.

Parity uses flat, positive and negative mirror commands in sequence, a common
CPU atmospheric phase screen staged after reset, and zero wind. CPU and GPU
random-number streams require this explicit screen copy. The runner checks the
rendered atmosphere OPD, published `relay_field`, `pwfs_pupil_field` and
`photon_rate`, and the separate `science_relay_intensity` control. It compares
the configured science relay's final raw complex field from the Proper workspace
during the same offline check. Complex fields use the original phase convention.
The runner measures relative L2 and peak errors and compares summed photon rate,
summed intensity, or field energy `Σ|E|²` as appropriate. It also checks the exact pupil crop and
transpose, and each detector output's UInt16 shape, 14-bit range and zero
padding. Detector draws are backend-specific. The maximum allowable relative
L2 and peak errors are 5 × 10⁻⁴ against CPU and 1 × 10⁻⁴ against ordinary on the
same backend. The relative flux limits are 5 × 10⁻⁵ and 2 × 10⁻⁵ respectively.

Timing uses fresh graphs with the authored 10 m/s wind and default model-time
progression. `step_graph!` submits one full frame and waits for its completion.
GPU timings use the captured graph with a capture count check. Command staging,
image readback and HIL transport are outside the timing boundary. Each graph
warms independently, measures one frame at a time with a fixed nonzero command,
then samples Julia GC allocation and backend GPU array allocation counters
in a separate loop. The A/B order reverses in the second block, with one graph
resident at a time. The benchmark measures synchronous frame service time.

## CPU reference

The authored PWFS integration test passed all 36 checks. At the default grids,
ordinary and prepared `pwfs-dm-planes` produced bitwise-equal `relay_field`,
`pwfs_pupil_field` and `photon_rate` across all three sampled command states.
For the configured `optical-reference`, the matched CPU replay produced
bitwise-equal raw science relay fields, published science relay intensities,
and analytic PWFS images. A separate configured CPU run had an analytic PWFS
relative L2 error of 7.31 × 10⁻⁸ and a summed photon-rate error of 1.67 × 10⁻⁸.
Both models used the existing prepared train builder for these checks.

## GPU frame measurements

Each timing block used 64 warmup frames, 64 timed frames, and 16 allocation
samples per mode. Every latency cell lists ordinary / prepared in milliseconds.
The full `pwfs-dm-planes` graph captured 13 nodes, and `optical-reference`
captured 12 nodes, for both modes on both GPUs.

| GPU | Graph | Order | p50 | p90 | Maximum | Prepared p50 change |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| RTX 3080 | `pwfs-dm-planes` | A then B | 4.118 / 3.904 | 4.132 / 3.912 | 4.159 / 3.921 | −5.19% |
| RTX 3080 | `pwfs-dm-planes` | B then A | 4.101 / 3.893 | 4.117 / 3.905 | 4.124 / 3.914 | −5.08% |
| RTX 3080 | `optical-reference` | A then B | 4.169 / 3.862 | 4.190 / 3.874 | 4.215 / 3.885 | −7.37% |
| RTX 3080 | `optical-reference` | B then A | 4.166 / 3.849 | 4.184 / 3.860 | 4.207 / 3.871 | −7.59% |
| Radeon 680M | `pwfs-dm-planes` | A then B | 69.054 / 69.323 | 69.870 / 70.039 | 72.131 / 71.702 | +0.39% |
| Radeon 680M | `pwfs-dm-planes` | B then A | 69.125 / 69.132 | 70.017 / 70.142 | 71.370 / 86.821 | +0.01% |
| Radeon 680M | `optical-reference` | A then B | 70.734 / 70.023 | 71.628 / 71.485 | 72.420 / 72.304 | −1.01% |
| Radeon 680M | `optical-reference` | B then A | 70.069 / 70.016 | 70.766 / 70.703 | 71.235 / 71.708 | −0.08% |

The RTX 3080 medians improved in both orders. The Radeon 680M medians were close
between modes and the maximum was higher with prepared propagation in the
reversed-order block of both graphs. The largest sample was 86.821 ms in the
prepared sampled-DM run. All 256 GPU array allocation samples were zero bytes
and zero allocations. Julia GC counters reported the same result in 255
samples. The remaining sample was 112 bytes and seven allocations in the
second ordinary Radeon 680M `pwfs-dm-planes` block. Two empty `time_ns()` reads
had a median interval of 20 ns on the pinned CPU.

## GPU optical parity

Each row is a maximum over the three command states. CPU comparisons include
both GPU modes against the ordinary CPU reference. Image maxima include photon
rate and, for `optical-reference`, published science intensity. Flux covers
both complex-field energy and summed images. All GPU runs matched the staged
CPU atmosphere OPD. Radeon 680M ordinary and prepared parity arrays matched
byte for byte.

| GPU | Graph | Comparison | Field relative L2 | Image relative L2 | Relative peak | Relative flux |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| RTX 3080 | `pwfs-dm-planes` | Prepared vs ordinary | 7.29e−7 | 1.86e−7 | 9.99e−7 | 1.32e−8 |
| RTX 3080 | `pwfs-dm-planes` | GPU vs CPU | 1.64e−6 | 1.26e−6 | 2.87e−6 | 1.10e−6 |
| RTX 3080 | `optical-reference` | Prepared vs ordinary | 8.20e−7 | 7.94e−7 | 1.40e−6 | 5.40e−8 |
| RTX 3080 | `optical-reference` | GPU vs CPU | 2.74e−6 | 2.99e−6 | 5.20e−6 | 1.64e−6 |
| Radeon 680M | `pwfs-dm-planes` | Prepared vs ordinary | 0 | 0 | 0 | 0 |
| Radeon 680M | `pwfs-dm-planes` | GPU vs CPU | 1.08e−6 | 9.11e−7 | 1.73e−6 | 8.70e−7 |
| Radeon 680M | `optical-reference` | Prepared vs ordinary | 0 | 0 | 0 | 0 |
| Radeon 680M | `optical-reference` | GPU vs CPU | 2.28e−6 | 2.29e−6 | 4.23e−6 | 1.18e−6 |

## Reproduction

The runner uses Julia 1.13.4 with one Julia and BLAS thread and CPU affinity 12
for timing. It used CUDA 6.6.0 with NVIDIA driver 620.70.06, and AMDGPU 2.9.2
with ROCm 7.2.1 and `HSA_OVERRIDE_GFX_VERSION=10.3.0`. AOS was at `b226f46a`
and the instrument source was at `321af0da`. Proper reported 0.4.4 on both
targets, with local revision `7511642` for CUDA. The archived package locks
record the complete dependency versions. [Replay driver](replay.jl)

To generate all ordinary CPU references from the instrument definition in one run, use the CPU benchmark project, put the instrument compiler on `JULIA_LOAD_PATH`, and supply an empty output directory. The two trailing counts are the timed and warmup frames for the CPU control. The three optical parity samples run independently of these counts.

```sh
locks=$(realpath ../archives/aos-spiders-waits-20261209)
mkdir gpi2-cpu-reference
JULIA_LOAD_PATH="@:$locks/instrument-env:@stdlib" OPENBLAS_NUM_THREADS=1 \
  taskset -c 12 julia --startup-file=no --threads=1 --project="$locks/candidate-cpu-env" \
  benchmarks/results/platform/2026-12-09-full-prefix/gpi2/replay.jl \
  cpu ../adaptive-optics-simulations gpi2-cpu-reference - 1 1
```

In a fresh run of this command, all ordinary and prepared arrays matched each other exactly. Compared with the original CPU reference, the nine complex fields and three science intensity images were byte-identical. The six regenerated pyramid photon-rate images differed by at most 5.99 × 10⁻⁸ relative L2 and 1.16 × 10⁻⁹ in total photon rate.

From the repository root, the archived launcher reproduces both GPU runs
against the full-size CPU reference. New run names keep the original results.

```sh
archive=../archives/aos-full-prefix-20261209/gpi2
bash "$archive/run.sh" cuda cuda-repeat cpu-reference 64 64
bash "$archive/run.sh" amdgpu amdgpu-repeat cpu-reference 64 64
python3 "$archive/summarize.py" "$archive/cuda/run.toml" "$archive/amdgpu/run.toml"
```

The archive contains raw elapsed times, allocation samples, absolute flux,
parity arrays and per-array SHA-256 checksums, plus the compiled graph
inventory, exact commands, package lock checksums and source working-tree
state. `cpu-reference` contains the original CPU oracle. `science-field-cpu`
records the supplemental complex field acquisition for `optical-reference`.
