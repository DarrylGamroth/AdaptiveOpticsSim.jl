# RTC application warmup on the Radeon 680M

This benchmark stages one Julia package per installed simulation using
[the RTC installer adapter](install.jl). It leaves the RTC, AOS and the
simulation definitions unchanged. The package has the same source for
every graph. Its inputs are a definition path and a graph selection.

Time to first synchronized frame fell in both orders. Means across two
fresh processes per case were as follows.

| Graph | Baseline | Cached | Saved | Build and load | Qualify and exit | Full cost recovered |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| SPIDERS fitted without ghosts | 34.26 s | 25.69 s | 25.0% | 31.10 s | 26.71 s | 7 launches |
| GPI2 optical reference | 49.29 s | 33.77 s | 31.5% | 31.76 s | 27.18 s | 4 launches |

The SPIDERS baseline varied from 31.05 to 37.47 s. At the smaller
paired saving, recovering the full installation would take 11 launches.
The two GPI2 pairs imply four and five launches. The private depots occupied
11.94 and 15.06 MB respectively. This favors installations launched
repeatedly with the same configuration.

Configuration fell from 4.88 to 0.42 s on SPIDERS and 12.17 to 1.14 s
on GPI2. The remaining first graph builds took 18.72 and 25.58 s,
including 16.12 and 21.70 s of Julia compilation. Second builds in the
same process reported zero compilation. The [qualification experiment](#concrete-preparation-and-capture-signatures)
below measures the additional benefit of caching concrete graph methods.

## What the cache contains

The registered RTC's GraphStartup installer expects a controller owner.
The benchmark supplies a simulation owner with that argument interface
and mirrors its launch-time depot ordering for the simulation entry point.
Each fresh installation has its own package directory and private depot.
It reuses dependency caches from the normal Julia depots.

[ExportedGraphWarmup](ExportedGraphWarmup.jl) loads the application
extensions in the driver's order. Its PrecompileTools workload resolves
configuration, reads the required bindings on the host, constructs the
definition, admits the nodes and requests compilation of the captured
AMDGPU preparation entry point. The workload discards the model. The
only `@eval` follows RTC's fixed macro invocation during package building.
The instrument is data throughout. No YAML becomes Julia source.

RTC then runs live qualification on the installed arguments. This creates
a fresh device graph, checks full capture, steps and resets. A new process
always reads the current inputs, validates the graph, allocates its own
device buffers and captures the graph again. Native host code is reusable.
A live device context, GPU pointers and HIP graph handles belong to their
process.

[The launcher](launch.jl) requires a cache hit with the right path and
selection, and restores both Julia search paths before handing off to the
unchanged benchmark. The package tracks the selection file, primary
definition, project and manifest. Reinstall after a change to the deployment,
including external components, preferences or calibration files. Indirect
inputs are not exhaustively tracked by this prototype. For production,
share the definition-building path with RTC and let RTC own the simulation
entry point and installation lifecycle. The benchmark uses internal APIs
on both sides.

## Measurement and validation

[The timing wrapper](measure.py) measures wall time from launching Julia
through the flushed first synchronized frame record. This includes imports,
cache load, device initialization, explicit GC, graph preparation and
capture. It excludes readback and subsequent checks. The baseline and
candidate use the same [graph driver](../2026-12-15-radeon-memory/configuration_graph.jl)
with `--compiled-modules=existing`. In [startup.csv](startup.csv), load
combines the application loader and the driver's import timer. Stage
compilation is Julia's inclusive compilation counter. Host and device
allocation counts are cumulative bytes. Stage timings omit some setup and
do not add up to process startup.

The first pass ran the ordinary package caches first, then the application
caches, with SPIDERS before GPI2. The second pass reversed both orders.
Each run used a new process with existing dependency caches. Two observations
per case give a check on order effects, with limited precision. Each
installation was measured once. [Installation times](installation.csv)
start at the call to RTC's installer in the running Julia parent. The
package's initialization timestamp in the child separates cache build
and load from live qualification and shutdown. These intervals include
child process overhead and exclude starting the parent and staging files.
Sizes include the private AMDGPU scratch files. Break-even rounds up
installation time divided by mean startup savings, charging the full
qualification even when it would already be required.

All eight runs captured every node (2/2 and 12/12). Configuration,
complex field and the requested output arrays matched the saved baseline
exactly. The driver checked five resets, a second build, and another reset
after sustained replay. SPIDERS intensity summed to 3175.6453789719767.
GPI2 relay intensity summed to 44455.54267487496 and photon rate to
102743656.92041887. These are regression checks against the ordinary
AMDGPU run. They do not independently validate the physical model.

After 64 warmups all 64-frame blocks allocated zero device bytes.
SPIDERS used zero host bytes. GPI2 used 128 host bytes in both ordinary
blocks and 128 and 0 in the cached blocks. The launcher also rejected a
wrong selection and an empty private depot.

## Does the optical loop need code generation?

[The host loop probe](opd_loop.jl) exercises the ordinary 40-step runtime
OPD path with four phase screens and nine relays on a 16 × 16 Float32
field. It compares exact complex fields, then reports warmed host bytes
per call and the median of 256 timed calls. These results describe the
loop in isolation. The prepared SPIDERS train iterates prepared segments
and GPI2 uses a scalar relay. Neither instrument benchmark is a timing
of that generated loop.

| Ordered traversal | Host bytes | Median µs |
| --- | ---: | ---: |
| Existing `@generated` | 0 | 117.21 |
| Indexed loop | 74,944 | 136.63 |
| Multi-argument `foreach` | 72,704 | 158.78 |
| `ntuple(Val(length(steps)))` | 74,944 | 159.95 |

Keep the bounded generated loop for this path. It gives Julia a literal
index for each heterogeneous tuple access. Only this implementation
eliminated allocations in this fixture. The probe measures warmed behavior
and cannot establish a compile-time advantage.

[RuntimeGeneratedFunctions.jl](https://github.com/SciML/RuntimeGeneratedFunctions.jl)
provides callable functions from expressions built at runtime. The
configuration code here selects existing methods. Adding runtime expression
construction would introduce another compilation path. No dependency or
change to the graph engine is needed for this experiment.

## Reproduction

Run from `~/workspaces/codex/AdaptiveOpticsSim.jl` on local `main` at
`c90e11da`. A pre-existing untracked FFT benchmark was left alone. The
sibling `adaptive-optics-simulations` checkout was on `main` at
`63de4419` with local edits outside the two generated inputs. SHA-256
of the SPIDERS definition was
`e2df2e9527a9ba25f4681f80cf0c799547cdb8fae6b27cfcce2d4388427363b6`.
GPI2 was `b8f4745aa3e6b4600fbcdf6505d71aeacd2ac8fd111a8a25d38e2a24a64878ff`.

Use a resolved Julia project in `ENV_DIR` with this AOS checkout,
PipeWireAORTC 0.9.1, AdaptiveOpticsSimPipeWireHIL 0.6.1,
AdaptiveOpticsCalibration 0.18.1, Proper 0.4.7, AMDGPU 2.13.1,
KernelAbstractions 0.10.9, FITSIO 0.17.5 and FFTW 1.10.0.
The run used GPUToolbox 3.10.0 and PrecompileTools 1.4.0.
Precompile those dependencies first. Configure `PIPEWIREAO_PREFIX` for
PipeWireAO_jll 4.0.13+0 and local ROCm 7.2.1 on the Ryzen 7 6800H with
the `ROCm_Runtime` local preference. Julia 1.13.5 was used. The project's
Julia 1.13 minimum excludes Julia 1.10.14 LTS. No CUDA packages were loaded.

The following Bash commands run one pair per graph in a new private
directory. Keep the directory for the reverse-order repeat and change
`save` to `check` for the second baseline. Reuse the existing installations.

```bash
set -e
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=2
export JULIA_LOAD_PATH="@:@stdlib" JULIA_PKG_OFFLINE=true JULIA_PKG_PRECOMPILE_AUTO=0
export HSA_OVERRIDE_GFX_VERSION=10.3.0 ROCM_PATH=/opt/rocm
here=benchmarks/results/platform/2026-12-16-application-startup
driver="$here/../2026-12-15-radeon-memory/configuration_graph.jl"
apps=../adaptive-optics-simulations
run=$(mktemp -d)
mkdir "$run/snapshots"
jl=(taskset -c 6,8 julia --startup-file=no --project="$ENV_DIR")
measure=(python3 "$here/measure.py" "${jl[@]}" --compiled-modules=existing)
spiders=("$apps/spiders/generated/fitted-no-ghosts/definition.yaml" llowfs llowfs intensity)
gpi2=("$apps/gpi2/generated/simulation.yaml" optical-reference science_relay science_relay_intensity photon_rate)

"${measure[@]}" "$driver" "$run/snapshots" save "${spiders[@]}"
"${measure[@]}" "$driver" "$run/snapshots" save "${gpi2[@]}"
"${jl[@]}" "$here/install.jl" "$run/a" "${spiders[@]:0:2}"
"${jl[@]}" "$here/install.jl" "$run/b" "${gpi2[@]:0:2}"
"${measure[@]}" "$here/launch.jl" "$run/a/graph-startup/simulation" "$run/snapshots" check "${spiders[@]}"
"${measure[@]}" "$here/launch.jl" "$run/b/graph-startup/simulation" "$run/snapshots" check "${gpi2[@]}"
"${jl[@]}" --compiled-modules=existing "$here/opd_loop.jl"
```

## Concrete preparation and capture signatures

The follow-up compares the committed host workload at `49daf54c` with a
second private cache created at the end of successful RTC qualification.
Both use the same registered dependencies, Julia version, hardware and
input files as above. The resolved manifest had the same SHA-256 in both
sessions. The unrelated FFT work remained untracked.

| Graph | Host cache | Qualified cache | Startup reduction | First-build compilation | First-build host allocations |
| --- | ---: | ---: | ---: | ---: | ---: |
| SPIDERS | 29.94 s | 16.94 s | 43.4% | 18.60 → 6.70 s | 2.18 → 1.06 GB |
| GPI2 | 37.15 s | 26.36 s | 29.0% | 23.21 → 11.82 s | 2.57 → 1.01 GB |

[Startup results](qualified-startup.csv) give the two observations per
graph and mode. The host cache is the first prototype, so these figures
measure the incremental improvement. The first pass ran host caches
followed by qualified caches, SPIDERS first in both cases. The second
pass reversed both orders. Each observation used a fresh Julia process.
Startup includes loading both caches when present. Graph construction
fell from 21.62 to 9.50 s on SPIDERS and 27.15 to 15.87 s on GPI2.
The close agreement between time saved in construction and the decrease
in compilation supports attributing most of the change to compilation.

### How qualification works

The installer stages [QualifiedGraphWarmup](QualifiedGraphWarmup.jl) next
to the host workload. A fresh RTC child inventories Julia specializations
at four dispatch boundaries before and after preparing, capturing, stepping
and resetting the graph. These cover node tuple preparation, individual
node preparation, device graph recording and optical train propagation.
The child adds the keyword call for the actual graph definition and
the capture callback's `foreach` call for the bound owner tuple in graph
order. It uses the same selection-independent logic for both graphs.

The first SPIDERS probe found 16 candidate signatures. Julia rejected
nine partial inference results. The installer now selects dispatch tuples
and allows the two deliberately unspecialized binding tuples of
`_prepare_exact_node`. A rejected precompile request fails installation.

The installer passes the selected Julia types through a private temporary
file to a native package build in the same Julia installation. The file
is deleted on return, including on failure. The second package imports the
first so Julia can validate the dependency. The launcher requires both
cache hits for a qualified installation. The installer uses Julia
specialization metadata and internal extension methods. Keep this as a
version-specific experiment until RTC has a stable way to report the
actual preparation and capture signatures.

### Cost and checks

| Graph | Signatures | Host install | Qualified install | Signature build and load | Private depot |
| --- | ---: | ---: | ---: | ---: | ---: |
| SPIDERS | 7 | 44.96 s | 78.79 s | 23.28 s | 11.94 → 22.94 MB |
| GPI2 | 18 | 69.70 s | 93.03 s | 29.37 s | 15.06 → 30.99 MB |

[Installation results](qualified-installation.csv) include one fresh
install per mode. The signature interval starts after the live reset and
covers collecting the final signatures, transferring them, building and
loading the second cache. The initial inventory is included in live
qualification. Use the earliest `warmup_loaded_ns` timestamp, since the
second package build also initializes its dependency. Ordinary package
build and live qualification times varied between installs. Subtracting
the two full install times therefore gives a different estimate from
timing the extra stage directly.

At the mean startup savings, the observed extra installation cost paid
back in about three launches for each graph. Paired savings ranged from
12.01 to 13.99 s for SPIDERS and from 5.10 to 16.47 s for GPI2.
At the smaller GPI2 saving, the extra install would take five launches
to recover. Estimates are sensitive to host load.

All eight measured runs reproduced the committed host workload's
configuration, complex field, images and photon rate where applicable.
Full capture, repeated reset and rebuild checks passed. First-build
device allocations remained 99,348,152 bytes for SPIDERS and 458,438,336
bytes for GPI2. All four qualified 64-frame blocks allocated zero host
and device bytes. The host workload recorded 128 then 0 host bytes for
each graph and zero device bytes. This does not establish a change in
periodic runtime allocations. The mean of the two replay medians went
from 34.09 to 33.52 ms and 51.65 to 50.49 ms respectively. These small
differences are insufficient evidence of a replay speedup.

The [separate fresh-process traces](qualified-trace.csv) count selected
top-level Julia compilation records. The host workload had four on SPIDERS
and fifteen on GPI2. The qualified caches eliminated all of those records.
These counts include the preparation keyword call, node tuple and individual
node preparation, device capture, the callback traversal and train field
propagation. Some methods compile inside a caller and never appear as a
separate record. The trace does not count HIP launches. Remaining records
include mask resampling on SPIDERS, atmosphere advancement on GPI2 and
AMDGPU kernel linking on both.

The launcher rejected a mismatched selection and missing caches. A missing
second cache initially triggered a Julia world-age warning when the
launcher checked a module loaded from source. The launcher now checks
the cache marker in the latest world. The timing pairs precede this guard
fix. Separate checks with `--depwarn=error` cover both valid graphs and
the three rejection cases.

Use the commands below with the same shell variables and reference
snapshots used for the host comparison. Run the fresh processes in both
orders. For the separate compilation check add `--trace-compile=FILE`
and `--trace-compile-timing` before the launcher in each Julia command,
using a different file per graph and mode.

```bash
"${jl[@]}" "$here/install.jl" "$run/c" "${spiders[@]:0:2}" qualified
"${jl[@]}" "$here/install.jl" "$run/d" "${gpi2[@]:0:2}" qualified
"${measure[@]}" "$here/launch.jl" "$run/c/graph-startup/simulation" "$run/snapshots" check "${spiders[@]}"
"${measure[@]}" "$here/launch.jl" "$run/d/graph-startup/simulation" "$run/snapshots" check "${gpi2[@]}"
```

## Operation-specific precompilation

The expanded workload adds optical train setup, mask resampling, grid
interpolation, pyramid modulation setup, timed atmosphere advancement and
detector acquisition preparation to the qualification inventory. The
workload visits both positional methods and the keyword wrappers used by
the optical train and detector. It asks Julia's `Base.isprecompilable`
which signatures are eligible, including intentionally unspecialized
arguments. This replaces the previous special case for the graph's
binding tuples. The cache builder still fails on a rejected request.

All changes are in the benchmark. AOS, Proper, the registered RTC and
the simulation definitions remain unchanged. The same workload runs for
each graph. Only new specializations seen across live qualification are
considered for these operations. The set can include calls reached by
inference even if Julia never separately compiles them at runtime. The
workload only looks at the listed methods. A new node type can use the
common graph preparation and capture coverage automatically. Its own
dynamically dispatched operations may require additional coverage.

### Radeon results

| Graph | Startup | Faster pairs | Graph compilation | New JIT code | Host allocations |
| --- | ---: | ---: | ---: | ---: | ---: |
| SPIDERS | 16.45 → 16.58 s | 1/4 | 6.37 → 6.33 s | 1.51 → 1.32 MB | 1,058 → 981 MB |
| GPI2 | 23.00 → 19.86 s | 4/4 | 10.07 → 7.73 s | 2.52 → 2.00 MB | 1,014 → 828 MB |

[Fresh Julia processes](operations-startup.csv) ran in four pairs per graph.
Each pair compared the committed qualification cache with the expanded
one. The first pass ran both baselines and then both candidates. The
second reversed both orders. The first two SPIDERS results varied enough
to warrant two more pairs on both graphs. These ran consecutively by
instrument, alternating the order within each pair. All 16 untraced
observations are included. The table uses medians across four launches per
mode. Startup includes all imports, device initialization and the first
synchronized frame. Graph compilation is Julia's inclusive compilation
counter during system preparation. JIT bytes measure the increase in
`Base.jit_total_bytes()` during that stage. Allocations are cumulative
host bytes during that stage.

SPIDERS generated 12.1% fewer JIT bytes and allocated 7.2% less during
construction. Startup varied from 15.66 to 20.22 s at baseline and 15.13
to 17.80 s with expanded coverage. There was no consistent startup gain.

GPI2 generated 20.7% fewer JIT bytes and allocated 18.3% less. Startup
improved in all four pairs. The first two saved 0.47 and 0.55 s. The
last two saved 8.43 and 5.33 s as host load increased and baseline
times rose to 28.46 and 25.81 s. The 13.7% difference between medians
is sensitive to host conditions. It is premature to assume that size of
improvement on an idle machine.

### Installation cost

| Graph | Signatures | Signature build and load | Full installation | Private depot |
| --- | ---: | ---: | ---: | ---: |
| SPIDERS | 7 → 12 | 31.42 → 23.59 s | 93.70 → 70.48 s | 22.94 → 23.61 MB |
| GPI2 | 18 → 26 | 26.87 → 29.69 s | 91.57 → 88.80 s | 30.99 → 33.54 MB |

The [installation measurements](operations-installation.csv) include
building the host cache and live qualification. Each mode was installed
once per graph. The extra storage was 0.67 MB and 2.55 MB. Timings include
host load variation. Even the SPIDERS host cache build, before any new
signatures were collected, varied by 8.14 s. The GPI2 signature stage took
2.82 s longer while its full installation took 2.77 s less. These samples
cannot establish an installation speedup or a precise break-even count.

### Verification and scope

Separate [Julia compiler traces](operations-trace.csv) recorded three
selected calls on SPIDERS with the original qualification cache. These
were the sampled train keyword wrapper, interpolation setup and mask
resampling. GPI2 had six, covering scalar train setup, train capture setup,
two pyramid modulation calls, atmospheric evolution and detector acquisition.
The expanded caches eliminated all nine records. The previous graph and
capture call sites also remained absent. Julia still compiled other code
including AMDGPU kernel linking on both graphs.

Each launch checked the configuration, complex field, requested intensity
arrays and GPI2 photon rate against the saved baseline. All nodes were
captured (2/2 and 12/12), with exact agreement after reset and rebuild.
First-build device allocations stayed at 99,348,152 and 458,438,336 bytes.
Each measurement included 64 warmups and a 64-frame block. All blocks
allocated zero device bytes. SPIDERS allocated zero host bytes in every
block. GPI2 recorded 128 host bytes in one of four baseline blocks and
three of four expanded blocks, with zero in the others. The occasional
allocation predates this experiment. The median of the four replay medians
went from 33.09 to 33.69 ms on SPIDERS and 51.04 to 50.39 ms on GPI2.
The differences do not establish a replay speedup.

The same installer qualified REVOLT Classic's five-node production graph
without any instrument branch. The 11 selected signatures included
atmosphere advancement and detector acquisition. No Proper train or pyramid
modulation signatures were requested. A fresh process loaded both caches,
captured all five nodes and reproduced the finite, positive Shack–Hartmann
photon-rate image exactly after reset. Its sum was 1.8371515490199149 × 10⁹.
This checks applicability. Classic did not have a paired speed comparison.

Applicability depends on the RTC simulation loader and support for full
captured execution on AMDGPU. The same installer can serve other graphs,
but the native cache belongs to the installed graph, dependency environment
and Julia version. This experiment does not establish speedups for other
graphs, controller processes, backends or hardware.

### Reproduction

The baseline is the qualified installer at `6b44483c` on local `main`.
The experiment used the same checkout with just the benchmark changes
and the pre-existing unrelated FFT directory. The Julia version, resolved
environment, hardware, instrument input hashes, sibling checkout and
thread settings were unchanged from the earlier comparison. The manifest
SHA-256 was `771b5278cf377fae66e32bee678491014248ee1f0d53cd830e7dad78c5d3e170`.
Run the preceding qualified installation commands for both versions in
separate staging directories. Use `save` for the first baseline, then
`check` for all subsequent runs with the same saved snapshots.

The separate portability check used the following commands from the
same shell. Classic has no scalar train field for the timing driver's
snapshot routine, so this check uses the shared graph probe instead.

```bash
classic="$apps/revolt-classic/simulation/definition.yaml"
"${jl[@]}" "$here/install.jl" "$run/classic" "$classic" production qualified
"${jl[@]}" --compiled-modules=existing --depwarn=error -e '
    include(ARGS[1])
    load_warmup(ARGS[2], ARGS[3], ARGS[4])
    include(ARGS[5])
    sample_graph(1, ARGS[3], ARGS[4], Symbol(ARGS[6]))
    @assert !any(pkg -> pkg.name in ("CUDA", "CUDACore"), keys(Base.loaded_modules))
' -- "$here/launch.jl" "$run/classic/graph-startup/simulation" "$classic" production \
    "$here/../2026-12-15-radeon-memory/graph.jl" shwfs_photon_rate
```
