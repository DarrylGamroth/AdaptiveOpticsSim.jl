# Multi-rate AO simulation

This fixture uses the [serial CPU coordinator](../../../docs/runtime-dataflow.md#serial-multi-rate-simulations)
in `AdaptiveOpticsSim.Simulations` for the
[multi-rate design](../../../MULTIRATE_SIMULATION_DESIGN.md). A 4 kHz
atmosphere drives a 2 kHz Pyramid loop and a 100 Hz science camera. All three
observe the same pupil and one physical tilt command. Times are simulated
nanoseconds. One caller owns each run.

## Run from the AOS repository root

The fixture uses this checkout of AOS. The public `Simulations` API
is available starting with AOS 0.5.0.
Use Julia 1.13 with DarrylGamrothRegistry configured, as in the
[RTC fixture](../filter_graph_algorithms/README.md#running-the-fixture).

```sh
julia --startup-file=no --project=examples/integrations/multirate -e 'using Pkg; Pkg.instantiate()'
JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  julia --startup-file=no --project=examples/integrations/multirate \
  examples/integrations/multirate/runtests.jl
```

In a Julia session with that project active, inspect the first feedback
transition and the final science image.

```julia
using AdaptiveOpticsSim.AlgorithmGraphs
using LinearAlgebra, FFTW
BLAS.set_num_threads(1)
FFTW.set_num_threads(1)
include("examples/integrations/multirate/Multirate.jl")
using .Multirate

sim = prepare_simulation()
run_until!(sim, ModelTimestamp(650_000))
@show statistics(sim) schedule_summary(sim)
@show next_event_time(sim)
step_event!(sim)
@show simulation_time(sim) sim.owner.state.applied

run_until!(sim, ModelTimestamp(10_000_000))
@show statistics(sim)
image = copy(science_frame(sim))
reset_simulation!(sim)
```

The first shutter closes at 500 µs. Its frame reaches the controller at
550 µs, the command is available at 650 µs and the mirror changes at 700 µs.
At 10 ms expect 40 source samples, 20 WFS frames, 19 deliveries, 19 updates,
one science frame and WFS sequence 20 awaiting readout. Sequence zero
indicates an empty slot. `science_frame` returns `nothing` before the first
complete read. Copy its borrowed electron counts before another read or reset.

## Experiments

- Set `resolution=128` or `resolution=256` for larger pupil and science
  grids. Each size gets its own tilt calibration. The Pyramid still produces
  a 4 × 4 controller input so the loop and command dimensions stay fixed.
- Compare `Timing(adoption=:exact)` with `Timing(adoption=:next_source)`.
  Exact adoption recomputes both paths at 700 µs using the held atmospheric
  midpoint for [500, 750) µs. Source-boundary adoption waits until 750 µs.
- Use `Timing(science=PeriodicSchedule(period_ns=1_000_000, phase_ns=100_000),
  science_exposure=ModelDuration(800_000))` for a camera with dead time.
- Use `prepare_simulation(missing_sequence=1)` to miss a delivery, or set
  `Timing(readout=ModelDuration(100_000))` to arrive at the exclusive deadline.
  Either expires the affected window and holds the prior command.
- Select `prepare_simulation(path=:proper)` for the lens and propagation
  prescription. The default uses native Fraunhofer propagation. The example
  environment includes Proper so the tests can compare both paths.

`step_event!` processes all actions at one time. `run_until!` includes
events at its stop, leaves later events pending and reports the last completed
boundary. Set `horizon` during preparation. At that final boundary the
coordinator closes due shutters and retains partial coverage without opening
another exposure. `simulation_failure(sim)` identifies the failed time, phase,
operation, index and occurrence. The thrown `SimulationError` retains the
underlying exception. Integration errors identify the shutter and exposure,
and optical errors identify the graph action and invocation. Both `statistics`
and `science_frame` reject reads after failure. Reset reconstructs the graph
and RTC owners to restore initial inputs, seeds and time fences. Retire any
pending ticket before reset. Reset checks the failed graphs on their own
streams before replacing them. A failed reset retains the old plant and
blocks further steps and publication. Discard previous storage references
after a successful reset.

## Inspecting the schedule and the plant

The [resource example](profile.jl) runs the same 10 ms horizon twice in a
fresh process. It warms the implementation, then measures a new owner,
including any first-use scratch. It requires one FFTW and BLAS thread and
checks the update count and science flux before reporting. Run each command
alone. The AMDGPU project is optional.

```sh
p=examples/integrations/multirate
julia --startup-file=no --project="$p" "$p/profile.jl"
julia --startup-file=no --project="$p" "$p/profile.jl" --proper
julia --startup-file=no --project="$p/amdgpu" "$p/profile.jl" --amdgpu
```

Use `prepare_simulation(; trace_events=512, trace_frames=64)`, then call
`Multirate.resource_profile(sim)` between steps. The schedule counts model
actions and the prepared graphs count completed evaluations. The WFS closes
20 times. Its optical rate is evaluated 59 times because both source changes
and adopted commands affect the pupil. The graph counts therefore matter
when estimating placement costs. With an enclosing rate graph, inspect
`profiles.rates.trace` for both optical jobs. Nested children keep their
own counts without extra probes. The host stages one transposed WFS input
per close on the device path. The mirror command uses a fill on its target.
Keep controller state on the host and detector accumulation with its optical
products. Any proposed split must preserve those publication points.

The CSV reports logical external port bytes per evaluation. Shared arrays
and repeated use of a product do not imply a transfer. Submission and wait
are host times. A HIP stream span can overlap both. The log reports setup,
run duration, Julia allocation, retained Julia storage, process peak RSS
and the HIP pool high-water mark when applicable. Both peaks include warmup.
They cannot be attributed to a single owner. See the
[graph diagnostics guide](../../../docs/runtime-dataflow.md#graph-diagnostics)
for trace lifetime, failure semantics, DOT and timeline export.

## CPU thread budgets

Start with one parallel layer. Choose threaded FFTW or BLAS, independent simulations,
or two optical branches of one CPU simulation.
Choose counts within the physical cores available to the process. The
scheduler leaves the library settings alone. Configure FFTW **before**
preparing the graphs because the plans retain their thread count.

With Julia started with `--threads=2,0`, the following uses a single
calendar and two workers including the caller.

```julia
BLAS.set_num_threads(1)
FFTW.set_num_threads(1)
sim = prepare_simulation(resolution=128, branch_workers=2)
run_until!(sim, ModelTimestamp(10_000_000))
image = copy(science_frame(sim))
```

Pyramid and science read the same completed OPD. The two branches join
before the next boundary. Both native and Proper science are supported.
The default `branch_workers=1` keeps the serial path. Prepare a fresh
simulation to change FFTW settings. The Pyramid can select a different
workspace layout at a different thread count.

To compare budgets, start with one FFTW and BLAS thread and give this
process exclusive control of both libraries. The following uses the imports
above and two physical cores. It tests the two rates on a tilted pupil,
then runs a fresh closed loop with the selected settings.

```julia
using AdaptiveOpticsSim.AlgorithmGraphs: GraphCPUBudget, with_graph_budget
candidates = (GraphCPUBudget(), GraphCPUBudget(workers=2),
    GraphCPUBudget(fftw_threads=2))
choice = Multirate.tune_rate_budget(candidates; resolution=128,
    max_cores=2, max_graph_bytes=64 * 1024^2)
@show choice.budget choice.measurements
image = with_graph_budget(choice) do
    sim = prepare_simulation(resolution=128, branch_budget=choice)
    run_until!(sim, ModelTimestamp(10_000_000))
    copy(science_frame(sim))
end
```

Use the same `path` and `resolution` for tuning and simulation. The
budget covers the parent optical graph and both rate calculations.
Other simulation work uses the same library settings but contributes
no timing data to this search. Measure the complete loop independently.
Keep preparation, replay and reset inside the scope. Do not run a
parallel batch or change process settings there.

For the 256² Proper case, start a fresh Julia process with four available
cores and `--threads=4,0`. Select native FFTW before creating any plans
or starting another FFTW user. With the same imports and both counts
initially at one, try the combined policy with its single-layer controls.

```julia
using AdaptiveOpticsSim.Backends
Backends.configure_fftw_threading!(:native)
candidates = (GraphCPUBudget(), GraphCPUBudget(workers=2),
    GraphCPUBudget(fftw_threads=2), GraphCPUBudget(fftw_threads=4),
    GraphCPUBudget(workers=2, fftw_threads=2))
choice = Multirate.tune_rate_budget(candidates; resolution=256, path=:proper,
    max_cores=4, max_graph_bytes=128 * 1024^2)
image = with_graph_budget(choice) do
    sim = prepare_simulation(resolution=256, path=:proper, branch_budget=choice)
    run_until!(sim, ModelTimestamp(10_000_000))
    copy(science_frame(sim))
end
```

For dependency-driven dispatch, use
`prepare_simulation(resolution=128, branch_workers=2, branch_scheduling=:ready)`.
Reset preserves the schedule. The closed loop has no downstream work before
the required join. The [readiness benchmark](readiness.jl) also exercises
two Pyramid sensors. Only one needs the result of pupil composition, so its
propagation can overlap the other sensor as soon as composition finishes.
Run both schedules in one process on two distinct physical cores. The first
command alternates pairs. The second repeats the two-sensor cases with ten
consecutive frames per schedule to check sensitivity to switching. See the
[paired results and interpretation](../../../MULTIRATE_SIMULATION_DESIGN.md#paired-cpu-schedules).

```sh
p=examples/integrations/multirate
taskset -c 2,4 julia --startup-file=no --project="$p" --threads=2,0 --gcthreads=1 "$p/readiness.jl"
taskset -c 2,4 julia --startup-file=no --project="$p" --threads=2,0 --gcthreads=1 "$p/readiness.jl" --blocks
```

Use `branch_scheduling=:ranked` with two workers to profile a separate
pair of optical graphs and rank ready work by the longest remaining
path. The fixture profiles a flat pupil at the requested resolution
and preserves the profile on reset when its configuration still matches.
For a graph with more runnable branches than workers, see
[the five-sensor example](ranked.jl) and
[the paired results](../../../MULTIRATE_SIMULATION_DESIGN.md#ranked-cpu-measurements).
The benchmark writes trials to standard output and preparation samples
and individual costs to standard error. In the preparation file, round
zero gives the node median in milliseconds and its rank in nanoseconds.

```sh
p=examples/integrations/multirate
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
run_graph_comparison() {
    taskset --cpu-list 2,4 julia --startup-file=no --project="$p" \
        --threads=2,0 --gcthreads=1 "$@"
}
run_graph_comparison "$p/ranked.jl" > paired.csv 2> preparation.csv
run_graph_comparison "$p/ranked.jl" > repeat.csv 2> repeat-preparation.csv
run_graph_comparison "$p/ranked.jl" --blocks > blocks.csv 2> blocks-preparation.csv
run_graph_comparison "$p/latency.jl" --control > control.csv
run_graph_comparison "$p/latency.jl" > trace.csv
```

Choose two allowed physical cores. Run one command at a time. The last
two commands use Linux thread clocks and `/proc` scheduler accounting.
Both sample aggregate runnable wait outside the timed trajectory.
The control leaves per-event fields zero. The trace records the slowest
refresh and duration totals across model events and both optical branches.
See the [latency investigation](../../../MULTIRATE_SIMULATION_DESIGN.md#closed-loop-latency-investigation)
for the instrumented scope and its limits.

The [phase 5.5 benchmark](budgets.jl) compares the selected policy to
two and four ranked workers. Use a fresh process each time and four
distinct physical cores within the inherited affinity. The script chooses
native FFTW at startup. It writes paired five-frame blocks to stdout and
candidate costs to stderr. The fixed-count mirror controls each run in
their own process. Run sequentially from the repository root.

```sh
p=examples/integrations/multirate
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
run_cpu_budgets() {
    taskset --cpu-list 2,4,6,8 julia --startup-file=no --project="$p" \
        --threads=4,0 --gcthreads=1 "$p/budgets.jl" "$@"
}
run_cpu_budgets > paired.csv 2> tuning.csv
run_cpu_budgets > repeat.csv 2> repeat-tuning.csv
run_cpu_budgets --rates > rates.csv 2> rates-tuning.csv
run_cpu_budgets --rates > rates-repeat.csv 2> rates-repeat-tuning.csv
for policy in ranked2 blas4 ranked4 blas2
do
    run_cpu_budgets --steady "$policy" > "steady-$policy.csv"
done
```

The `--rates` runs exercise the complete Pyramid and Proper rate pair at
256² with a fixed pupil. They exclude the controller, exposure integration
and the rest of the calendar.
See the [CPU budget measurements](../../../MULTIRATE_SIMULATION_DESIGN.md#cpu-budget-measurements)
for the selection rule, setup cost, paired results and interpretation
of the mirror latency spikes.

### Full closed-loop CPU comparison

[closed_loop.jl](closed_loop.jl) runs the complete 256² trajectory with
the calibrated Pyramid controller and either Proper or native science.
Compare the fixed two-worker phase 5.4 ranked policy with phase 5.5
using its public five-candidate search. The first process starts with
ranked execution. The second starts with the search. Run them sequentially
on four allowed physical cores. Use an empty output directory.

```sh
p=examples/integrations/multirate
results=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
run_closed_loop() {
    taskset --cpu-list 2,4,6,8 julia --startup-file=no --project="$p" \
        --threads=4,0 --gcthreads=1 "$p/closed_loop.jl" "$@"
}
run_closed_loop > "$results/forward.csv" 2> "$results/forward-tuning.csv"
run_closed_loop --reverse > "$results/reverse.csv" 2> "$results/reverse-tuning.csv"
```

Check stderr for diagnostics before using it as CSV. In the trajectory
files, `first` includes first-use compilation after imports. Each `fresh`
row creates a new calibrated simulation. Phase 5.5 repeats tuning for
every such row. Each `reuse` row resets a completed simulation and uses
the previous choice. `total_ms` includes scope entry and exit and all
applicable setup. `run_ms` times only `run_until!`. The two tuning files
give the individual rate-graph trials. The [results and review](../../../MULTIRATE_SIMULATION_DESIGN.md#phase-55-full-closed-loop-comparison)
distinguish model duration from elapsed time.

### Instrument controller checks

The optional [instrument test](instruments/runtests.jl) reads the REVOLT
Classic and Copper simulation and controller graphs from a separate
`adaptive-optics-simulations` checkout. Use a dedicated environment so
this example adds no runtime dependencies to AOS. It validates the
instrument, simulation, mirror, graph, parameter table and ordered FITS
hashes before testing. The [design review](../../../MULTIRATE_SIMULATION_DESIGN.md#instrument-controller-replay)
identifies the tested revision. A changed calibration requires review
before updating the pinned digest.

```sh
p=examples/integrations/multirate/instruments
instruments=../adaptive-optics-simulations
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
julia --startup-file=no --project="$p" -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project="$p" --threads=1,0 --gcthreads=1 \
    "$instruments/test/command_migration.jl"
julia --startup-file=no --project="$p" --threads=2,0 --gcthreads=1 \
    "$p/runtests.jl" "$instruments"
```

Append `revolt-classic` or `revolt-copper` to select one case. Each
controller consumes its own simulated detector pixels and prior constraint
feedback. Each returned physical command affects the next exposure.
The checks run on private CPU arrays without starting a PipeWire service
or connecting to hardware.

### REVOLT closed-loop CPU benchmark

Use the instrument checkout and environment above. Run the
[benchmark](instruments/benchmark.jl) twice in separate processes on
the same four available physical cores. Each command creates its own
output directory. Run these commands sequentially from the AOS root.

```sh
p=examples/integrations/multirate/instruments
instruments=../adaptive-optics-simulations
results=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
run_revolt() {
    taskset --cpu-list 2,4,6,8 julia --startup-file=no --project="$p" \
        --threads=4,0 --gcthreads=1 "$p/benchmark.jl" "$instruments" "$@"
}
run_revolt "$results/forward"
run_revolt "$results/reverse" --reverse
```

Each process runs Classic, then Copper. Trial 0 exercises each policy for
12 frames after a direct serial reference. Trials 1 and 2 alternate policy
order over 200 frames each. Every trial starts a fresh plant and controller.
The harness writes a row only after all four products match the reference
at every exposure. Use `instrument,trial,position,policy` to join the files.

- `runs.csv` records elapsed time through library restoration. The
  `select_ms` column covers the phase 5.4 profile or the complete phase 5.5
  search. The `bind_ms` column includes the chosen plant, RTC graph,
  FITS calibration bindings and scheduled input buffers.
- `frames.csv` records consecutive exposure times including controller
  processing, command staging and copying the four products.
- `search.csv` records open-loop plant timings for each phase 5.5
  candidate. Compare full closed-loop costs with `runs.csv`.

The full search can change Copper's noisy closed-loop trajectory. A
mismatch stops the process and leaves only validated rows in the CSVs.
Keep the failing frame and order when reporting partial results.
To compare graph workers alone on Copper, keep FFTW and BLAS at one
thread and reuse the forward process's FFTW planning data in reverse.
Use the function above with a fresh local path for the planning data.
Check that both serial reference digests printed to stdout agree.

```sh
run_revolt "$results/forward-fixed" --copper-fixed-fft "$results/copper.fftw"
run_revolt "$results/reverse-fixed" --copper-fixed-fft "$results/copper.fftw" --reverse
```

To investigate plan sensitivity separately, run the serial control in
its own process. It compares up to two fresh plans with the first plan,
then restores the first plan's FFTW wisdom. Fresh planning can choose
the same decomposition. A difference is not guaranteed.

```sh
control=benchmarks/results/platform/2026-12-24-revolt-closed-loop/planning.jl
taskset --cpu-list 2,4,6,8 julia --startup-file=no --project="$p" \
    --threads=4,0 --gcthreads=1 "$control" "$instruments"
```

See the [results and review](../../../MULTIRATE_SIMULATION_DESIGN.md#phase-55-revolt-closed-loop-comparison)
for the measurement boundaries and limitations.

### Validated REVOLT replay

[replay.jl](instruments/replay.jl) compares fresh ranked execution,
whole-graph tuning and validated replay. Instantiate the dedicated
instrument environment as above. Use a private experiment directory
on a trusted local filesystem. The writer creates it, so supply a new
path. Use the same four allowed physical cores in both processes.

```sh
p=examples/integrations/multirate/instruments
instruments=../adaptive-optics-simulations
experiment=$(mktemp -d)/revolt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
measure_replay() {
    taskset --cpu-list 2,4,6,8 julia --startup-file=no --project="$p" \
        --threads=4,0 --gcthreads=1 "$p/replay.jl" "$instruments" "$experiment" "$1"
}
measure_replay writer && measure_replay reader
```

The writer creates two independent decisions per controller. The reader
imports that instrument's local FFTW wisdom before generating its own
serial reference and requires an identical reference digest. Run one
process at a time. The script clears process-wide FFTW wisdom between
instruments. Keep planning files private to the measurement host.

Round 0 exercises each policy over 12 frames with a separate cache.
Rounds 1 and 2 each start fresh 200-frame simulations. Round 3 uses
the phase 5.4 profile, phase 5.5 choice and phase 5.6 cache from round
2, with new plant and controller instances. The CSVs in `writer/` and
`reader/` use the same instrument, round, position and policy keys.

- `runs.csv` reports the source of the decision and the inclusive cost
  of each trajectory. A failed comparison in an older policy has
  `valid=0`. Keep such timings separate from verified comparisons.
- `attempts.csv` and `frames.csv` separate rejected attempts from their
  serial retries. `run_ms` in the runs file covers the final attempt.
  The total includes every attempt, comparison and cache write.
- `search.csv` contains only actual trials. `references.csv` reports
  shared reference generation and wisdom import outside the run totals.

See the [phase 5.6 design and results](../../../MULTIRATE_SIMULATION_DESIGN.md#phase-56-validated-cpu-replay).

### Cold REVOLT restarts

[restart.jl](instruments/restart.jl) runs one phase and one instrument per
Julia process, including the full first 200 exposures. Instantiate the
instrument project first. Use a new private experiment directory, a single
writer and the same four physical cores throughout. This script replaces
process-wide FFTW wisdom. Do not import untrusted files. The instrument
checkout is read-only. Run these commands from the AOS repository root.

```sh
set -e
p=examples/integrations/multirate/instruments
instruments=../adaptive-optics-simulations
experiment=$(mktemp -d)/restart
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
julia --startup-file=no --project="$p" "$p/test_reference_cache.jl"
measure_restart() {
    REVOLT_START=$(date +%s.%N) taskset --cpu-list 2,4,6,8 julia --startup-file=no \
        --project="$p" --threads=4,0 --gcthreads=1 "$p/restart.jl" "$instruments" \
        "$experiment" "revolt-$1" "$2" "$3"
}
measure_restart classic staged initial
measure_restart copper staged initial
measure_restart classic validated initial
measure_restart copper validated initial
measure_restart classic ranked initial
measure_restart copper selected initial
measure_restart classic selected initial
measure_restart copper ranked initial
measure_restart copper validated restart
measure_restart classic staged restart
measure_restart classic validated restart
measure_restart copper staged restart
```

Start with `staged initial` for each instrument to establish the serial
plans and per-exposure fingerprints. The independent 5.4–5.6 controls
regenerate direct histories with paired plans. Require one digest per
instrument across all processes. Only the phase 5.7 reader can skip that
regeneration. Check the `serial_frames` column, `source`, every `valid`
flag and the attempt records. Each staged search assumes ten uses of the
choice. Change `EXPECTED_FRAMES` to test a different horizon.

- `cold.csv` measures launch to the first completed, verified trajectory,
  including input checks, package loading, compilation and reference setup.
  `launch_ms` ends at script entry. `reference_ms` includes any initial
  serial generation and the corresponding cache work.
- Round 0 in `runs.csv` is part of that wall time. Initial rounds 1 and 2
  repeat fresh searches with independent cache slots for 5.6 and 5.7.
  For 5.4 and 5.5 they measure fresh selection and same-process reuse.
  Restart round 1 repeats a hit in the reader process. Timing includes
  creating, poisoning and checking the complete result history.
- `search.csv` lists fully measured controls and challengers. Pilot work
  is charged to selection. As in phase 5.6, `attempts.csv` and `frames.csv`
  include rejected attempts and separate frame execution from validation.

See the [phase 5.7 results and review](../../../MULTIRATE_SIMULATION_DESIGN.md#phase-57-staged-search-and-reference-reuse).

### Reusing a verified REVOLT history

The optional `REVOLTReplay` package lives in the instrument project.
Use the dedicated CPU process and trusted files described above.
A session holds one complete history or none. Choose the retained
history limit separately from graph, controller and result storage.
The 192 MiB limit below fits either 200-exposure case. A zero limit
keeps 5.7 fingerprint verification. Repeated calls build a fresh plant
and controller, check the pinned inputs and validate the entire output.
The return value includes diagnostics. It never exposes reference arrays.

```julia
using REVOLTReplay
using AdaptiveOpticsSim.Backends
using FFTW, LinearAlgebra

Backends.configure_fftw_threading!(:native)
FFTW.set_num_threads(1)
BLAS.set_num_threads(1)
session = REVOLTReplay.ReplaySession(192 * 1024^2)
try
    for _ in 1:2
        report = REVOLTReplay.replay!(session, root, "revolt-classic", cache)
        @show report.serial_frames report.verifier report.retained
    end
finally
    close(session)
end
```

Here `root` is the instrument checkout and `cache` is a private directory
for Classic. Start Julia with `--threads=4,0` and four available physical
cores. One process owns FFTW wisdom and library counts. Use one session
at a time. Restart Julia after changing code, dependencies or preferences.
On an empty cache the serial reference supplies the bytes.
On a valid restart the first call uses SHA-256 before retaining the
scheduled history. A change to the scientific inputs or saved plans,
a failure or a rejected attempt invalidates that history. Retention
does not authorize reuse of a CPU budget under a different horizon.

### Building and measuring the application

An ordinary import needs no instrument checkout. To precompile the
offline CPU workload, set `workload_root` to the absolute checkout path
in the instrument project's local preferences. Both pinned instruments
must be available when building or rebuilding. A temporary directory
holds each fixture. Keep the resulting Julia cache local to this trusted
machine. Clear the preference to return to ordinary package builds.

Instantiate the instrument project as for the [restart test](#cold-revolt-restarts)
with a new experiment directory. The package-only `plain` control below
assumes the preference is initially unset. Run from the repository root.

```bash
set -e
p=examples/integrations/multirate/instruments
instruments=../adaptive-optics-simulations
t=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cpu=(taskset --cpu-list 2,4,6,8 julia --startup-file=no --project="$p" --threads=4,0 --gcthreads=1)
measure_revolt() {
    REVOLT_START=$(date +%s.%N) "${cpu[@]}" "$p/session.jl" "$instruments" "$@"
}
"${cpu[@]}" "$p/test_reference_cache.jl"
time "${cpu[@]}" -e 'using REVOLTReplay'
for case_name in classic copper; do
    measure_revolt "$t/control" "revolt-$case_name" script 0 0
    measure_revolt "$t/control" "revolt-$case_name" plain 0 1
done
"${cpu[@]}" -e 'using Preferences
    set_preferences!(joinpath(dirname(Base.active_project()), "LocalPreferences.toml"),
        "REVOLTReplay", "workload_root" => abspath(ARGS[1]))' "$instruments"
time "${cpu[@]}" -e 'using REVOLTReplay'
for trial in 1 2 3 4 5; do
    if (( trial % 2 )); then
        names="classic copper"
        builds="script workload"
        limits="0 201326592"
    else
        names="copper classic"
        builds="workload script"
        limits="201326592 0"
    fi
    for case_name in $names; do
        for limit in $limits; do
            for build in $builds; do
                measure_revolt "$t/control" "revolt-$case_name" "$build" "$limit" "$trial"
            done
        done
    done
done
```

For separate diagnostics, run the first writer with the workload enabled
in an empty directory, then take a second warm sample on the script path.
The optional integration test alters the final Classic exposure in private
storage and checks recovery. Keep tracing in separate processes by adding
`--trace-compile=reader.trace --trace-compile-timing` before the script.

```bash
for case_name in classic copper; do
    measure_revolt "$t/initial" "revolt-$case_name" workload 201326592 0
    REVOLT_WARM_RUNS=2 measure_revolt "$t/control" "revolt-$case_name" script 201326592 6
done
"${cpu[@]}" "$p/test_reference_cache.jl" "$instruments"
```

By default each [session invocation](instruments/session.jl) writes two rows to
`runs.csv`. Round 0 measures launch to first verified result using the
shell timestamp. Round 1 measures a new loop in the same process after
an explicit collection. Both totals include input and plan validation,
fresh setup, all snapshots and verification. `reference_ms`, `load_ms`,
`select_ms` and `compile_ms` are components that can overlap.
`attempts.csv` records run time, allocations, frame median and nearest-rank
p95, p99, maximum, verification and the first disagreement for each attempt.
`search.csv` records fully confirmed candidates on misses.
`decisions.csv` includes the other screened candidates and lookup outcome. Require the
same digest throughout each paired comparison. Inspect serial counts,
selection, attempts and retained bytes before interpreting timings.

See the [phase 5.8 measurements and review](../../../MULTIRATE_SIMULATION_DESIGN.md#phase-58-revolt-reuse)
for the build cost, paired controls and limitations.

### Tracing a verified REVOLT loop

With the workload preference and `measure_revolt` function above, first
populate the records in a fresh directory. Measure enabled and disabled
runs in separate processes. Alternate their order on repeated trials.

```bash
for case_name in classic copper; do
    measure_revolt "$t/profile" "revolt-$case_name" workload 201326592 0
    measure_revolt "$t/profile" "revolt-$case_name" workload 201326592 1
    REVOLT_TRACE=1 measure_revolt "$t/profile" "revolt-$case_name" workload 201326592 2
done
```

`REVOLT_TRACE=1` reserves one graph slot per exposure. After checking all
four products, the application reduces the slots into `traces.csv`. The
frame interval includes timestamp collection. The end-to-end time also
includes trace reduction and excludes printing CSV. Node totals can overlap
on separate workers. The trace covers the plant graph. The frame interval
also covers the controller and snapshots. Model timestamps use exposure
close in nanoseconds. For the paired controls and limits see
[phase 5.9](../../../MULTIRATE_SIMULATION_DESIGN.md#phase-59-graph-diagnostics).

### Other CPU checks

Run the branch checks and collect interleaved trials on two physical cores.
The benchmark writes one CSV row per trajectory. Select different allowed
CPU IDs if necessary. Each FFTW pool requires its own process.
The `--paired` run alternates serial and two-branch execution 200 times at
128 × 128. It reports preparation and process memory separately on stderr.
See the [CPU comparison and its limits](../../../MULTIRATE_SIMULATION_DESIGN.md#integrated-cpu-benchmark).

```sh
p=examples/integrations/multirate
julia --startup-file=no --project="$p" --threads=2,0 "$p/branches.jl"
taskset -c 2,4 julia --startup-file=no --project="$p" --threads=2,0 --gcthreads=1 "$p/branches.jl" --benchmark
taskset -c 2,4 julia --startup-file=no --project="$p" --threads=2,0 --gcthreads=1 "$p/branches.jl" --benchmark --native
taskset -c 2,4 julia --startup-file=no --project="$p" --threads=2,0 --gcthreads=1 "$p/branches.jl" --paired
```

With the imports above and Julia started with `--threads=2`, run four
independently seeded cases on two workers.

```julia
BLAS.set_num_threads(1)
FFTW.set_num_threads(1)
runs = [prepare_simulation(; seed, resolution=128) for seed in 17:20]
times = run_until!(runs, ModelTimestamp(10_000_000); workers=2)
images = [copy(science_frame(run)) for run in runs]
```

Each trajectory has one writer. Give each case separate mutable storage.
The batch call checks for duplicate owners and invalid stops before launch.
It returns completed timestamps in input order and waits for all workers on
failure. Inspect each run before resuming. To use library threads instead,
set the desired counts and prepare fresh simulations with `workers=1` at
execution.

```sh
p=examples/integrations/multirate
julia --startup-file=no --project="$p" --threads=2 "$p/threaded.jl" --benchmark
julia --startup-file=no --project="$p" "$p/benchmark.jl"
```

The first command checks both strategies on native and Proper optics.
Omit `--benchmark` to skip the timed batch comparison. The second measures
the scheduled and direct CPU loops. Its default library thread counts are
one each. Override them with `AOS_FFT_THREADS` and `AOS_BLAS_THREADS`.

## Explicit accelerator placement

Use the separate [AMDGPU](amdgpu/Project.toml) or [CUDA](cuda/Project.toml)
project on the corresponding host. Both have the same trajectory tests and
a separate process for fault injection. The example defaults to a CPU plant.
To run the accelerator tests from the repository root, choose the backend
and keep that device current for the lifetime of the simulation.

```sh
p=examples/integrations/multirate
backend=amdgpu  # or cuda
envdir="$p/$backend"
julia --startup-file=no --project="$envdir" -e 'using Pkg; Pkg.instantiate()'
JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  julia --startup-file=no --project="$envdir" "$envdir/runtests.jl"
JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  julia --startup-file=no --project="$envdir" "$envdir/recovery.jl"
```

For interactive use, load `AMDGPU` before the example, disable scalar indexing
with `AMDGPU.allowscalar(false)`, then select the current device. Load `Multirate.jl` as in the CPU example.

```julia
using AdaptiveOpticsSim.Backends, AdaptiveOpticsSim.AlgorithmGraphs
target = compute_device(AMDGPU.ROCArray(zeros(Float32, 1)))
sim = prepare_simulation(; target, path=:native)
run_until!(sim, ModelTimestamp(10_000_000))
image = Array(science_frame(sim))
```

On CUDA use `CUDA.allowscalar(false)` and
`compute_device(CUDA.CuArray(zeros(Float32, 1)))`. The clock, calibration
and FilterGraphs controller stay on the host. By default both optical
paths, the atmosphere, mirror, pupil, accumulated exposures and detector
frames reside on the device. Native propagation uses HIP or CUDA graph capture.
Each graph completes before the next owner consumes its output. Writes
outside a graph complete on the caller's stream before publication. Each
WFS close copies a 4 × 4 frame to reusable host storage before transposition.
Only copy the borrowed science image to the host when needed.

The [shared device tests](accelerator_tests.jl) check independent exposure
counts, both adoption policies, physical IDs across cycle wrap, complete
reset traces and pending tickets. Both selectors also interrupt a captured
consumer after submission and reuse the same input. Run `recovery.jl` in
a fresh process. It specializes an internal completion method to simulate a
persistent error after real device synchronization.

Device accumulation checks every contributing cell while updating the
Float64 sum. A reusable flag reports invalid rates to the host before the
cursor advances. A bad interval can have partially changed the private sum.
Reset the stopped run before reuse.

The following opt-in placement moves the entire science branch to the
CPU. It reserves a 64 KiB pupil for a 128 × 128 grid. The Pyramid ticket
can remain outstanding while the host copies the completed pupil and
computes the science rate.

```julia
placement = Multirate.RatePlacement(host_science=true, overlap=true, max_cut_bytes=65536)
sim = prepare_simulation(; target, resolution=128, placement)
run_until!(sim, ModelTimestamp(10_000_000))
profile = Multirate.resource_profile(sim)
@show profile.pupil_copies profile.pupil_bytes profile.host_bytes
```

Use `host_science=false` to keep both readers on the same device and
`overlap=false` to complete the Pyramid first. The coordinator retires
all work at each boundary. The byte limit applies to the one additional
pupil buffer. It excludes all other scientific products and scratch.
`pupil_bytes` counts cumulative copies and `host_bytes` counts WFS readout.

For native science on the same GPU, an opt-in event hands off the field
from the Pyramid stream to the captured science graph. Prepare this mode
with one submitting task. Both graphs must retire before the next refresh.
This option adds no pupil copy. It requires overlap and excludes Proper and
host science.

```julia
placement = Multirate.RatePlacement(overlap=true, field_event=true)
sim = prepare_simulation(; target, path=:native, resolution=128, placement)
run_until!(sim, ModelTimestamp(10_000_000))
```

### Compare placement costs and full REVOLT trajectories

[Placement probes](placement.jl) time isolated and paired refreshes on
disposable inputs before running five placements with a second seed.
`pending.csv` separates field formation and staging with Pyramid in flight.
`pairs.csv` uses complete refresh costs. The separate traced pass records
the intersection of device event intervals, which can include dependencies
and idle time. Use the untraced replays for latency.

```sh
results=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
julia --startup-file=no --threads=4,0 --gcthreads=1 --project="$envdir" \
    "$p/placement.jl" "$backend" "$results"
```

For [REVOLT](instruments/accelerator.jl) use a second source directory
with the v0.5.0 AOS package. Run the current driver against both packages.
The following uses an archive so neither checkout needs to change revisions.
It assumes the same instrument checkout as the CPU tests. Set
`PIPEWIREAO_PREFIX` only to override the parser from `PipeWireAO_jll`.
Run on an idle device using the same CPU affinity throughout.

```sh
release=$(mktemp -d)
git archive v0.5.0 Project.toml src ext data/generated | tar -x -C "$release"
mkdir -p "$release/$p"/{instruments,"$backend"}
for part in instruments "$backend"; do
    julia --startup-file=no --project="$p/$part" -e 'using Pkg; Pkg.instantiate()'
    cp "$p/$part"/{Project,Manifest}.toml "$release/$p/$part/"
done
for build in release candidate; do
    tree=$release
    if [ "$build" = candidate ]; then tree=$PWD; fi
    JULIA_LOAD_PATH="@:$tree/$envdir:@stdlib" \
        julia --startup-file=no --threads=4,0 --gcthreads=1 \
        --project="$tree/$p/instruments" "$p/instruments/accelerator.jl" \
        "$backend" ../adaptive-optics-simulations "$results" "$build"
done
```

Use Bash for brace expansion. Keep the two resolved environments identical
apart from the AOS source. Check the AOS path with `pathof(AdaptiveOpticsSim)`
after importing it. Each build needs an unused output directory below
`$results/$backend`. The candidate checks its whole history against the release
digest. It admits a split only if all 200 exposures match bit for bit.
Trial zero includes first use. The three warm runs include the scheduled CPU
controller and a diagnostic pupil readback at every exposure. The device
pool counters exclude some native allocations. See the
[phase 6 review](../../../MULTIRATE_SIMULATION_DESIGN.md#phase-6-explicit-placement-and-overlap)
for measured costs and limits.

### Compare against phase 6

Run the following from the repository root with the two projects instantiated
as above. Use a fresh results directory. The archived driver runs the original
placements. Supply the recorded phase 6 whole-graph digests for the same
fixtures and devices. If changing hardware or software, first establish a
local reference by running the archived driver in `release` mode instead of
copying digests. Check the results against the recorded reference separately.

```bash
results=$(mktemp -d)
base=$(mktemp -d)
git archive 97028f82 Project.toml src ext data/generated examples/integrations | tar -x -C "$base"
for part in instruments "$backend"; do
    cp "$p/$part/Manifest.toml" "$base/$p/$part/"
done
ref=benchmarks/results/platform/2026-12-24-accelerator-placement/$backend/candidate/runs.csv
mkdir -p "$results/$backend/release"
for inst in revolt-classic revolt-copper; do
    awk -F, -v name="$inst" '$1==name && $2=="whole" && $3==0 { printf "%s", $4 }' "$ref" \
        > "$results/$backend/release/$inst.sha256"
done
jl=(julia --startup-file=no --threads=4,0 --gcthreads=1)
revolt_run() {
    local tree=$1 build=$2
    shift 2
    JULIA_LOAD_PATH="@:$tree/$envdir:@stdlib" "$@" "${jl[@]}" \
        --project="$tree/$p/instruments" "$tree/$p/instruments/accelerator.jl" \
        "$backend" ../adaptive-optics-simulations "$results" "$build"
}
revolt_run "$base" candidate
revolt_run "$PWD" phase61
revolt_run "$PWD" streams
"${jl[@]}" --project="$base/$envdir" "$base/$p/placement.jl" "$backend" "$results/control"
"${jl[@]}" --project="$envdir" "$p/placement.jl" "$backend" "$results"
```

`phase61` compares whole capture, split capture with a deferred wait and
a grouped atmosphere and mirror. `streams` checks ordinary node execution
on one stream against the grouped version. It reports the first changed
exposure per product relative to capture. A change in any of the four
history products rejects the policy even if it also occurs with one stream.
See the [phase 6.1 results](../../../MULTIRATE_SIMULATION_DESIGN.md#phase-61-event-ordered-field-formation).

### Compare against phase 6.1

The [qualification run](qualify.jl) trains on a separate seed and writes
predictions before it times the held-out runs. Use an idle CUDA device.
Run from the repository root on rtc with the pinned instrument checkout
next to AOS. Adapt the CPU list to the available affinity on another host.
Keep the two sets of dependencies identical except for AOS. Inspect
`Pkg.status()` after resolving. The archived tree needs the measuring
driver and a guard around the old script entry point.

```bash
p=examples/integrations/multirate
backend=cuda
envdir=$p/cuda
base=$(mktemp -d)
results=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
jl=(taskset --cpu-list 8,10,12,14 julia --startup-file=no --threads=4,0 --gcthreads=1)
git archive fe1f3d75 Project.toml src ext data/generated examples/integrations | tar -x -C "$base"
for part in cuda instruments; do
    "${jl[@]}" --project="$base/$p/$part" -e 'using Pkg; Pkg.instantiate(); Pkg.status()'
    cp -n "$base/$p/$part/Manifest.toml" "$p/$part/"
    "${jl[@]}" --project="$p/$part" -e 'using Pkg; Pkg.resolve(); Pkg.instantiate(); Pkg.status()'
done
cp "$p"/{qualify,rate_costs}.jl "$base/$p/"
sed -i 's/^main(ARGS)$/abspath(PROGRAM_FILE) == (@__FILE__) \&\& main(ARGS)/' "$base/$p/placement.jl"
qualify_rates() {
    "${jl[@]}" --project="$1/$envdir" "$1/$p/qualify.jl" cuda "$results/$2" "$3"
}
qualify_rates "$base" phase61 1
qualify_rates "$PWD" phase62 1
qualify_rates "$PWD" phase62 2
qualify_rates "$base" phase61 2
```

Run each instrument revision in its own process. Supply the recorded
control digests only on the same fixtures and platform. As above,
establish a local baseline in `release` mode for a different platform.
Keep rejected control attempts separate from accepted timings.

```bash
ref=benchmarks/results/platform/2026-12-24-event-handoff/cuda/phase61/runs.csv
mkdir -p "$results/cuda/release" "$results/repeat/cuda"
for inst in revolt-classic revolt-copper; do
    awk -F, -v name="$inst" '$1==name && $2=="whole" && $3==0 { printf "%s", $4 }' "$ref" \
        > "$results/cuda/release/$inst.sha256"
done
cp -r "$results/cuda/release" "$results/repeat/cuda/"
revolt_run() {
    local tree=$1 build=$2 folder=${3:-$results}
    JULIA_LOAD_PATH="@:$tree/$envdir:@stdlib" "${jl[@]}" \
        --project="$tree/$p/instruments" "$tree/$p/instruments/accelerator.jl" \
        cuda ../adaptive-optics-simulations "$folder" "$build"
}
revolt_run "$base" phase61
revolt_run "$PWD" phase62
revolt_run "$PWD" streams
revolt_run "$PWD" trace
revolt_run "$PWD" phase62 "$results/repeat"
revolt_run "$base" phase61 "$results/repeat"
"${jl[@]}" --project="$envdir" "$envdir/binning.jl"
"${jl[@]}" --project="$envdir" "$envdir/waits.jl" cuda "$results/waits"
"${jl[@]}" --project="$envdir" "$envdir/trace.jl" "$results/cupti"
python3 benchmarks/summarize_multirate_activity.py cuda "$results/activity" \
    "$results/cupti" "$results/cuda/trace"
```

Run [wait instrumentation](cuda/waits.jl) in a disposable process.
It specializes the captured science wait and counts polling, yields and
time spent waiting. The uninstrumented qualification driver provides
the latency comparison. For the allocation diagnostic, load
`placement.jl` with `cuda` as the first argument and run
`trajectory!(sim)` on `prepare_case(mode, 29)` for each of
`:device_overlap` and `:event`. On `sim.owner.plant` use
`probe_pending!` and `event_pair!` respectively. Warm five calls, profile
ten with `Profile.Allocs.@profile sample_rate=1.0`, then measure a
single unprofiled call with `@allocated`. The [CUDA review](../../../MULTIRATE_SIMULATION_DESIGN.md#phase-62-cuda-correctness-and-latency)
explains the first-use costs, sample counts and remaining limits.

### Compare against phase 6.2

Use revision `8448148e` for the historical protocol below. For the
current campaign driver, follow [the phase 6.4 protocol](#compare-against-phase-63).

Use a separate process per scenario on an idle CUDA device. The scripts
expect the pinned fixtures, the same numerical environment and a trusted
single-writer cache. A miss can run several complete trajectories. Keep
the cache between restarts and use a new results directory for every run.
The main package never starts a search. This experiment keeps the full
camera, 277 commands, noise, feedback and all 200 exposures.

Run from the repository root on rtc. Resolve the two trees with the same
dependencies except AOS and check both environment listings. The control
uses the 6.2 plant and controller with a shared measurement wrapper.

```bash
p=examples/integrations/multirate
base=$(mktemp -d)
results=$(mktemp -d)
root=$(realpath ../adaptive-optics-simulations)
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
jl=(taskset --cpu-list 8,10,12,14 julia --startup-file=no --threads=4,0 --gcthreads=1)
git archive 727378f1 Project.toml src ext data/generated examples/integrations | tar -x -C "$base"
for part in cuda instruments; do
    "${jl[@]}" --project="$base/$p/$part" -e 'using Pkg; Pkg.instantiate(); Pkg.status()'
    cp -n "$base/$p/$part/Manifest.toml" "$p/$part/"
    "${jl[@]}" --project="$p/$part" -e 'using Pkg; Pkg.resolve(); Pkg.instantiate(); Pkg.status()'
done
cp "$p/decision_cache.jl" "$base/$p/"
cp "$p/instruments/"{cuda_reuse,cuda_strategies,device_history}.jl "$base/$p/instruments/"
sed -i 's/^main(ARGS)$/abspath(PROGRAM_FILE) == (@__FILE__) \&\& main(ARGS)/' "$base/$p/instruments/accelerator.jl"
refs=$results/references
mkdir "$refs"
ref=benchmarks/results/platform/2026-12-24-cuda-qualification/phase62/runs.csv
for name in revolt-classic revolt-copper; do
    awk -F, -v name="$name" '$1==name && $2=="whole" && $3==0 {printf "%s",$4}' "$ref" \
        > "$refs/$name.sha256"
done
```

The references apply only to the qualified platform. On another platform
first run the archived `accelerator.jl` in `release` mode and check its
products. No other CUDA workloads should be active during a measurement.
The staged two-rate fixture accepts an expected trajectory count. It
measures 100 resets per attempt regardless of that count. In the second
process change the horizon while preserving the calibration and serial
products, then try an empty cache in that same process.

```bash
"${jl[@]}" --project="$p/cuda" "$p/cuda/staged.jl" cuda \
    "$results/miss" "$results/resident-cache" 20000
"${jl[@]}" --project="$p/cuda" -e '
    include(popfirst!(ARGS))
    staged(ARGS)
    backend, folder, cache, _ = ARGS
    staged((backend, folder * "-short", cache, "20"))
    staged((backend, folder * "-retune", cache, "20001"))
    staged((backend, folder * "-empty", cache * "-empty", "20000"))
' "$p/cuda/staged.jl" cuda "$results/restart" "$results/resident-cache" 20000
```

The [layout sweep](instruments/cuda_strategies.jl) retains the first
differing product and exposure. The [native callback check](cuda/native_mask.jl)
also compares photon rates and records CUPTI activity. Run each separately
from the [unprofiled measurements](instruments/cuda_reuse.jl).

```bash
run_instrument() {
    local tree=$1 driver=$2
    shift 2
    JULIA_LOAD_PATH="@:$tree/$p/cuda:@stdlib" "${jl[@]}" \
        --project="$tree/$p/instruments" "$tree/$p/$driver.jl" cuda "$root" "$@"
}
run_instrument "$PWD" instruments/cuda_strategies "$results/screen" "$refs"
for scenario in fresh-copper fresh-classic control-classic control-copper hit-classic hit-copper; do
    tree=$PWD
    build=candidate
    if [[ $scenario == control-* ]]; then
        tree=$base
        build=control
    fi
    run_instrument "$tree" instruments/cuda_reuse "revolt-${scenario#*-}" \
        "$results/$scenario" "$results/revolt-cache" "$refs" "$build"
done
run_instrument "$PWD" cuda/native_mask "$results/trace" "$refs"
python3 benchmarks/summarize_multirate_activity.py cuda "$results/activity" "$results/trace"
```

To test application precompilation, set the local preference in a disposable
checkout. The workload exercises both host controllers without opening a
CUDA context. Measure the import separately. The ordinary script and the
application can use the same placement record. For a separate experiment
allow up to 192 MiB per process for a private copy of a verified history.
On a fresh process the initial comparison always uses SHA-256. A zero or
insufficient retention budget keeps that verifier throughout.

```bash
"${jl[@]}" --project="$p/instruments" -e '
    using Preferences
    set_preferences!(Base.active_project(), "REVOLTReplay",
        "device_workload_root"=>ARGS[1]; force=true)' "$root"
time "${jl[@]}" --project="$p/instruments" -e 'using REVOLTReplay'
(
    export REVOLT_DEVICE_APPLICATION=package
    for name in copper classic; do
        run_instrument "$PWD" instruments/cuda_reuse "revolt-$name" \
            "$results/app-$name" "$results/revolt-cache" "$refs" candidate
    done
    export REVOLT_DEVICE_REFERENCE_BYTES=201326592
    for scenario in fresh-copper fresh-classic hit-classic hit-copper; do
        run_instrument "$PWD" instruments/cuda_reuse "revolt-${scenario#*-}" \
            "$results/bytes-$scenario" "$results/bytes-cache" "$refs" candidate
    done
)
```

See the [phase 6.3 results and review](../../../MULTIRATE_SIMULATION_DESIGN.md#phase-63-cuda-placement-reuse-and-native-modulation)
for timing boundaries, exactness checks and limits.

### Compare against phase 6.3

Use two disposable trees on rtc and an unused result directory. Run
one process at a time on an idle GPU. Start with the variables, thread
settings, environment resolution and `refs` extraction from
[the previous comparison](#compare-against-phase-62). Change the
archive revision to `8448148e`. **Skip all source copies and sed edits**.
Keep each tree's own driver. Copy the two resolved manifests only to
initialize the candidate dependencies. Inspect the versions after
resolution. Keep manifests, local preferences and images out of git.
Use `adaptive-optics-simulations` at `c9add750`. The reference digests
belong to this platform and these exact input files.

```bash
export REVOLT_DEVICE_APPLICATION=package REVOLT_DEVICE_REFERENCE_BYTES=201326592
export REVOLT_EXPECTED_LOOPS=1000
for tree in "$base" "$PWD"; do
    "${jl[@]}" --project="$tree/$p/instruments" -e '
        using Preferences
        set_preferences!(Base.active_project(), "REVOLTReplay",
            "device_workload_root"=>ARGS[1]; force=true)' "$root"
    time "${jl[@]}" --project="$tree/$p/instruments" -e 'using REVOLTReplay'
    JULIA_LOAD_PATH="@:$tree/$p/cuda:@stdlib" "${jl[@]}" \
        --project="$tree/$p/instruments" -e '
            using REVOLTReplay, CUDA
            @assert REVOLTReplay.DEVICE_ROOT == ARGS[1] && CUDA.functional()' "$root"
done
function measure_revolt() {
    local tree=$1 series=$2 scenario=$3
    shift 3
    test -z "$(nvidia-smi --query-compute-apps=pid --format=csv,noheader)" || return 1
    JULIA_LOAD_PATH="@:$tree/$p/cuda:@stdlib" "${jl[@]}" "$@" \
        --project="$tree/$p/instruments" "$tree/$p/instruments/cuda_reuse.jl" \
        cuda "$root" "revolt-${scenario#*-}" "$results/$series/$scenario" \
        "$results/$series-cache" "$refs" candidate
}
for scenario in fresh-classic fresh-copper hit-copper hit-classic; do
    measure_revolt "$base" phase63 "$scenario"
    measure_revolt "$PWD" phase64 "$scenario"
done
REVOLT_EXPECTED_LOOPS=1 measure_revolt "$PWD" short short-copper
```

Each process records a new preparation, three resets, a second
lookup and fresh preparation, then three further resets. Expected loops
is the campaign length used to price a search. Below 120, a cold cache
runs whole capture. An existing verified optimization can still be used.
A short invocation without a prior decision never saves a performance
claim. Phase 6.3 ignores the horizon. Use a local single-writer cache.
Compare `since_entry_s` for process restarts and `total_ns` for the second
lookup through verification. Neither counts the subsequent three resets.
Use `runs.csv` for preparation, validation, peak device pool and reuse.
Only `prefix.csv` has partial trajectories.

If Classic frame times diverge, run the
[stage diagnostic](cuda/classic_latency.jl) in a separate Julia process
on each installation after qualifying the ordinary replay. Use the
package settings above and a new output directory for each process.

```bash
JULIA_LOAD_PATH="@:$PWD/$p/cuda:@stdlib" "${jl[@]}" --project="$p/instruments" \
    "$p/cuda/classic_latency.jl" cuda "$root" "$results/diagnostic-a" "$refs"
python3 benchmarks/summarize_multirate_activity.py cuda "$results/activity" \
    "$results/diagnostic-a"
```

`passes.csv` alternates ordinary and instrumented full histories. Exclude
trial zero and the final trace from timing comparisons. `stages.csv`
records host elapsed time per frame. Submission ends at the graph ticket,
and the wait includes completion. The control interval includes converting
detector samples to UInt16, running the CPU controller and returning its
command. The last pass records CUPTI activity over frames 9–20 and checks
the full history again. Compare device intervals separately from host waits.

To distinguish Julia first use from a warm search, use fresh caches
within one process. Only `search_ns` is relative to the current search.
`since_entry_s` is cumulative in this diagnostic. For the separate
two-rate fixture use a different horizon in the second call to force
a fresh search with the serial reference already cached.

```bash
JULIA_LOAD_PATH="@:$PWD/$p/cuda:@stdlib" "${jl[@]}" --project="$p/instruments" -e '
    include(popfirst!(ARGS))
    backend, root, dir, refs = ARGS
    for n in ("copper", "classic"), pass in ("first", "second")
        begin_pool!()
        @assert REVOLTReplay.DEVICE_ROOT == root
        key = pass * "-" * n
        instrument_reuse((backend, root, "revolt-" * n, joinpath(dir, key),
            joinpath(dir * "-cache", key), refs, "candidate"))
    end' "$p/instruments/cuda_reuse.jl" cuda "$root" "$results/retune" "$refs"
"${jl[@]}" --project="$p/cuda" -e '
    include(popfirst!(ARGS))
    backend, dir = ARGS
    cache = dir * "-cache"
    staged((backend, joinpath(dir, "fresh"), cache, "20000"))
    staged((backend, joinpath(dir, "warm"), cache, "20001"))
    ' "$p/cuda/staged.jl" cuda "$results/resident"
```

Collect the optional compilation trace and CUPTI profile in their own
processes. To include the cuFFTDx probe, set `REVOLT_MATHDX=1` and
append a separate project containing MathDx 0.1.2 before `@stdlib` in
the load path for `endpoints.jl` only.

```bash
export JULIA_LOAD_PATH="@:$PWD/$p/cuda:@stdlib"
"${jl[@]}" --project="$p/instruments" --trace-compile="$results/trace.jl" \
    --trace-compile-timing "$p/cuda/startup.jl" cuda "$root" "$results/startup" "$refs"
for script in endpoints native_mask; do
    "${jl[@]}" --project="$p/instruments" "$p/cuda/$script.jl" cuda \
        "$root" "$results/$script" "$refs"
done
python3 benchmarks/summarize_multirate_activity.py cuda "$results/activity" "$results/native_mask"
unset JULIA_LOAD_PATH
"${jl[@]}" --project="$p/cuda" "$p/placement_gate.jl" cuda "$results/gate" 40
```

Run `placement_gate.jl amdgpu "$results/portability" 20` in the AMDGPU
project on the portability host. Choose cores within inherited affinity.
Inspect **all** rows of `checks.csv`. The driver preserves failed
performance predictions for analysis. A successful exit alone does
not establish gate C. Invalid physics, resets or memory use abort.

For an optional native host sysimage, use a trusted local trace from the
same checkout. Keep the application, extension versions, preferences,
CPU and Julia build fixed. The image embeds REVOLTReplay. Allow CUDA
to load its device extensions at runtime. A combined image failed to
load on rtc because it referenced a device-only symbol. Rebuild after a
change even if the runtime project still resolves. Charge image build,
size and first CUDA package compilation separately. Compare against the
same selected strategy in fresh processes.

```bash
"${jl[@]}" --project="$results/compiler" -e '
    using Pkg; Pkg.add(PackageSpec(name="PackageCompiler", version=v"2.4.7"))'
"${jl[@]}" --project="$results/build" -e '
    using Pkg
    Pkg.develop([PackageSpec(path=pwd()), PackageSpec(path=abspath(ARGS[1]))])
    Pkg.add([PackageSpec(name="CUDA", version=v"6.6.0"), PackageSpec(name="Preferences")])
    using Preferences
    set_preferences!(Base.active_project(), "REVOLTReplay",
        "device_workload_root"=>ARGS[2]; force=true)' "$p/instruments" "$root"
JULIA_IMAGE_THREADS=3 "${jl[@]}" --project="$results/compiler" \
    "$p/instruments/build_image.jl" "$results/build" "$results/trace.jl" "$results/revolt.so"
JULIA_LOAD_PATH="@:$PWD/$p/cuda:@stdlib" "${jl[@]}" --project="$p/instruments" \
    -J"$results/revolt.so" -e 'using REVOLTReplay, CUDA; @assert CUDA.functional()'
for name in classic copper; do
    measure_revolt "$PWD" phase64 "image-$name" -J"$results/revolt.so"
done
```

See the [phase 6.4 measurements and gate review](../../../MULTIRATE_SIMULATION_DESIGN.md#phase-64-cuda-startup-and-heterogeneous-placement)
for the platform, rejected layouts and the scope of reuse.

### Compare against phase 6.4

Use the [two-tree instructions](#compare-against-phase-63) with baseline
`dd58ff85` and the phase 6.5 application. Keep each tree's driver. Use
a separate cache for each revision and fixed compiler configuration.
Build both application caches first. Run the following instead of the
old measurement loop. Repeat the two-search retuning block in each
tree with separate output and cache directories.

```bash
for scenario in fresh-classic fresh-copper hit-copper hit-classic; do
    measure_revolt "$base" phase64 "$scenario"
done
for scenario in fresh-copper fresh-classic hit-classic hit-copper; do
    measure_revolt "$PWD" phase65 "$scenario"
done
REVOLT_EXPECTED_LOOPS=1 measure_revolt "$PWD" phase65 short-copper
REVOLT_EXPECTED_LOOPS=1 measure_revolt "$PWD" unprimed short-classic
```

A hit rechecks the pinned inputs, device, source and stored data, then
prepares and verifies a new owner. To resample a profile in its saved
order, set `REVOLT_REFRESH_PROFILE=1` on a long campaign. The first
attempt searches and the second tests reuse. To amortize setup across
additional groups in one task, keep the verified `DeviceSession` alive
and call `replay_campaign!` with the same history check. Each submitted
loop must reset, replay and verify all 200 frames. Close on exit. The
driver logs group timing as individual resets in `runs.csv`.

For the host image use the same trusted trace, tool project and image
command as above. A second identical build validates the local record
and image bytes. Use a new output path if they change. Keep the pinned
fixtures, environment stack and installed dependencies immutable. Only
AOS and the application may be local path dependencies. Rebuild after
any change outside those source trees, including inherited preferences.
Record a second trace with `-J"$results/revolt.so"` and a new destination.
For the fixed-policy startup experiment, deliberately keep the original
decision directory when changing the image or optimization level.

```bash
for name in classic copper; do
    measure_revolt "$PWD" phase65 "image-$name" -J"$results/revolt.so"
done
for name in copper classic; do
    measure_revolt "$PWD" phase65 "light-$name" -J"$results/revolt.so" -O1
done
```

### Compare against phase 6.5

Follow the [two-tree setup](#compare-against-phase-63) with
`e82f510c` as the baseline and the phase 6.6 checkout as candidate.
Use the same pinned instrument checkout, package mode, hardware, thread
settings, pinned reference digests and 192 MiB verifier limit. Prime
each tree's application immediately before its runs. Use the default
Julia optimization and package cache. Use a new results directory and
start both decision caches empty. Check for other CUDA jobs before and
during each process.

```bash
export REVOLT_EXPECTED_LOOPS=1000
for scenario in fresh-classic fresh-copper hit-copper hit-classic; do
    measure_revolt "$base" phase65 "$scenario"
done
for scenario in fresh-copper fresh-classic hit-classic hit-copper; do
    measure_revolt "$PWD" phase66 "$scenario"
done
for name in classic copper; do
    REVOLT_EXPECTED_LOOPS=1 measure_revolt "$PWD" phase65 "upgrade-$name"
done
```

The last two runs use the candidate application with the original
baseline decision directory. Both should hit the paid profile if
the pinned files, exact dependencies and device settings still match.
Compare each complete history with the pinned reference. Use
`sessions.csv` for startup and search time, `runs.csv` for preparation,
execution and verification, and `frames.csv` for frame quantiles.
The second lookup in each process builds a fresh owner. The three
resets after each selection reuse that owner.

### Compare against phase 6.6

Follow the [phase 6.5 comparison](#compare-against-phase-65) with
`388ed855` as base and the phase 6.7 checkout as candidate. Give
each revision a fresh decision directory. Run the same script in
each tree, with the placement workload disabled. The 6.7 import in
`placement.jl` changes the conservative source fingerprint used for
instrument profiles and host images. Rebuild an optional image before
using it. A one-loop request with a 6.6 decision directory should
take the short whole-capture path in 6.7. Verify this separately from
restart hits within each revision.

### Placement holdouts

[The offline planner](placement/Placement.jl) consumes ordered,
prepared regions and reports assignments, resource requirements and
admission reasons. It has no execution hooks. The 22 cases cover nine
grids on each of two science paths, two camera and two wavefront-sensor
configurations. Each tests an exact-fit and a one-byte-short transfer
budget. Use new destinations. The fourth argument repeats the matrix
with new owners in the same process.

Run the combined audit without a persistent cache on either backend.
Substitute the local machine's CPU affinity for AMDGPU.

```bash
julia --startup-file=no "$p/placement/runtests.jl"
"${jl[@]}" --project="$p/cuda" "$p/placement/gate_d.jl" cuda "$results/gate" 40 "$results/repeat"
"${jl[@]}" --heap-size-hint=1G --project="$p/amdgpu" "$p/placement/gate_d.jl" amdgpu "$results/portability" 20
```

On a shared single-GPU CUDA host, substitute
[`placement/idle_cuda.jl`](placement/idle_cuda.jl) for `placement/gate_d.jl`.
Start with an idle device. The helper requires `sh` and `nvidia-smi`.
It samples other compute PIDs once per second in a separate process,
discards an interrupted case before publishing its profile, then
repeats it. It does not reserve the GPU or stop other processes.
Its waits are included in matrix time.

### Matched placement processes

For the CUDA timing comparison, prepare the standalone host workload
once. Keep the application and measurement host fixed. Run one
process at a time with an idle GPU and external polling for other
compute PIDs. Record clocks and load. Reject interrupted runs and
roll back their probe directory using an independent disposable copy.
Use a fresh, trusted, single-writer directory for each campaign.

```bash
(
    set -e
    w=$p/placement/compiled
    "${jl[@]}" --project="$w" -e 'using Pkg; Pkg.instantiate(;allow_autoprecomp=false)'
    time "${jl[@]}" --project="$w" -e 'using PlacementWorkload'
    time "${jl[@]}" --project="$w" -e 'using PlacementWorkload'
    export AOS_PLACEMENT_WORKLOAD=1 AOS_GATE_CACHE="$results/profiles"
    for trial in 1 2 3; do
        export AOS_GATE_ROTATION=$((7 * (trial - 1)))
        runs=(oracle plan)
        if (( trial == 2 )); then runs=(plan oracle); fi
        for role in "${runs[@]}"; do
            test -z "$(nvidia-smi --query-compute-apps=pid --format=csv,noheader)"
            out=$results/$role$trial
            AOS_GATE_RUN=$role "${jl[@]}" --project="$w" "$p/placement/gate_d.jl" \
                cuda "$out" 40 "$out-warm"
        done
        for suffix in "" "-warm"; do
            python3 benchmarks/audit_placement.py "$results/plan$trial$suffix" \
                "$results/oracle$trial$suffix" "$results/audit$trial$suffix"
        done
    done
)
```

The cache is optional and limited to the CUDA fixture. A hit loads
relative costs, dispersion and peak storage. It cannot bypass a fresh
control and independent qualification. Rebuild the campaign after a
change to local path dependencies, hardware or compiler settings.
`costs.csv` records evidence used on hits as well as misses.
`calibration.csv` separates the initial trajectory, bounded warmup
and the 20 independent seed-17 measurements. Misses also require
nine alternating prefix blocks or isolated reader and transfer probes.

Compare `matrix.csv` across matched processes. It charges physical
calibration, compilation within the matrix, profiles, setup, reset,
checks and reporting. Record build, imports and process lifetime
separately. Inspect `selection.csv` for control stabilization,
eligibility, confirmation and cost breakdown. The shortlist uses
the union of the control and selected alternatives across both cuts.
Inspect the offline `checks.csv` and `coverage.csv` for ranking,
regret, promotion, accuracy and pruning. A successful script exit
means the audit completed. All cases must pass for qualification.
The [phase 6.6 comparison](../../../benchmarks/compare_shape_calibration.py)
applies to the original archived format only.

### Capture a warmed HIP trace

Use the same ROCm installation as AMDGPU. With the artifact runtime and
`envdir` set as above, run the following from the repository root.

```sh
rocm=$(julia --startup-file=no --project="$envdir" -e 'using AMDGPU; print(AMDGPU.ROCm_Runtime.artifact_dir)')
trace=$(mktemp -d)
JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  LD_PRELOAD="$rocm/lib/librocprofiler-sdk-roctx.so" \
  "$rocm/bin/rocprofv3" --hip-runtime-trace --marker-trace --memory-copy-trace \
    --kernel-trace -f csv -d "$trace" -o loop -- \
    julia --startup-file=no --project="$envdir" "$envdir/trace.jl"
```

Filter the HIP and kernel CSVs by start time inside the `multirate` marker in
`loop_marker_api_trace.csv`. Count `hipMemcpyWithStream`, `hipStreamSynchronize`,
`hipMallocFromPoolAsync` and `hipGraphLaunch` calls. The marker excludes
compilation, reconstruction and result comparisons. Use the unprofiled
benchmark above for elapsed time. Append `--placement` to the trace command
for the 128 × 128 cases with markers `serial`, `overlap` and `event`.
For a paired REVOLT trace, use the function and reference above after
recording these three markers.

```bash
revtrace=$(mktemp -d)
LD_PRELOAD="$rocm/lib/librocprofiler-sdk-roctx.so" revolt_run "$PWD" trace \
    "$rocm/bin/rocprofv3" --marker-trace --kernel-trace -f csv -d "$revtrace" -o loop --
python3 benchmarks/summarize_multirate_activity.py amdgpu "$results/activity" "$trace" "$revtrace"
```

### Capture a warmed CUDA trace

With the CUDA project active use the [CUPTI driver](cuda/trace.jl) in a
fresh process. Supply a new directory for the three activity reports.

```sh
julia --startup-file=no --threads=4,0 --gcthreads=1 --project="$p/cuda" \
    "$p/cuda/trace.jl" "$results/cupti"
```

The driver uses the same held-out 128 × 128 cases as the HIP trace.
For REVOLT use the function and reference above.

```bash
revolt_run "$PWD" trace
python3 benchmarks/summarize_multirate_activity.py cuda "$results/activity" \
    "$results/cupti" "$results/cuda/trace"
```

Both backends trace exposures 9–20 and check the full 200-exposure digest
in `trace/checks.csv`. Inspect this file before interpreting any speedup.
The Python script measures the union of kernel intervals on at least two
distinct streams. It excludes memory transfer records, API calls and
same-stream pairs. Kernel launches that implement a copy still count.
Inspect `durations.csv` for slowdowns inside intersecting intervals.
Names are abbreviated for display and grouping after interval analysis.
The pair counts and summed durations in `pairs.csv` can include more than
one pair at a time. Use `activity.csv` for the total concurrent duration.

## Captured clocks and a second topology

The [replay test](runtests.jl) records WFS close and mirror adoption times
inside a separate 50 µs reference loop. It replaces only those two clocks
with captured records and checks all 20 WFS frames, 19 adopted demands and
the integrated science image. The recorded provenance is a named tuple with
`port` (1 for WFS close, 2 for an effective command) and `sequence` (the
physical WFS acquisition). Only those two operations accept recorded clocks.
A missed first update makes acquisition 2 the first command record. The
scheduler still reports occurrence 1 for that event. The adapter checks the
port and physical identity before acting. Duplicate or stale commands stop
the run. At WFS close the detector publication and physical acquisition metadata
stay with the copied frame. At delivery the coordinator checks the physical
identity and shutter time against the scheduled window before staging it.

[Two cameras](two_cameras.jl) replaces the RTC and telescope with irregular
light steps and two independent global shutters. Each simultaneous close
runs both detector owners once. With the project active, run this after the
first example.

```julia
include("examples/integrations/multirate/two_cameras.jl")
pair = TwoCameras.prepare()
run_until!(pair, ModelTimestamp(1_000_000))
@show graph_step_sequence(pair.owner.fast.detector)  # 2
@show graph_step_sequence(pair.owner.slow.detector)  # 1
```

## Scope and checks

- The fixed topology uses an 8 × 8, 1 m pupil, 750 nm light, two seeded
  atmosphere layers and a linear tilt coordinate in metres of OPD at the
  positive pupil edge. The two noiseless unit-QE detectors integrate
  cell photon rates over half-open intervals. The WFS CCD's illustrative
  plate scale supplies metadata only.
- AOC computes a single-coordinate inverse from ±10 nm push-pull frames.
  FilterGraphs stages the transposed 4 × 4 image by acquisition identity.
  FGA forms I4Q, reconstructs the tilt and applies the example integral gain
  −0.4. This gain follows the existing S1 fixture. The example exercises
  timing and feedback with synthetic optics. Recheck stability and calibrate
  for actual instruments or different delays.
- The WFS integrates for its full period. Readout must be shorter than the
  period. The deadline after close must be positive and at most one period.
  The coordinator reserves two scheduled windows, one readout slot and one
  pending demand. Processing plus application delay, including worst-case
  source rounding, must fit within one period.
- `Limits` bounds the number and payload bytes of retained calendar entries
  and the available RTC windows. When the repeating cycle exceeds capacity,
  preparation tries the finite horizon. The byte limit covers operation,
  occurrence, entry, capture and finite boundary payload. Optical storage is
  fixed by the fixture.
- Tests compare both timing policies against a direct 50 µs loop with the same
  atmosphere and Pyramid operators, explicit mirror arithmetic, the S4 I4Q
  oracle and a direct Fourier sum. They also cover deadline ties, slot reuse,
  clock wrap across cycles, failures, replay and warmed allocations.

## Pre-integration CPU baseline, 2026-12-23

The prototype was developed on AOS main `8a6a9a53` in
`~/workspaces/codex/AdaptiveOpticsSim.jl`. Its source tree matches release
0.4.19. The design and the two benchmark directories recorded in its
[source baseline](../../../MULTIRATE_SIMULATION_DESIGN.md#source-baseline)
were present at entry.

All 511 fixture checks passed on Julia 1.13.5 for both AOS 0.4.19 with
Proper 0.4.8 and isolated upstream AOS `b7220692` with Proper `0f783e6d`.
Both used FilterGraphs 0.12.1, FGA 0.14.1, AdaptiveOpticsCalibration 0.18.9,
FixedSizeArrays 1.5.2 and KernelAbstractions 0.10.10. The release environment
also passed the AOS `algorithm-graphs` selector and the existing
`filter_graph_algorithms/runtests.jl` integration. Julia 1.10.14 LTS falls
outside the Julia 1.13 compatibility bounds.

On the local Ryzen 7 6800H with one Julia, BLAS and FFTW thread, each of
50 measured native trajectories allocated zero Julia heap bytes. After
compilation and one discarded repetition, time only `run_until!(sim, stop)`
with `@timed`, resetting before each 10 ms trajectory. The median was
201.5 µs, nearest-rank p95 207.1 µs and maximum 209.5 µs. The default calendar
held 162 entries. `Base.summarysize(sim)` reported 80,177 bytes, excluding
external resources such as FFT plan storage. One warmed preparation took
2.62 ms and cumulatively allocated 689,224 bytes. These are unpaced software
measurements on a shared host with synthetic 8 × 8 optics.

## Phase 4 CPU verification, 2026-12-23

The integration was first checked on AOS 0.4.19 with Proper 0.4.8. The
checkout then advanced to AOS main `9a0ef96a` (0.4.20) with the local
phase 4 changes and registered Proper 0.4.9. This combination passed
738 fixture assertions, including the two-camera case, both command policies,
failure and reset, captured replay and the Proper comparison. The separate
scheduler tests passed 252 assertions. The existing RTC fixture passed 482
assertions in the multi-rate project. The optional `test/proper/runtests.jl`
suite passed 6,509 assertions in an isolated copy of its test project with
local AOS, Proper 0.4.9, FFTW 1.10.0, FITSIO 0.17.5 and YAML 0.4.18.
The multi-rate project used Julia 1.13.5, the local AOS source,
FilterGraphs 0.12.1, FGA 0.14.1, Proper 0.4.9 and AOC 0.18.9. Run the tests
above, then substitute `examples/integrations/filter_graph_algorithms/runtests.jl`
or `examples/integrations/multirate/benchmark.jl` as the script.

[The benchmark](benchmark.jl) compares the native scheduler with a hand-written
loop calling the same handlers at the same instants. Both run the nominal
10 ms trajectory with seed 17, 8 × 8 optics, 40 atmosphere samples, 20 WFS
closes, 19 delivered and adopted updates, one pending readout and one science
read. Each trial alternates order for 1,000 pairs after warmup. Every pair
checks the final applied tilt, retained WFS frame and science image for exact
equality and checks the delivery and update counts. Timing includes synchronous
CPU completion and excludes reset, compilation and comparisons. There are no
device transfers or asynchronous submissions.

The shared Ryzen 7 6800H ran Linux 6.12.117 with inherited affinity to CPUs
0–15 and one Julia, BLAS and FFTW thread. No other test from this task ran
during measurement. Values below are nearest-rank microseconds per trajectory.
They describe unpaced single-caller execution with synthetic inputs.

| Trial | Path | Median | p95 | p99 | Maximum |
| --- | --- | ---: | ---: | ---: | ---: |
| 1 | Scheduled | 206.346 | 217.787 | 241.041 | 281.557 |
| 1 | Direct | 199.113 | 208.941 | 225.161 | 321.481 |
| 2 | Scheduled | 206.175 | 214.451 | 225.692 | 256.650 |
| 2 | Direct | 198.952 | 206.717 | 216.084 | 228.587 |
| 3 | Scheduled | 206.196 | 213.599 | 223.268 | 234.880 |
| 3 | Direct | 198.862 | 206.386 | 216.655 | 246.802 |

Median overhead was 3.63–3.69%. Both warmed allocation checks returned zero
Julia heap bytes per run. The calendar held 222 entries for 11 operations
in a 10 ms cycle with 3,904 payload bytes. `Base.summarysize` reported 80,457
bytes for the scheduled simulation and 76,361 for the direct owner, excluding
external resources such as FFT plans. Three warmed preparations took
1.74–2.84 ms and allocated 726,872 bytes each for the scheduled run, versus
1.56–1.98 ms and 651,336 bytes for the direct owner. `Sys.maxrss()` reached
1,061,367,808 bytes for the combined Julia process, including compilation,
both owners and resets. This process peak cannot be attributed to either
trajectory individually.
