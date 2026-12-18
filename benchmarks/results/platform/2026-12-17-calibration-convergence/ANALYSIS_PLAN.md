# CAL2 and SPIDERS calibration convergence

Exploratory simulation benchmarks on AOS main 51c4998d and simulation
checkout 63de4419. The checkout has unrelated changes. Keep the RTCs
and their calibration products unchanged. The starting AOS worktree
also had REVIEW.md edits and separate fft-pairs and propagation-traffic
experiments. Use the existing Julia 1.13.5 application project and
the recorded camera, mirror and calibration inputs.

1. Establish geometry, units, actuator constraints and selected pixels.
   Compare fresh normalized command projections and image derivatives
   against the archived eight-mode calibrations before interpreting a sweep.
2. Preserve those eight modes and grow the Fourier basis in nested pairs.
   Use both signs of the prescribed 2.5 nm and 1.25 nm probes, report
   the 5% derivative gate and relative 1e-4 singular-value cutoff. Inspect
   rank, condition, noise gain, held-out residual OPD and camera residuals.
   Test both low-order and broadband mixtures. A basis-limited signal
   must also be tested with unmodelled modes. Distinguish an observed
   plateau from a boundary optimum. Without a measured disturbance
   spectrum and noise budget there is no unique operational mode count.
3. Compare exact support, dense multiplication and iterative least squares
   at equal accuracy. Check storage and warmed latency and separate
   preparation cost from per-frame cost. Retain compact CSV evidence,
   input hashes and reproduction commands alongside the interpretation.

## Decision rule

Use nominal SPIDERS SCC and both nominal C-RED 2 CAL2 camera branches.
One cycle per pupil diameter is 0.5 cycles per pupil radius. Preserve the
first four frequency pairs and add integer pairs by increasing radius
(≥4 cycles/diameter for SPIDERS). Fit 8 through 160 modes initially.
Probe another 32 as nuisance inputs. Compare independent coefficients
with standard deviation proportional to f^(-11/6), equal energy per
mode, and a control with only the first eight modes excited. These
finite mirror-command ensembles are sensitivity tests. The first is
a power-law surrogate, not a measured atmospheric or residual spectrum.

Report the smallest tested fit within one percentage point of the best
remaining pupil RMS fraction at each noise setting, conditional on full
rank and the recipe gates. Include zero correction. If the best fit is
at the upper end, investigate a larger basis or report it as unresolved.
Use independent additive white measurement noise with per-pixel RMS
0%, 1% and 10% of branch signal RMS. Validate by replaying new mixed
commands through the nonlinear mirror and optics. Compare one static
correction and repeated corrections. Never infer dynamic loop stability
or absolute raw contrast from a static measurement.

## Follow-up decisions during the experiment

The three prescribed mixtures left the best SPIDERS response near the
end of the initial sweep. Extend the linear and recipe checks through
176 modes and add randomized in-band inputs of fixed physical pupil RMS.
Use 16 draws per size to locate the change in failure rate, 64 new draws
near the transition and 256 more at selected candidate sizes. Include
100, 104 and 116 for complete radial shells. These are exploratory
comparisons using common random numbers within each sample set.

CAL2 camera and pupil rankings disagreed on the first eight screens.
Check the same corrections on 24 later screens, report pupil error
separately and compare against the unrestricted least-squares projection
of those pupils onto the same measured modes. Also test LLOWFS-only
ownership and nuisance whitening without changing the deployed estimator.
The later screens extend a single trajectory. They do not support
independent-sample confidence intervals.

At 12 CAL2 modes the thresholded LLOWFS map retained about half of
its entries. Test common whole-pixel removal at the same energy budget.
Include the gather in the timing and report a prepacked input separately.
