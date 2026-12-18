# CAL2 atmospheric error floor

Start at AOS main bb17bc54 in ~/workspaces/codex/AdaptiveOpticsSim.jl with
simulations main a14fec3. REVIEW.md and the untracked fft-pairs and
propagation-traffic studies predate this experiment. No runtime,
deployment or bundle edits. Use Julia 1.13.5 with registered AOS 0.4.6,
AOC 0.18.2 and Proper 0.4.7. The 44 modal-study CAL2 inputs matched.

## Question and scope

How much false static OPD does the four-mode flat calibration report
with corrected GPI2 turbulence, zero downstream injection and no CAL2
detector noise? Use identical sample times across signs and chop states
as simulation controls. Compare ordinary flat subtraction with the
alternating-probe estimator. Keep the calibrated GPI2 detector noise,
feedback delay, saturation and 128-step settling period.

* Use fresh atmosphere seeds 89–92 and GPI2 detector seeds 1089–1092.
  Retain two 160 ms rotations of the four modes per seed, 0.5 ms steps.
  Hold one probe direction per 40 ms slot. Render both ±2.5 nm signs
  and zero command in all three optical arms on the same pupils.
* Vary the integrated exposure from 0.5 to 10 ms, fringe-to-unfringed
  start delay from simultaneous to 10 ms and sign separation from
  simultaneous to 30 ms where windows fit. Distinguish physically
  ordered reads from controls. Test both sign orders. Keep exposure
  counts fixed for the timing comparison. Also test filling each slot
  at the fastest back-to-back cadence for each exposure.
* Fit four static terms per rotation. Score the false LLOWFS mode 1 and
  SCC mode 29 in nm RMS, preserving signed estimates by seed. Report
  all four coordinates as diagnostics. Compare with 0.005 nm per
  sky. Separate timing leakage from the same-state residual. No
  training, gain changes or tuning on the scoring tracks. These are
  correlated samples with four independent seeds, not hardware limits.
* Check analytic timing, flat calibration, direct pixel reduction,
  independent residual tracks, native CPU/CUDA/AMDGPU optical samples
  and all projected estimates on each backend. Require captured GPU
  optics. Record compact CSVs and methods, remove transient images.
