# Separate static and drift recovery on CAL2

## Objective and inputs

Exploratory simulation on AdaptiveOpticsSim.jl main 7e23ca92 in
~/workspaces/codex/AdaptiveOpticsSim.jl. Existing REVIEW.md, fft-pairs
and propagation-traffic changes are unrelated. Use Julia 1.13.5, the
preceding app and amd environments, simulations 903a5b3 with local edits,
Proper 9df4ed4 and the same calibrated mirror columns. No deployed changes.

1. Use independent production GPI2 tracks 75 and 76 with 128 steps of
   settling followed by a continuous 200 ms each. Inject downstream with
   identical atmospheres in the two arms. Separate static (+0.10 and
   −0.10 nm on modes 1 and 29) and 5 Hz drift (−0.10 sin and +0.10 cos
   on 2 and 30). Assume current-pupil sensitivity as an optimistic
   diagnostic. Keep all four spatial directions in both estimators.
2. Fit equal-weight and inverse-variance least squares to the same data.
   Derive weights from the unperturbed expectation and account for both
   arms, dark and read variance and both SCC states. Compare 1,000 and
   4,000 e⁻ low flat peaks, flag clipping. Include clean, independent
   detector draws and nulls. These fluxes are assumed.
3. Integrate static coefficients over increasing prefixes up to 200 ms.
   For drift estimate both quadratures at the known frequency using
   trailing 20, 40 and 80 ms, scoring the value at readout. Keep later
   samples out of earlier estimates. Use 0.005 nm RMS as the target
   and compare with propagated covariance. Show any longer stationary
   forecasts separately from measured windows.
4. Compare identical reconstructions on CPU, CUDA and AMDGPU and check
   selected physical camera samples on all three. Record test results,
   compact tables and reproduction instructions here. Discard raw scratch.

After the first 200 ms track, add a conditional simulation to check
the long static forecasts independently. Use the weighted estimator,
same two flat peaks, 20, 200 and 2,000 seconds, eight new paired draws
per duration. Accumulate signal and dark charge before sampling and add
the summed read-noise variance. Verify single-read headroom before
ignoring clipping. These are repeated scenes with new detector noise,
not fresh long atmospheric sequences. No drift time extrapolation.

## Evidence ledger

All planned comparisons are complete. The [report](README.md) links
the 128 continuous-track cases and 24 conditional accumulated-count
cases per backend. All backends agreed on the recovery decisions. The
78 focused checks passed. The absolute photon rate, suitability of the
instantaneous sensitivity assumption and long-term stability remain
unverified. No production or RTC changes were made.
