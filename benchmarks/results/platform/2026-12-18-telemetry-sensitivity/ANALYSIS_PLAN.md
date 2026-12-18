# CAL2 response from GPI2 telemetry

Offline simulation on AOS main 3169e1a3 in ~/workspaces/codex/AdaptiveOpticsSim.jl.
Unrelated REVIEW.md, fft-pairs and propagation-traffic are unchanged.
Use the weighted study environments and calibrated maps, simulations
903a5b3 with local edits and Proper 9df4ed4. No RTC tuning or deployment.

1. Use the pre-integrator residual from normalized reconstruction pixels
   and the archived reference and reconstructor. Project it through the
   two calibrated mirror surfaces. Check sign, orientation, units and
   sample indexing. Fit one scalar gain per mirror to piston-removed
   simulated residuals on training seeds 77 and 78 only. Record raw,
   rescaled, delayed and zero estimates separately. Never use the held-out
   true pupil to update an estimate.
2. Test on independent seeds 79 and 80 with 128 settling steps, each
   followed by five continuous 20 ms cycles. Use the first and second
   halves of a 5 Hz period respectively. Do not bridge the seed boundary.
   Use separate 0.10 nm static and drifting signals. Retain native
   0.5 ms sampling and disjoint F/U pairs.
3. Compare the local derivatives obtained from telemetry against paired
   optical probes at the true state. Isolate errors in sensitivity from
   errors in the predicted reference image. Compare clean and noisy
   weighted static and trailing harmonic estimates, including zero
   injection. Require ≤0.005 nm RMS on the driven modes. Treat the
   current-frame telemetry and detector rate as optimistic assumptions.
4. Verify common reconstruction on CPU, CUDA and AMDGPU plus selected
   native optical inputs. Record compact results, source inputs and
   checks. Discard transient optical data. No hardware timing claim.
