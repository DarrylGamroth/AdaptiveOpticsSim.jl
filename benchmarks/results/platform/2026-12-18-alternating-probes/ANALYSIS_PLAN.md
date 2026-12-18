# Sequential CAL2 mirror probing

Start on AOS main bd003dd1 in ~/workspaces/codex/AdaptiveOpticsSim.jl.
REVIEW.md and untracked fft-pairs and propagation-traffic predate the work.
Use the calibrated bundle, simulation inputs and Julia projects from the
reference-history study. The CAL2 input hashes matched. No deployment.

* Use fresh GPI2 atmosphere seeds 87 and 88 and detector seeds 1087 and
  1088. After 128 settling steps, use 400 uninterrupted 0.5 ms samples
  per sky, one full 5 Hz period. Test zero injection, 0.10 nm static
  and 0.10 nm drift as separate experiments. No training on either sky.
* Alternate ±2.5 nm RMS in each of modes 1, 2, 29 and 30 in rotation.
  LLOWFS pairs adjacent 2 ms reads. SCC holds one sign throughout a 10 ms
  F and 10 ms U chop, then changes sign, yielding one derivative per 40 ms.
  Test both sign orders. These are separate downstream probe schedules,
  using the actual calibrated mirror maps with ideal settling and no
  disturbance to the GPI2 control loop.
* Compare the measured central differences to probing both signs at
  each identical atmospheric state. The latter is a simulation control.
  Calibrate the change in the probe response to each of four unknown
  aberrations on a flat with independent ±0.5 nm perturbations. Include
  the actual time variation of the injected signal within the chop.
  Use no true atmosphere for operational reference subtraction or weights.
* Check static prefixes and trailing drift fits with and without detector
  noise. Require ≤0.005 nm RMS per case, using zero injection as a gate.
  Separate response mismatch from leakage due to measurement times.
* Render the main sequence on captured CUDA graphs. Check representative
  native exposures on CPU and AMDGPU. Repeat the measurement reduction
  and reconstruction on CPU, CUDA and AMDGPU and compare against Float64.
