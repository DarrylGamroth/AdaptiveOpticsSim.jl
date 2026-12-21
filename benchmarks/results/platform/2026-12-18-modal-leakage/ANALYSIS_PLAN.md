# CAL2 modal leakage and optical mixing

Start from AdaptiveOpticsSim.jl main d40cd601 in
~/workspaces/codex/AdaptiveOpticsSim.jl, simulations main a14fec3.
REVIEW.md and the fft-pairs and propagation-traffic studies predate this work.
Reuse the [floor study environment](../2026-12-18-atmospheric-floor/amd/Project.toml),
its registered packages and verified command bundle. Run on CPU and Radeon.
No CUDA execution, deployment edits or new package API.

## Question

Which part of the ordinary matched-state false signal comes from residual
OPD in the four mirror modes, from its orthogonal complement alone and
from nonlinear interaction? Hold the flat, estimator, weighting, signs and
atmosphere fixed across the three evaluations. No probes, CAL2 detector
draws or injected science aberration. Include the upstream closed loop.

## Experiment

1. Regenerate seeds 89–92 on AMDGPU with 128 settling steps and two 160 ms
   windows of 320 steps each. Compare with the earlier pupil diagnostics.
   Do not assume trajectories are bitwise identical across backends.
2. For each instantaneous wavefront fit modes 1, 2, 29 and 30 on the
   piston-removed illuminated pupil by Float64 QR. Replay the fitted field,
   the remainder and the original separately. Check reconstruction and
   orthogonality before and after conversion to the graph input type.
3. Render simultaneous LLOWFS and both SCC arms. Apply the same weighted
   four-mode linear inverse to the three changes from flat and their
   inclusion-exclusion difference. Preserve signed terms. Score LLOWFS
   mode 1 and SCC mode 29, including cancellation between terms.
4. Start with 16 evenly spaced instantaneous samples per window, verify
   sampling sensitivity using alternate halves and compare against
   propagating the mean OPD of all 320 steps. Increase sampling if
   needed to distinguish the leading terms. This is a diagnostic of
   matched optical states, not a new sweep of read schedules.
5. Check analytic linear and nonlinear fixtures, flat injection, native
   CPU triplets from all eight windows, full common-image projections on
   CPU and AMDGPU, intensity and flux errors and GPU capture. Compare RMS
   over windows and per sky with the earlier study. Retain CSVs and
   scripts, discard temporary tracks and images. Do not infer hardware
   performance or a new controller from four skies.
