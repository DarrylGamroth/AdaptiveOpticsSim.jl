# Representative calibration study

Starting from local main 51c4998d in ~/workspaces/codex/AdaptiveOpticsSim.jl
with REVIEW.md edits and untracked fft-pairs, propagation-traffic and
calibration-convergence studies. Use the sibling simulations checkout
63de441 with local work, and the existing Julia 1.13.5 CPU/CUDA and AMD
application environments. Keep original measurements and RTCs intact.

1. Read the masked SPIDERS responses and bases. Compare the archived
   reconstructor with a direct spectral Tikhonov reconstruction using
   the archived mask and regularization scale. Check representation,
   rank, branch response and cross-talk before and after resolving
   ownership. Round-trip any generated packed transport separately.
2. Use measured GPI2 tweeter response over the declared pupil. Reserve
   28 smooth low orders and evaluate SCC prefixes 128, 256, 512, 1024
   through the independent command limit, bounded by 1532. Separate
   command capacity from optical rank and retained directions. Test
   held-out recovery, aliasing, independent small and full probes,
   images and flux. Use the 5% recipe tolerance. Reject failed fits.
3. Compare corrections over time on corrected GPI2 residuals and on the
   SPIDERS measured operator. Identify control, delay, noise, static
   bias and input assumptions. Report wavefront and image metrics
   separately. Compare the same inputs and prepared maps on CPU,
   CUDA and AMDGPU using backend-independent equations.
4. Measure warmed dense and iterative application and storage at
   representative dimensions. Require comparable accuracy and report
   any solver budget exhaustion. No real-time or hardware qualification.

Keep reproducible scripts and compact outputs. Large response arrays,
fits and generated fixtures are local scratch. Require a matched
simulation/controller validation before replacing any frozen bundle.
