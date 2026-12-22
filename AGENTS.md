# LLM Agent Instructions for AdaptiveOpticsSim.jl
#
# Project name: AdaptiveOpticsSim.jl, an independent Julia adaptive-optics
# plant simulator. Mention OOPAO only at explicit external-validation or
# tutorial-provenance boundaries; it does not constrain AOS architecture or APIs.
#
# Core design principles:
# - Use multiple dispatch + traits; avoid OO-style inheritance patterns.
# - Prefer dispatch/traits or small helper functions over `isa` checks in package code.
# - Separate params (immutable structs) from state (mutable structs).
# - Use `Plan` only for a run-immutable numerical or physical execution
#   contract. Keep persistent scientific state, replaceable scratch, caller-
#   visible products, and exact input/output/context bindings in separate
#   owners.
# - Use explicit `!`-mutating functions for hot paths.
# - Preallocate workspaces; avoid allocations in inner loops.
# - Do not use `Memory` directly in package or extension implementation.
#   Use FixedSizeArrays.jl's `FixedSizeArray` with a concrete element type for
#   homogeneous armed host storage; a `Vector` may be a cold builder but must be
#   sealed before execution. Use tuples, concrete unions, family-grouped
#   owners, or purpose-built owners for bounded heterogeneity.
# - Do not store `Any` in a struct field or collection element type. Do not
#   return `Any` from preparation into execution ownership. Unconstrained
#   `::Any`, `<:Any`, or `Vararg{Any}` method signatures are dispatch wildcards,
#   not stored representations, and should be judged separately.
# - Do not store abstract element types or uninstantiated parametric families in
#   hot-path registries. A container change does not repair type erasure; use a
#   concrete owner or an explicit function barrier.
# - Keep core free of hard-coded file formats (no baked-in FITS).
# - Prefer structured errors (custom exception types) over print-and-return.
# - Use Logging.jl for diagnostics; avoid logging inside hot loops.
# - Prefer Plots.jl for visualization; keep plotting optional.
# - Favor idiomatic Julia patterns in API design and implementation.
# - Follow SciML style conventions: https://docs.sciml.ai/SciMLStyle/stable/
# - Use lower-case directory names; Julia type names may use CamelCase, but
#   source tree directories should stay lower-case for portability and clarity.
# - This package is undergoing a breaking refactor. Remove superseded APIs and
#   update callers directly; do not add deprecated aliases, synthetic property
#   forwarding, state views, or compatibility adapters unless the user
#   explicitly requests a compatibility surface.
# - Keep the root export surface for routine cross-domain workflows and
#   canonical domain modules. Dense domain APIs belong to their real owner
#   module: export routine vocabulary there, mark stable advanced seams
#   `public`, and leave implementation details unmarked.
#
# Julia interfaces and naming
# - Follow SciMLStyle for new interfaces. Use snake_case for functions,
#   including factories, CamelCase for types and modules, and Abstract as the
#   prefix for abstract types. Keep public identifiers ASCII. Use the existing
#   single leading underscore for private helpers where a marker is useful.
# - Give a generic function one scientific meaning. Dispatch on concrete
#   models, products and destinations. Use traits for independent capabilities
#   and document exactly what they guarantee. Prefer instances for policies.
# - Preserve units, branch counts, synchronization and ownership distinctions.
#   Favor descriptive words and established scientific abbreviations. Avoid
#   repeating names already supplied by an argument type or a qualified module.
#   Check new exports for conflicts with Base and the other domain modules.
# - Put callbacks first to support do blocks, then any IO argument, then
#   mutated destinations before inputs. Mark mutating calls with !. Document
#   any temporary mutation and what is restored on success and failure.
# - Constructors allocate initialized optical products or explicitly bind
#   supplied storage. Accessors return existing objects. Use prepare_* for
#   reusable execution and keep private, fully overwritten scratch separate.
# - Update callers, guides, examples, benchmarks and test/reviewed_supported_api.jl
#   with public API changes. Keep behavioral fixes in separate commits from
#   breaking interface migrations. Preserve external schemas unless requested.
#
# Agent reasoning budget:
# - Reserve `max` reasoning for architecture, planning, cross-cutting design
#   decisions, and difficult gate or final reviews. Do not spend `max`
#   reasoning on routine implementation, test execution, CI monitoring, or
#   mechanical documentation changes.
# - When parallel agents are authorized, the coordinating agent may remain at
#   `max` while it delegates concrete, bounded implementation work at `high` by
#   default. Use `xhigh` only for unusually subtle numerical, concurrency,
#   inference, or zero-allocation work.
# - Use a smaller context fork for bounded workers when they do not need the
#   full conversation. Keep planning and acceptance decisions with the
#   coordinating agent.
#
# Parallelism:
# - Focus on coarse-grained parallelism (sources, time steps, sweeps).
# - Avoid nested parallelism and thread oversubscription.
# - Deterministic mode should pin thread counts to 1.
#
# GPU readiness:
# - Parametrize structs by numeric type and array backend.
# - Avoid scalar indexing on GPU; minimize host-device transfers.
# - Use AbstractFFTs for FFT portability and KernelAbstractions for kernels.
# - Keep scientific operations composable. Share equations and select concrete
#   execution strategies during preparation from product and backend needs.
#   Keep instrument names out of dispatch and tuning rules.
# - Before changing performance defaults, profile the operator and verify the
#   effect in paired graph replays. See docs/extension-guide.md under
#   "Choosing an execution strategy" and "Using profiles to choose defaults".
#
# Determinism and validation:
# - Centralize RNG state in an explicit single-writer state or prepared owner;
#   fixed seeds for reproducibility. Do not classify an evolving RNG as
#   replaceable workspace scratch.
# - Compare outputs against cited external reference datasets, including OOPAO
#   datasets when used, within tolerance.
# - Identify a plausible defect each numerical regression would catch. Keep
#   expected values independent of the result under test. If implementations
#   share output storage, save the reference and poison the destination before
#   each full overwrite. Check a missing write or perturbed result when practical.
#
# Validation and GitHub Actions cost:
# - Validate locally first. Use the local CPU, AMDGPU, and CUDA host, and
#   `ssh raspberrypi` for Linux aarch64 validation when those targets are
#   relevant and available.
# - Run the smallest selector that covers the changed ownership and dependency
#   surface. Run the complete suite locally only for cross-cutting changes or a
#   final release/milestone gate.
# - Do not push commits merely to exercise GitHub Actions, and do not rerun an
#   unchanged failed workflow as a debugging strategy. Reproduce and repair
#   locally before publishing a new exact head.
# - Keep scheduled exhaustive GitHub workflows disabled. GitHub-hosted
#   platform, coverage, and full-composition matrices are manual final gates,
#   not per-commit or nightly development loops.
# - Use at most one justified exact-head GitHub validation run for a PR after
#   local review. Additional billed runs require a concrete platform-only
#   question that cannot be answered on the available local targets.
# - Record local commands, target versions, and results in the PR so local
#   evidence remains reviewable when GitHub Actions is intentionally not run.
#
# Dependencies:
# - Keep core dependencies minimal.
# - Optional features (I/O helpers, ModelingToolkit control, plotting extras)
#   should be in extension modules or separate packages.
#
# Documentation:
# - Keep docs/ intentionally small and navigable.
# - Prefer updating an existing maintained guide over adding a new document.
# - Do not add one-off plan, audit, triage, or inventory documents under docs/.
# - Use PR descriptions, issues, or git history for temporary planning records.
#
# Terminology:
# - Use the canonical scientific and API terms in docs/glossary.md.
# - Plane names describe optical location; product names describe quantities.
# - Define new public scientific terms in the glossary before adding APIs.
#
# Tutorials:
# - Maintain Julia tutorials; cite an OOPAO source tutorial only in an explicit
#   tutorial-provenance mapping.
# - Use deterministic inputs for reference comparisons where possible.

# Reference docs:
# - docs/documentation-map.md
# - docs/glossary.md
# - docs/extension-guide.md
# - docs/julia-tutorial-mappings.md
# - docs/roadmap.md
# - docs/model-validity-matrix.md
# - docs/supported-production-surfaces.md
# - docs/deterministic-simulation.md

# Calibration through AdaptiveOpticsCalibration (AOC)
# - Keep the physical influence geometry, propagation, realized commands and
#   simulated acquisition here. AOC owns probe equations, modal algebra and
#   empirical calibration products. Keep this dependency one-way.
# - Preserve lazy Gaussian influences across the calibration boundary.
#   Compare M and Mᵀ to independently sampled columns and test the dot product
#   identity with scalar indexing disabled on CUDA.
# - Reuse the calibration command staging and restoration path. Test exposure
#   order and failure restoration, including modal commands. Keep complete
#   observations separate from transient probe storage.
# - Compare modal and hybrid calculations on held-out optical data against
#   dense CPU references. Document numerical precision, devices and limits.

# Projected reconstruction
# - Decode signed observations and require a valid derivative before fitting.
#   Preserve measurement order, masks and command coordinates. AOC owns
#   whitening, nuisance rejection, singular cutoffs and command folding.
# - Test independent optical disturbances and noise, command recovery,
#   nuisance rejection, folded residual OPD and the adjoint on CPU and CUDA.
#   Record CPU fitting separately from warmed, synchronized device actions.

# Matrix-free von Kármán tomography
# - Use AOC for covariance actions and iterative solves. Keep transformed
#   guide and fit geometry, projection order, noise models, fit averaging
#   and physical scaling here. Preserve sparse gradients on CPU and CUDA.
# - Compare model and measured projections with dense AOS reconstructions,
#   including finite heights, multiple layers and guide registrations.
#   Check held-out measurements, noise and residuals. Record synchronized
#   timings, memory, iteration counts and limits before changing defaults.

# WP7–12 calibration validation
# - WP7 owns masked mirror geometry and command sign, order and units here.
#   Test the double Gaussian and dense TSVD reference independently.
# - WP8 shares the acquisition loop and restores every physical buffer on
#   success and failure. Compare pairwise decoding to complete observations.
# - WP9 keeps the spectral grid, support and OPD normalization here. Check
#   leading eigenspaces, piston and lazy synthesis, including CUDA.
# - WP10 retains an exact covariance reference and checks the true residual.
# - WP11 exercises the physical LiFT adapter against explicit derivatives.
# - WP12 evaluates held-out optical fields and noise on independent inputs.
# - Keep optional approximations explicit. Record CPU and synchronized CUDA
#   accuracy, setup, storage and latency. No change to feedback or capture.

# WP13–18 physical calibration
# - Keep optical acquisition, coordinate registration and Fourier scaling
#   in AOS. Delegate fits, convergence and selection criteria to AOC.
# - Stream WP13 signed OPD pairs and WP17 finite-difference blocks with
#   deterministic order. Test optical restoration on every exit.
# - Verify WP14 on a masked common grid against direct products. Preserve
#   arbitrary geometry via the existing direct solver.
# - Check WP15 on physical operators. Check WP16 against perturbed fields,
#   dense selected Jacobian columns and real dot products on CPU and CUDA.
# - WP18 uses explicit backend measurements and builds one representation
#   before execution. Keep dense defaults and graph execution unchanged.
# - Record paired revisions, environment, rank, residuals, memory and
#   synchronized CPU/CUDA timings. Separate scientific from runtime claims.

# WP19–24 calibration integration
# - Accept lazy mode maps for physical LiFT and EFC. Compare both products
#   and analytic Zernikes with sampled optics and check mode conventions.
# - Validate signed acquisition against the applied commands and restore
#   mirror buffers on failure. Keep calibration ownership in AOC.
# - Test complete tomography from ordered slopes through the scaled command
#   with reused scratch. Check direct, fused and compatible FFT results.
# - Exercise spectral gains and projected fits on independent physical inputs.
#   Report dimensions, rank, residuals, transfers and memory limits.
# - Run paired CPU and CUDA selectors with scalar indexing disabled on the
#   CUDA host. Confirm device identity. Keep graph and dense defaults intact.

# WP25–30 bounded optical calculations
# - Freeze the LiFT operating point during each inner solve. Compare optical
#   tangents and real adjoints against perturbations, including a field null.
# - Stream physical pairs in exposure order and restore the baseline on
#   failure. Compare with batch data using realized commands.
# - Check measured influence registration, units, masks and transpose
#   accumulation against sampled columns. Check blocked products and tails.
# - Compare compact and diagnostic screen trajectories under identical
#   random draws. Keep cold setup and retained memory claims separate.
# - Run paired CPU and CUDA fixtures on rtc with scalar indexing disabled.
#   Record accuracy, synchronized reuse, setup, storage and limitations.
#   Preserve dense defaults and existing graph behavior.

# WP31 representation assessment
# - Benchmark on rtc with a single active workload, fixed inputs and one
#   Julia and BLAS thread. Check the device and disable scalar CUDA indexing.
#   Record hardware, versions, contention, scope, setup, storage, allocations
#   and synchronized timing spread. Check numerical parity before timing.
# - Pair isolated mirror measurements with command-to-detector comparisons.
#   Preserve pupil support, command mapping, detector units and sampling.
#   Distinguish simulated frames from transport and hardware measurements.
#   Keep selection explicit and record limits before proposing further work.

# Review regression checks
# - Keep existing sequential Zernike IDs stable. Test explicit Noll input
#   with independent pupil polynomials and check high-order radial values.
# - Reject acquisition aliases before the first perturbation. Include
#   reshaped mirror storage, factors, measurement views and output.
# - Validate Gaussian parameters at mirror precision. Check temporal
#   global-reset charge by row band and distinguish whole, incremental
#   and event-driven acquisition. Exercise integer rails on CPU and CUDA.

# WP32 weighted mirror fits
# - Keep the physical command grid in column-major order. Apply pupil support
#   in both directions. Keep clipping and live mirror scratch out of the fit.
# - Compare dense, analytic and factored solves against independently sampled
#   columns, including edge actuators, adjoints, failed fits and alias rejection.
#   Measure full weighted solves on CPU and CUDA before changing any default.

# WP34 Shack–Hartmann occupancy
# - Compare full and compact FFT batches in the same command-to-detector
#   workload. Rebuild indices for changed layouts. Check inactive samples,
#   flux, pixel ordering, background and seeded noise before timing.
# - Count optional laser and asterism storage separately. Keep event timing
#   distinct from synchronized host latency and record occupancy.

# WP37 compact entrance support
# - Require exact geometric support on the first drift only. Test asymmetric
#   fields, boundary samples and invalidation against full propagation.
# - Include packing, layout changes, planning, memory and the detector in
#   paired CPU and CUDA results. Preserve later full-field transforms.

# WP38–43 CPU experiments
# - Benchmark only within inherited affinity. Bound the outer team by
#   distinct physical cores, available Julia threads and private workspace.
#   Keep inner kernels serial or give the budget to FFTs alone.
# - Preserve exposure order, immutable pupil lifetime and deterministic
#   reductions. Join failed siblings before resetting or reusing storage.
#   Check against saved serial products before reporting unpaced latency.
# - Inspect generated SIMD for concrete calls and retain portable fallbacks.

## CPU calibration qualification (WP35, WP36 and WP44)

- Check signed physical exposures against realized commands and restore the
  mirror after rejection and interruption. Include a nonzero starting state.
- Separate calibration, model selection and final commands. Fix prediction
  and noise budgets first. Compare with the nominal and dense operators.
- Qualify a compressed inverse on paired disturbances and noise. Include
  clipping and spatial contrast. Retain the dense inverse as fallback.
- Compare device spatial panels with batch commands and held-out predictions.
  Record peak CUDA pool growth separately from cumulative allocation and
  distinguish host factorization from device sampling and acquisition.
