# Model Validity Matrix

Status: active

## Purpose

This matrix connects maintained scientific claims to current implementation and
tests. It does not promote a model merely because code or an old benchmark
artifact exists.

## Evidence Classes

| Code | Evidence |
|---|---|
| `A` | analytic or invariant contract |
| `R` | external reference input, including an OOPAO trace or instrument-owned input |
| `G` | real accelerator execution |
| `P` | measured performance/allocation evidence |
| `M` | maintained integration or composed-model test |

“Strong” means strong only inside the stated model envelope. “Partial” names a
real remaining qualification gap.

## Matrix

| ID | Surface | Evidence | Current boundary | Assessment |
|---|---|---|---|---|
| `MV-01` | Core optical products and propagation | `A, R, M` — [`core_optics.jl`](../test/testsets/core_optics.jl), [temporal DM](../test/test_dm_response.jl), [gas loading](../test/test_gas_damping.jl), [Reynolds films](../test/test_reynolds_film.jl), [`direct_science.jl`](../test/testsets/direct_science.jl), [`reference_harness.jl`](../test/reference_harness.jl) | Explicit planes, coordinates, normalization, spatial measure, pupil/field products, direct imaging, CPU mirror dynamics with optional orthogonal settling modes and a shared residual response, low-frequency molecular gas damping checked against a MEMS transducer, vented rectangular Reynolds films with ambient or resistive edges compared with silicon torsion mirrors in air, single-point continuum estimates checked on two held-out atmospheric measurements, static stroke curves, signed creep and power-driven OPD patterns, and selected frozen references. No universal coronagraph or instrument relay claim. | strong |
| `MV-02` | Atmosphere evolution and direction rendering | `A, R, G, M` — [`atmosphere.jl`](../test/testsets/atmosphere.jl), [`atmosphere_direction_batch.jl`](../test/testsets/atmosphere_direction_batch.jl), [`backend_optional_common.jl`](../test/backend_optional_common.jl), [layered Fresnel references](../test/reference_propagation/README.md) | Finite/infinite screens, explicit epochs, NGS/LGS direction geometry, homogeneous batches and two-wavelength propagation through three moving phase screens. Broad external profile equivalence remains scenario-specific. | strong within implemented models |
| `MV-03` | WFS optical and observation families | `A, R, G, P, M` — [`wfs_common_and_parity.jl`](../test/testsets/wfs_common_and_parity.jl), [`shack_hartmann_and_sources.jl`](../test/testsets/shack_hartmann_and_sources.jl), [`pyramid_bi_o_edge_and_lgs.jl`](../test/testsets/pyramid_bi_o_edge_and_lgs.jl), [`zernike_and_curvature.jl`](../test/testsets/zernike_and_curvature.jl), [`wfs_lift.jl`](../test/testsets/wfs_lift.jl), [`backend_optional_common.jl`](../test/backend_optional_common.jl) | Shack–Hartmann cell overlap assumes piecewise constant intensity in each native FFT cell. Fourier sampling integrates the interference terms of the sampled pupil over each detector pixel. Both retain finite-window losses. The [two-wavelength replay](../test/physical_replay.jl) checks absolute Shack–Hartmann and unmodulated Pyramid photon rates. [Signed tip and tilt probes](../test/reference_propagation/README.md#pyramid-sensitivity) check the full modulation-averaged Pyramid image response at 800 nm. Shack–Hartmann, Pyramid, Bi-O-edge, Zernike, and Curvature coverage ends at physical optical formation and complete detector observations; maintained operational estimation is qualified in the FGA fixtures. LiFT physical prediction and analytic Jacobians remain in AOS; registered AdaptiveOpticsCalibration `PhaseRetrieval` owns the direct inverse API, policies, solves, products, and diagnostics, exercised with the live model on CPU, CUDA, and AMDGPU. CPU explicit-workspace inverse execution is zero allocated; direct GPU inverse execution allocates and synchronizes and is not captured-graph execution. Weighted-centroid processing is not an AOS capability or validity claim. Registered AOC owns complete-image Pyramid gain sensing; the AOS physical-frame/AOC-estimator composition passes the frozen OOPAO gain references, while instrument gain policy and non-common-path calibration remain external. | strong for declared numerical models and ownership boundaries |
| `MV-04` | Detector families and acquisition | `A, G, M` — registered `detector-*` suites under [`test/testsets`](../test/testsets), [`backend_optional_common.jl`](../test/backend_optional_common.jl) | CCD, EMCCD, CMOS, InGaAs, HgCdTe, avalanche, Skipper, SPAD, MKID, and linear APD envelopes as tested. Reusable named commercial profiles, unit-specific calibration, and untested long-timescale effects are excluded and belong to instrument packages. | strong by family; calibration partial |
| `MV-05` | Calibration and RTC boundary | `A, R, M` — [`calibration_workflows.jl`](../test/testsets/calibration_workflows.jl) and the [AOS plant/FGA RTC fixture](../examples/integrations/filter_graph_algorithms/) | Physical response acquisition and basis construction, plus AdaptiveOpticsCalibration-authored inverse products. AOS accepts complete PDM commands at its plant boundary; FilterGraphAlgorithms and FilterGraphs own runtime reconstruction, controller state, delay, and VDM/PDM routing. | strong for the stated plant and fixture boundaries |
| `MV-06` | Tomography | `A, G, P, M` — [`tomography.jl`](../test/tomography.jl), [`gpu_builder_contract.jl`](../scripts/gpu_builder_contract.jl) | AOS owns guide-star/layer geometry, sampled DM fitting, and cold model- and interaction-matrix composition. AOC owns numerical Cxx/Cox assembly and the explicit covariance reconstructor on CPU, CUDA, and AMDGPU; AOS supplies transformed physical coordinates and covariance inputs. These are allocating, synchronized cold-build paths, not captured-graph or RTC execution. FilterGraphAlgorithms and FilterGraphs own per-frame matrix application. Instrument MCAO/MOAO calibration remains scenario work. | implemented on tested targets; external equivalence partial |
| `MV-07` | CPU/CUDA/AMDGPU backend execution | `G, P, M` — [`ka_cpu_matrix.jl`](../test/ka_cpu_matrix.jl), [`backend_optional_common.jl`](../test/backend_optional_common.jl), [`backend-validation-guide.md`](backend-validation-guide.md) | Exact-device storage and covered algorithms with scalar indexing disabled. Support is per operation; no implicit CPU fallback, multi-GPU placement, or universal bitwise parity. | strong for tested targets |
| `MV-08` | Static complete-frame algorithm graphs | `A, P, M` — [`algorithm_graphs.jl`](../test/testsets/algorithm_graphs.jl), [`runtests_gpu_target_common.jl`](../test/runtests_gpu_target_common.jl) | Concrete nodes, exact port contracts, direct/delayed links, YAML loading, sparse parameters, preparation, capacity-one completion-ticket ownership, reset, model time, failure state, and zero warmed allocation for covered paths. CUDA Graph/HIP Graph replay is opt-in and captures one complete step only when every node owner qualifies. Maintained hardware fixtures cover evolving finite multilayer atmosphere, coordinate and regular-grid Gaussian DM evaluation, pupil-OPD composition, diffractive Shack-Hartmann optics, both Pyramid modulation strategies, complete-frame CCD/CMOS/EMCCD acquisition, reset, and stochastic replay. Multiple in-flight frames and unsupported detector or actuator configurations remain excluded; complete instrument graphs require downstream qualification. | strong |
| `MV-09` | External-RTC lockstep boundary | `A, P, M` — HIL testsets in [`algorithm_graphs.jl`](../test/testsets/algorithm_graphs.jl) and optional [`pyRTC integration tests`](../examples/integrations/pyrtc/runtests.jl) | One complete host frame followed by adoption of a finite same-sequence command or explicit discard of the outstanding response, with host/device copies, reset and failure containment. Native Linux SHM interoperation covers one outstanding frame, static command recovery, and corrected on-axis Strehl improvement under deterministic evolving atmosphere for the compact SHWFS and Pyramid references. No asynchronous overwrite safety, wall-clock pacing, or fixed-arrival latency claim. | strong for transport-neutral and tested pyRTC lockstep |
| `MV-10` | Downstream instrument composition | `A, G, P, M` — [`runtime-dataflow.md`](runtime-dataflow.md#downstream-instrument-packages), [Classic and GPI2 replays](backend-validation-guide.md#instrument-replays) | AOS exposes reusable graph nodes, static YAML loading, lockstep HIL ownership, and pyRTC-compatible SHM. Instrument geometry, calibration, complete graph tests, and scientific validity are versioned and accepted by the instrument repository that owns them. | interface supported; instrument validity external |
| `MV-11` | Optional Proper.jl composition | `G, P, M` — [`proper_hil_coronagraph_common.jl`](../examples/support/proper_hil_coronagraph_common.jl), [`proper-integration-guide.md`](proper-integration-guide.md) | Explicit prepared application or graph-node boundary with typed optical products. The [SPIDERS replay](backend-validation-guide.md#instrument-replays) compares raw annular contrast and masked-to-clear throughput for both chopping phases against independent scalar propagation. The comparison covers a flat mirror and a single wavelength. Instrument alignment, noise and detection limits remain unqualified. | integration strong; science partial |
| `MV-12` | Deterministic simulation ownership | `A, M` — [`deterministic-simulation.md`](deterministic-simulation.md), atmosphere/detector/graph reset tests | Explicit RNGs, one writer per evolving stream, fixed seeds, reset, and single-threaded CPU reference policy. Cross-hardware bitwise identity and distributed addressable RNG are excluded. | strong for serial CPU policy |
| `MV-13` | Scalar coronagraphy | `A, R, G` — [analytic limits, sampling refinement and HCIPy fixtures](../test/reference_propagation/README.md#scalar-coronagraphs). | Prepared, coherent sampled transmission and monochromatic Lyot pupil propagation. Finite-source predictions sum individual intensities. Absolute leakage depends on sampled pupil geometry, focal extent, focal pitch and mask and stop registration. | validated for declared discrete models and representative continuous limits |
| `MV-14` | Jones optics and fiber coupling | `A, R, G` — [`vector-optics`](../test/testsets/vector_fiber_diffraction.jl), [HCIPy data](../test/reference_propagation/vector_fiber_hcipy.toml) | Paraxial transverse Jones propagation and separate incoherent polarization modes. Sampled geometric-phase masks with finite Fourier extent. Weak-guidance LP modes, quadrature-normalized Gaussian and sampled overlaps, independent array ports and prescribed passive lantern transfers. Reference LP cases cover V from 1.5 to 6, with spatial refinement and an explicit Gram tolerance. | CPU numerical validation with selected [CUDA and AMDGPU field and overlap checks](../test/high_contrast_backend.jl) |
| `MV-15` | Angular Fourier quadrature and complex derivatives | `A, R, G, P` — [direct sums, HCIPy and nonlinear tests](../test/high_contrast.jl), [Proper](../test/proper/field_response.jl) | Cell amplitudes on uniform rectangular angular grids, explicit origins and wavelengths, fixed complex-linear suffixes, registered applied DM coefficients. Proper extension limited to planar fixed-pitch envelope propagation. | qualified CPU, CUDA and AMDGPU cases in both field precisions |
| `MV-16` | Contrast and control | `A, R, M` — [photometry and acquisition](../test/testsets/high_contrast.jl), [control and statistical experiments](../examples/integrations/high_contrast/README.md) | Calibrated host images. Resolved spectral rows. Idealized periodic two-mirror relay and four-segment covariance study with AOC. | numerical and instrument replay evidence within declared geometries. Detection sensitivity and flight performance require separate evidence |
| `MV-17` | Wavelength-resolved interference | `A, P` — [CPU spectral cube checks](../test/testsets/spectral_cube.jl) | Common detector grid, supplied fields and path delays. The finite-channel model assumes slowly varying envelopes and locally linear phase in wavenumber. Signed scan reconstructions require separate treatment from photon intensities. | CPU Float32 and Float64 fields. Material modelling, ghost generation and instrument calibration are external inputs. |
| `MV-18` | Bulk dispersion and coated interfaces | `A` — [material checks](../test/testsets/optical_materials.jl) | Catalog Sellmeier 1 and thermal coefficients, scalar lossless films at normal incidence, directed traversal counts. | Float64 host calibration. Bulk group lengths exclude coating dispersion. |
| `MV-19` | Sequential internal reflections | `A, P` — [ghost path checks](../test/testsets/ghost_paths.jl) | Scalar paraxial propagation on a periodic metric grid. Small slopes, lossless coatings, sampled stops and repeated live OPD. | CPU diagnostic. Check convergence in spatial sampling, bounce order and power threshold. Instrument qualification requires measured geometry, coatings and detector data. |
| `MV-20` | Fourier transform spectroscopy | `A, P` — [absolute delay and reconstruction](../test/testsets/opd_transform.jl) | Real signed samples, uniform wavenumber, one-sided complex coefficients, rectangular or Hann scan. | CPU. Finite bandwidth limits delay resolution and sampling aliases delays beyond Nyquist. |
| `MV-21` | Multipath field and intensity derivatives | `A, P` — [sensitivities and projected recovery](../test/testsets/ghost_response.jl), [dense Fourier pullback checks](../test/testsets/ghost_chainrules.jl) | Fixed path topology, periodic mask and input translations, scalar or per-pixel detector gain. | CPU Float32/64. Synthetic local recovery with nuisance rejection. A fitted instrument needs its own noise model and independent validation. |

## Known Scope Limits

- Pyramid modulation applies physical pupil tilts. Validate tip and tilt
  response with independent probes. A stable self-calibrated loop alone
  cannot establish absolute optical sensitivity.
- Pyramid per-face pupil shifts preserve fractional values in the sensor
  numeric type. For the default mask, signed shifts and detector binning are
  checked against an independent Fourier-ramp propagation and block-integration
  reference; AOC gain sensing accepts the resulting mask and camera frame.
  These effective phase-mask offsets do not validate a particular refractive
  double-pyramid prescription, manufacturing tolerance, or chromatic model.
- OOPAO appears only as cited external-reference evidence or tutorial
  provenance; it does not constrain AOS APIs or class layout.
- Explicit geometric truth calculations and diffractive sensor models answer
  different modeling questions and are not expected to be samplewise
  identical.
- Full-optical and reduced-order providers must be named and validated
  separately.
- CPU and GPU results may differ within declared floating-point or statistical
  tolerances.
- [Rolling-shutter integration](../test/testsets/rolling_exposure.jl) on the
  CPU uses midpoint samples between shutter events. The two-aperture analytic
  checks cover both exposure modes in Float32 and Float64. Check temporal
  convergence for each optical model. Only complete frames are published.
- MCAO and MOAO topology is supported by explicit Julia composition and
  underlying optical/control primitives, but a named instrument model needs its
  own calibration and validation evidence.

## Acceptance Rule

Update this matrix when a public scientific surface, graph node, backend claim,
or model limitation changes. A new strong claim must point to current tests and
appropriate scientific evidence; prose or a historical benchmark alone is not
enough.
