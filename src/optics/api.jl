public Zemax

export CircularAperture, AnnularAperture, SpiderMask
export RectangularROI, SubapertureGridMask
export build_mask!, apply_mask!

export Telescope, Source, LGSSource, SodiumLayerProfile, Asterism
export AbstractSourceRadiometry, PhysicalPhotonIrradianceSource
export NormalizedTestSource, source_radiometry, source_radiometric_value
export wavelength, photon_irradiance, sodium_layer_profile, optical_path
export pupil_photon_rate_map
export reset_opd!, apply_opd!, set_pupil!, set_pupil_reflectivity!
export pupil_mask, pupil_reflectivity, apply_spiders!
export focal_plane_pixel_scale_arcsec

export SpectralSample, SpectralBundle, SpectralSource, with_spectrum
export GaussianDiskSourceModel, PointCloudSourceModel, SampledImageSourceModel
export with_extended_source, extended_source_asterism

export AbstractOpticalProduct, AbstractOpticalPlaneKind
export PupilPlane, FocalPlane, IntermediatePlane, DetectorPlane
export AbstractPlaneCoordinateDomain, MetricCoordinates, AngularCoordinates
export NormalizedPupilCoordinates
export PlaneCentering, SampleCentered, InterSampleCentered
export PlaneAxisOrientation, UnspecifiedSpectralCoordinate
export AchromaticSpectralCoordinate, MonochromaticChannel
export IntegratedSpectralChannel
export AbstractOpticalNormalization, PhotonRateNormalization
export DimensionlessNormalization
export AbstractSpatialMeasure, PointSampledMeasure, SpatialDensityMeasure
export CellIntegratedMeasure
export AbstractCombinationPolicy, CoherentFieldCombination
export IncoherentIntensityAddition, NonCombinableProduct
export UnspecifiedNormalization, UnspecifiedSpatialMeasure
export UnspecifiedCoherence
export OpticalPlaneMetadata, plane_metadata
export PupilFunction, pupil_support, pupil_amplitude, opd_map
export on_axis_strehl, diffraction_limited_peak
export surface_opd, update_surface!, apply_surface!
export ElectricField, field_values, IntensityMap, intensity_values
export OpticalProductBundle, PreparedIncoherentSum
export prepare_incoherent_sum, accumulate_intensity!
export PupilFieldFormationPlan, prepare_pupil_field
export fill_electric_field!, fill_electric_field_async!
export FraunhoferPropagation, FresnelPropagation
export propagate!, prepare_optical_train
public intensity!
export prepare_direct_imaging, form_direct_image!, direct_imaging_output
export direct_imaging_components, prepare_direct_imaging_batch

export ZernikeBasis, compute_zernike!
export OPDMap
export Misregistration, apply_misregistration
export NCPA

export SpatialFilter
export CircularFilter, SquareFilter, FoucaultFilter
export prepare_spatial_filter, apply_spatial_filter!

export ActuatorGridTopology, SampledActuatorTopology
export GaussianInfluenceWidth, GaussianMechanicalCoupling
export DenseInfluenceMatrix, MeasuredInfluenceFunctions
public prepare_directional_response
public resample_measured_influences, prepare_measured_influences
export ClippedActuators, ActuatorHealthMap, CompositeDMActuatorModel
export DeformableMirror
export influence_model, influence_width, mechanical_coupling, n_actuators

export FunctionModalBasis, MatrixModalBasis, ZernikeOpticBasis
export CartesianTiltBasis
export ModalControllableOptic, tip_tilt_mirror, focus_stage
export set_command!
export prepare_second_order_response, advance_response!, reset_response!
public SecondOrderResponsePlan, PreparedSecondOrderResponse

export DMAdditive, DMReplace

export AbstractFocalPlaneModulation, NoModulation, CircularModulation
export SampledModulation

export MicrolensArrayParams, MicrolensArray
export microlens_array, prepare_microlens_propagation

export PyramidPhaseMask, BiOEdgeAmplitudeMask
export ZernikePhaseSpot, CurvatureDefocusPair

public AbstractSource, AbstractTelescope
public SpectralSynthesisPlan, SpectralSynthesisWorkspace, SpectralSynthesisProducts
public RectangularWavenumberChannel, FiniteOPDScan
public SellmeierGlass, OpticalLayer, material_indices, optical_path_delays, coating_coefficients
public PreparedSpectralCube, prepare_spectral_cube, synthesize_spectral_cube!
public HannOPDScan, synthesize_spectral_channel!, PreparedOPDTransform
public prepare_opd_transform, transform_opd!, reconstruct_spectrum!
public OpticalInterface, PreparedGhostPaths, prepare_ghost_paths, propagate_ghost_paths!
public ghost_path_metrics!
public GhostPerturbation, GhostResponse, prepare_ghost_response, ghost_field
public PreparedSpectralSynthesis, prepare_spectral_synthesis, synthesize_spectrum!
public prepare_compiled_optical_paths, propagate_compiled_optical_paths!
public fitted_scc_filter_graph, llowfs_filter_graph
public shack_hartmann_rate_filter_graph, cmos_filter_graph
public shack_hartmann_camera_filter_graph, with_filtergraphs_shack_hartmann_camera
public AbstractTelescopeDefinition, TelescopeDefinition, prepare_telescope
public validate_telescope_target
public AbstractPropagationModel, AbstractPropagationPlan
public FraunhoferPropagationPlan
public SampledTransmissionPlan, PerfectCoronagraphPlan, LyotCoronagraphPlan
export CircularOcculter, ScalarVortexMask, FourQuadrantPhaseMask
public MatrixFourierPlan, MatrixFourierPropagation
public FieldPerturbation, OPDPerturbation, SurfaceDisplacement, PhasePerturbation
public FractionalAmplitude, AdditiveField, FieldResponse, prepare_field_response
public field_response!, linearize, intensity_jacobian!
public ContrastImage, AperturePhotometry, raw_contrast, photometry, contrast_profile, working_angles
public FresnelPropagationPlan, OpticalTrainPlan
public propagation_plan
public MicrolensPropagationPlan
public PreparedMicrolensPropagation
public microlens_propagation_plan
public propagation_input_metadata, propagation_output_metadata
public DirectImagingPlan, PreparedDirectImaging
public PreparedIncoherentDirectImaging, PreparedBundledDirectImaging
public direct_imaging_plan
public SpatialFilterPlan, PreparedSpatialFilter
public spatial_filter_plan, spatial_filter_output
public AbstractDirectImagingBatchCapability
public StackedFraunhoferDirectImagingBatchCapability
public UnsupportedDirectImagingBatchCapability
public PreparedDirectImagingBatch
public direct_imaging_batch_capability
public direct_imaging_batch_sources, direct_imaging_batch_inputs
public direct_imaging_batch_count
public validate_direct_imaging_batch

public with_propagation_checkpoint

export JonesVector, JonesMatrix, JonesField, JonesMap, JonesEnsemble
export StokesVector, CoherencyMatrix, StokesMap
export polarizer, retarder, quarter_wave_plate, half_wave_plate
export jones_components, jones_modes, stokes_values, stokes!, polarize!, apply_jones!
export prepare_vector_propagation, vector_propagation_output
export vector_vortex, vector_apodizing_phase_plate

export GaussianFiberMode, StepIndexFiber, SampledFiberModes, FiberArray, PhotonicLantern
export FiberAmplitudes, prepare_fiber_coupling, fiber_output, couple!, modal_amplitudes, modal_power!
export prepare_vortex_fiber_nulling
public LPMode, lp_modes

public prepare_zernike_map

@doc "Perturb the incident complex field by adding the supplied field mode directly." AdditiveField
@doc "Perturb the field by a fractional change in amplitude, before computing intensity." FractionalAmplitude
@doc "Place the plane centre between adjacent samples." InterSampleCentered
@doc "Treat mode coefficients as optical path differences in metres, with phase sensitivity 2π/λ." OPDPerturbation
@doc "Treat the mode as an optical phase perturbation in radians." PhasePerturbation
@doc "Register the origin on a sample centre." SampleCentered
@doc "Treat a mode as normal-incidence reflecting surface displacement in metres, with phase sensitivity 4π/λ." SurfaceDisplacement
