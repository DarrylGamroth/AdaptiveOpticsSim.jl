# Reviewed supported API ownership. Each binding belongs to exactly one rationale:
# exported_routine: normal user vocabulary; exported_integration: cross-package identity;
# public_advanced: qualified prepared/inspection API; public_extension: dispatch
# contracts implemented by extensions. Changes to this fixture require owner review.
# Julia's implicit module self-binding is not a declared package API member.
const REVIEWED_SUPPORTED_API = (
    AdaptiveOpticsSim = (
        exported_routine =
        (
            :AbstractAdaptiveOpticsSimError, :AlgorithmGraphs, :Atmospheres, :Backends, :Calibration,
            :Detectors, :DimensionMismatchError, :FastProfile, :AbstractFidelityProfile,
            :InvalidConfiguration, :NumericalConditionError, :Optics, :ScientificProfile,
            :Simulations, :SplitMix64RNG, :Tomography, :UnsupportedAlgorithm, :WavefrontSensors,
            :default_fidelity_profile, :deterministic_reference_rng, :runtime_rng,
        ),
        exported_integration =
        (),
        public_advanced =
        (),
        public_extension =
        (),
    ),
    Backends = (
        exported_routine =
        (
            :AMDGPUBackend, :AbstractArrayBackend, :CPUBackend, :CUDABackend, :MetalBackend,
            :backend, :compute_device,
        ),
        exported_integration =
        (),
        public_advanced =
        (
            :AbstractComputeDevice, :AbstractComputeDeviceAvailability,
            :AcceleratorComputeDevice, :ComputeDeviceAvailable, :ComputeDeviceError,
            :ComputeDeviceUnavailable, :HostComputeDevice, :compute_device_backend,
            :compute_device_identifier, :configure_fftw_threading!, :fftw_threading,
            :prepare_fft_graph, :with_fft_tuning, :with_measured_ffts,
        ),
        public_extension =
        (
            :allocate_device_array, :compute_device_availability,
            :compute_device_is_available, :compute_device_unavailable_reason,
        ),
    ),
    Optics = (
        exported_routine =
        (
            :AbstractCombinationPolicy, :AbstractFocalPlaneModulation,
            :AbstractOpticalNormalization, :AbstractOpticalPlaneKind, :AbstractOpticalProduct,
            :AbstractPlaneCoordinateDomain, :AbstractSourceRadiometry,
            :AbstractSpatialMeasure, :AchromaticSpectralCoordinate, :ActuatorGridTopology,
            :ActuatorHealthMap, :AngularCoordinates, :AnnularAperture, :Asterism,
            :BiOEdgeAmplitudeMask, :CartesianTiltBasis, :CellIntegratedMeasure,
            :CircularAperture, :CircularFilter, :CircularModulation, :CircularOcculter,
            :FourQuadrantPhaseMask, :ScalarVortexMask, :ClippedActuators,
            :CoherentFieldCombination, :CompositeDMActuatorModel, :CurvatureDefocusPair,
            :DMAdditive, :DMReplace, :DeformableMirror, :DenseInfluenceMatrix, :DetectorPlane,
            :DimensionlessNormalization, :ElectricField, :FocalPlane, :focus_stage,
            :FoucaultFilter, :FraunhoferPropagation, :FresnelPropagation, :FunctionModalBasis,
            :GaussianDiskSourceModel, :GaussianInfluenceWidth, :GaussianMechanicalCoupling,
            :IncoherentIntensityAddition, :IntegratedSpectralChannel, :IntensityMap,
            :InterSampleCentered, :IntermediatePlane, :LGSSource, :MatrixModalBasis,
            :MeasuredInfluenceFunctions, :MetricCoordinates, :MicrolensArray,
            :MicrolensArrayParams, :Misregistration, :ModalControllableOptic,
            :MonochromaticChannel, :NCPA, :NoModulation, :NonCombinableProduct,
            :NormalizedPupilCoordinates, :NormalizedTestSource, :OPDMap,
            :OpticalPlaneMetadata, :OpticalProductBundle, :PhotonRateNormalization,
            :PhysicalPhotonIrradianceSource, :PlaneAxisOrientation, :PlaneCentering,
            :PointCloudSourceModel, :PointSampledMeasure, :PreparedIncoherentSum,
            :PupilFieldFormationPlan, :PupilFunction, :PupilPlane, :PyramidPhaseMask,
            :RectangularROI, :SampleCentered, :SampledActuatorTopology,
            :SampledImageSourceModel, :SampledModulation, :SodiumLayerProfile, :Source,
            :SpatialDensityMeasure, :SpatialFilter, :SpectralBundle, :SpectralSample,
            :SpectralSource, :SpiderMask, :SquareFilter, :SubapertureGridMask, :Telescope,
            :tip_tilt_mirror, :UnspecifiedCoherence, :UnspecifiedNormalization,
            :UnspecifiedSpatialMeasure, :UnspecifiedSpectralCoordinate, :ZernikeBasis,
            :ZernikeOpticBasis, :ZernikePhaseSpot, :accumulate_intensity!, :apply_mask!,
            :advance_response!,
            :apply_misregistration, :apply_opd!, :apply_spiders!, :apply_surface!,
            :build_mask!, :compute_zernike!, :direct_imaging_components,
            :direct_imaging_output, :diffraction_limited_peak, :extended_source_asterism, :field_values,
            :fill_electric_field!, :fill_electric_field_async!, :apply_spatial_filter!,
            :focal_plane_pixel_scale_arcsec, :form_direct_image!,
            :influence_model, :influence_width,
            :intensity_values, :mechanical_coupling, :microlens_array, :n_actuators, :opd_map,
            :on_axis_strehl, :optical_path, :photon_irradiance, :plane_metadata, :prepare_direct_imaging,
            :prepare_direct_imaging_batch, :prepare_incoherent_sum,
            :prepare_microlens_propagation, :prepare_optical_train, :prepare_pupil_field, :prepare_spatial_filter,
            :prepare_second_order_response,
            :propagate!, :pupil_amplitude, :pupil_mask, :reset_response!,
            :pupil_photon_rate_map, :pupil_reflectivity, :pupil_support, :reset_opd!,
            :set_command!, :set_pupil!, :set_pupil_reflectivity!, :sodium_layer_profile,
            :source_radiometric_value, :source_radiometry,
            :surface_opd, :update_surface!, :wavelength,
            :JonesVector, :JonesMatrix, :JonesField, :JonesMap, :JonesEnsemble,
            :StokesVector, :CoherencyMatrix, :StokesMap, :polarizer, :retarder,
            :quarter_wave_plate, :half_wave_plate, :jones_components, :jones_modes,
            :stokes_values, :stokes!, :polarize!, :apply_jones!, :prepare_vector_propagation,
            :vector_propagation_output, :vector_vortex, :vector_apodizing_phase_plate,
            :GaussianFiberMode, :StepIndexFiber, :SampledFiberModes, :FiberArray,
            :PhotonicLantern, :FiberAmplitudes, :prepare_fiber_coupling, :fiber_output,
            :couple!, :modal_amplitudes, :modal_power!,
            :prepare_vortex_fiber_nulling,
            :with_extended_source, :with_spectrum,
        ),
        exported_integration =
        (),
        public_advanced =
        (
            :prepare_zernike_map, :DirectImagingPlan, :FraunhoferPropagationPlan, :FresnelPropagationPlan, :OpticalTrainPlan,
            :SampledTransmissionPlan, :PerfectCoronagraphPlan, :LyotCoronagraphPlan,
            :MatrixFourierPlan, :MatrixFourierPropagation,
            :FieldPerturbation, :OPDPerturbation, :SurfaceDisplacement, :PhasePerturbation,
            :FractionalAmplitude, :AdditiveField, :FieldResponse, :prepare_field_response,
            :field_response!, :linearize, :intensity_jacobian!,
            :ContrastImage, :AperturePhotometry, :raw_contrast, :photometry, :contrast_profile, :working_angles,
            :MicrolensPropagationPlan, :PreparedBundledDirectImaging, :PreparedDirectImaging,
            :PreparedDirectImagingBatch, :PreparedIncoherentDirectImaging,
            :PreparedMicrolensPropagation, :PreparedSpatialFilter, :PreparedSecondOrderResponse,
            :SecondOrderResponsePlan, :gas_damping, :continuum_damping, :prepare_dm_response, :Zemax,
            :RectangularWavenumberChannel, :FiniteOPDScan,
            :SellmeierGlass, :OpticalLayer, :material_indices, :optical_path_delays, :coating_coefficients,
            :PreparedSpectralCube, :prepare_spectral_cube, :synthesize_spectral_cube!,
            :HannOPDScan, :synthesize_spectral_channel!, :PreparedOPDTransform,
            :prepare_opd_transform, :transform_opd!, :reconstruct_spectrum!,
            :OpticalInterface, :PreparedGhostPaths, :prepare_ghost_paths, :propagate_ghost_paths!,
            :ghost_path_metrics!,
            :GhostPerturbation, :GhostResponse, :prepare_ghost_response, :ghost_field,
            :PreparedSpectralSynthesis, :SpectralSynthesisPlan,
            :SpectralSynthesisProducts, :SpectralSynthesisWorkspace, :SpatialFilterPlan,
            :StackedFraunhoferDirectImagingBatchCapability, :TelescopeDefinition,
            :UnsupportedDirectImagingBatchCapability, :direct_imaging_batch_count,
            :direct_imaging_batch_inputs,
            :direct_imaging_batch_sources, :direct_imaging_plan, :microlens_propagation_plan,
            :LPMode, :lp_modes,
            :intensity!, :prepare_spectral_synthesis, :synthesize_spectrum!,
            :prepare_compiled_optical_paths, :propagate_compiled_optical_paths!,
            :prepare_telescope, :propagation_input_metadata, :propagation_output_metadata,
            :propagation_plan, :spatial_filter_output, :spatial_filter_plan,
            :empirical_influence_basis, :prepare_empirical_influences,
            :prepare_directional_response, :resample_measured_influences, :prepare_measured_influences, :validate_direct_imaging_batch,
            :with_propagation_checkpoint,
        ),
        public_extension =
        (
            :AbstractDirectImagingBatchCapability, :AbstractPropagationModel,
            :AbstractPropagationPlan, :AbstractSource, :AbstractTelescope,
            :AbstractTelescopeDefinition, :direct_imaging_batch_capability,
            :validate_telescope_target,
        ),
    ),
    Atmospheres = (
        exported_routine =
        (
            :AbstractAtmosphere, :AtmosphereEpoch, :AtmosphereEpochError, :AtmosphereLayerID,
            :AtmosphereTimeError, :AtmosphericFieldPropagation,
            :GeometricAtmosphericPropagation, :InfiniteMultiLayerAtmosphere,
            :InfinitePhaseScreen, :KolmogorovAtmosphere,
            :LayeredFresnelAtmosphericPropagation, :MultiLayerAtmosphere, :SpatialAORejection, :advance!,
            :advance_by!, :advance_to!, :atmosphere_direction_output, :atmospheric_intensity!,
            :current_epoch, :direction_renderers, :epoch_sequence, :epoch_time,
            :prepare_atmosphere_direction_batch, :prepare_atmosphere_renderer,
            :prepare_atmosphere_renderers, :propagate!, :propagate_atmosphere_field!,
            :render_atmosphere!, :render_atmosphere_directions!,
        ),
        exported_integration =
        (),
        public_advanced =
        (
            :AtmosphereIdentity, :AtmosphereTimelineState,
            :InfiniteMultiLayerAtmosphereDefinition, :KolmogorovAtmosphereDefinition,
            :MultiLayerAtmosphereDefinition, :PreparedAtmosphereDirectionBatch,
            :atmosphere_direction_capacity, :atmosphere_direction_count,
            :atmosphere_direction_metadata, :atmosphere_identity, :atmosphere_timeline,
            :new_atmosphere_timeline, :prepare_timed_atmosphere,
            :validate_atmosphere_direction_batch,
        ),
        public_extension =
        (
            :AbstractTimedAtmosphere, :AbstractTimedAtmosphereDefinition,
            :atmosphere_numeric_type, :evolve_atmosphere!, :evolve_initial_atmosphere!,
            :initialize_atmosphere!, :validate_timed_atmosphere_target,
        ),
    ),
    Detectors = (
        exported_routine =
        (
            :AbstractDetectorThermalModel, :AbstractFrameResponse, :AbstractSensor,
            :ArrheniusRateLaw, :AveragedNonDestructiveReads, :BadPixelMask, :CCDSensor,
            :CMOSReadNoiseMap, :CMOSSensor, :CompositeCountingMeanResponse,
            :CompositeDetectorDefectModel, :CompositeFrameReadoutCorrection,
            :ConventionalOutput, :CorrelatedDoubleSampling, :AbstractCountingDeadTimeModel,
            :DarkSignalNonuniformity, :Detector, :DutyCycleGate, :EMCCDSensor, :EMOutput,
            :ExponentialPersistence, :ExponentialTemperatureLaw,
            :FirstOrderAfterpulseMeanResponse, :FirstOrderThermalModel, :FixedTemperature,
            :FowlerSampling, :AbstractFrameReadoutCorrectionModel, :AbstractFrameReadoutProducts,
            :FrameTransferAcquisition, :FunctionExposureFrameSource, :FunctionFrameSource,
            :GaussianPixelResponse, :GlobalResetExposure, :GlobalShutter,
            :HgCdTeAvalancheArraySensor, :HgCdTeSensor, :InGaAsSensor,
            :InPlaceExposureFrameSource, :InPlaceFrameSource, :InterpixelCapacitance,
            :LinearAPDChannelBank, :LinearAPDDetector, :LinearEMMode, :LinearTemperatureLaw,
            :MKIDArrayCharacteristics, :MKIDArrayDetector, :MKIDArraySensor,
            :MultiReadFrameReadoutProducts, :NearestNeighborCountRedistribution, :NoDeadTime,
            :NoFrameReadoutProducts, :AbstractNoiseModel, :NoiseNone, :NoisePhoton,
            :NoisePhotonReadout, :NoiseReadout, :NonParalyzableDeadTime,
            :NullDetectorThermalModel, :NullFrameReadoutCorrection, :NullFrameResponse,
            :ParalyzableDeadTime, :PhotonCountingEMMode, :PixelResponseNonuniformity,
            :RectangularPixelAperture, :ReferenceColumnCommonModeCorrection,
            :ReferenceOutputCommonModeCorrection, :ReferencePixelCommonModeCorrection,
            :ReferenceRowCommonModeCorrection, :RollingExposure, :RollingShutter,
            :SPADArrayDetector, :SPADArraySensor, :SampledFrameResponse,
            :SaturatingFrameNonlinearity, :SequentialAcquisition, :SingleElementLinearAPD,
            :SingleRead, :SkipperReadoutProducts, :SkipperSampling, :UpTheRampReadoutProducts,
            :UpTheRampSampling, :capture!, :channel_output, :detector_export_metadata,
            :apply_pixel_mtf!, :detector_mtf, :detector_ramp_cube, :detector_ramp_intercept,
            :detector_ramp_read_offsets_s, :detector_ramp_slope, :emccd_snr, :emccd_mean, :output_frame,
            :pixel_mtf_transfer, :prepare_detector_acquisition, :prepare_pixel_mtf,
            :prepare_rolling_exposure, :readout_ready, :reset_integration!, :thermal_model,
        ),
        exported_integration =
        (),
        public_advanced =
        (
            :ClippedGaussianAvalancheMultiplicationApproximation,
            :ClippedGaussianMultiplicationApproximation,
            :ConditionalGammaAvalancheMultiplication, :ConditionalGammaMultiplication,
            :DetectorAcquisitionPlan, :FrameWindow, :HgCdTeReadout, :MKIDArrayExportMetadata,
            :PixelMTFPlan, :PreparedDetectorAcquisition, :PreparedPixelMTF,
            :PreparedRollingExposure, :SampledQuantumEfficiency, :StaticCMOSOutputPattern,
            :acquisition_detector, :acquisition_input,
            :acquisition_plan, :acquisition_products,
            :acquisition_state, :acquisition_workspace,
            :detector_ramp_acquisition,
        ),
        public_extension =
        (
            :AbstractEMGainModel, :AbstractHgCdTeAvalancheMultiplication,
        ),
    ),
    WavefrontSensors = (
        exported_routine =
        (
            :AbstractWFSMeasurementPath, :AcquiredObservationPath, :BiOEdgeOpticalFrontEnd,
            :BiOEdgeWFS, :CurvatureBranchResponse, :CurvatureChannelReadout,
            :CurvatureFrameReadout, :CurvatureOpticalFrontEnd, :CurvaturePackedAcquisition,
            :AbstractCurvatureReadoutModel, :CurvatureWFS, :Diffractive, :DirectMeasurementPath,
            :Geometric, :LiFTExpectedCounts, :LiFTForwardModel, :LiFTFrameMapping,
            :LiFTIdentityMapping, :LiFTNormalizedIntensity, :LiFTObservation, :LiFTPhotonRate,
            :PreparedLiFTForward, :PyramidOpticalFrontEnd, :PyramidWFS,
            :RelativeIlluminationValidSubapertures, :ShackHartmannOpticalFrontEnd,
            :ShackHartmannWFS, :SubapertureLayout, :WFSMeasurement, :WFSMeasurementMetadata,
            :WFSObservation, :WFSObservationMetadata, :WFSPreparationError,
            :ZernikeOpticalFrontEnd, :ZernikeWFS, :acquire_wfs_observation!,
            :photon_rate_map, :photon_rate_maps, :estimate_wfs_measurement!,
            :evaluate_lift_forward!, :form_wfs_optical_products!,
            :geometric_wavefront_slopes!, :lift_forward_output, :lift_observation_contract,
            :measurement_metadata, :measurement_storage, :measurement_units,
            :n_valid_subapertures, :observation_metadata, :observation_storage,
            :observation_units, :predict_lift_observation!, :prepare_lift_forward_model,
            :prepare_sensor!, :prepare_wfs_acquisition, :prepare_wfs_estimation,
            :prepare_wfs_optics, :pyramid_focal_mask, :pyramid_modulation_frame,
            :pyramid_modulation_frame!, :set_valid_subapertures!,
            :shack_hartmann_optics, :subaperture_layout,
            :valid_subaperture_indices, :valid_subaperture_mask,
            :wfs_detector_image, :wfs_measurement_path,
        ),
        exported_integration =
        (),
        public_advanced =
        (
            :prepare_grid_response, :pyramid_response_factors,
            :prepare_lift_step, :prepare_field_control, :prepare_directional_lift, :AbstractPyramidModulationPropagationStrategy, :BiOEdgeOpticsBundlePlan,
            :BiOEdgeOpticsPlan, :CurvatureOpticsPlan, :LiFTForwardPlan, :LiFTForwardWorkspace,
            :PreparedBiOEdgeOptics, :PreparedBiOEdgeOpticsBundle, :PreparedCurvatureOptics,
            :PreparedPyramidOptics, :PreparedPyramidOpticsBundle,
            :PreparedShackHartmannOptics, :PreparedShackHartmannOpticsBundle,
            :PreparedWFSCountingAcquisition, :PreparedWFSDetectorAcquisition,
            :PreparedWFSMultipleDetectorAcquisition, :PreparedZernikeOptics,
            :PyramidOpticsBundlePlan, :PyramidOpticsPlan, :PyramidPupilTiltStrategy,
            :with_pyramid_workers, :with_pyramid_tuning,
            :ShackHartmannOptics, :ShackHartmannOpticsBundlePlan,
            :ShackHartmannOpticsPlan, :WFSCountingAcquisitionPlan,
            :WFSDetectorAcquisitionPlan, :WFSMultipleDetectorAcquisitionPlan,
            :ZernikeOpticsPlan, :lift_forward_plan, :lift_forward_workspace,
            :wfs_acquisition_plan, :wfs_optical_products, :wfs_optics_plan,
        ),
        public_extension =
        (
            :AbstractWFSAcquisitionPlan, :AbstractWFSEstimationPlan, :AbstractWFSOpticsPlan,
            :supports_detector_output, :supports_grouped_execution,
            :supports_sensor_preparation, :supports_stacked_sources, :validate_wfs_target,
        ),
    ),
    Calibration = (
        exported_routine =
        (
            :InteractionMatrix, :ModalBasis, :PushPullObservations, :basis_from_m2c,
            :interaction_matrix, :modal_basis, :push_pull_observations,
        ),
        exported_integration =
        (
            :KarhunenLoeveBasis,
        ),
        public_advanced =
        (
            :ModalOPDExpansionPlan, :combine_basis!, :compute_meta_sensitivity_matrix, :interaction_matrix!,
            :prepare_spectral_gains, :estimate_registration, :prepare_weighted_fit, :prepare_mirror_representation,
            :PairwiseObservations, :pairwise_observations, :stream_pairwise!, :partial_kl_basis, :prepare_influence_correction, :prepare_projected_reconstruction,
        ),
        public_extension =
        (),
    ),
    Tomography = (
        exported_routine =
        (
            :InteractionMatrixTomography, :InterleavedSlopes, :InvertedSlopes,
            :LGSAsterismParams, :LGSWFSParams, :ModelBasedTomography, :SimulationSlopes,
            :TomographyAtmosphereParams, :TomographyDMParams, :TomographyParams,
            :assemble_reconstructor_and_fitting, :build_reconstructor, :wind_direction_deg,
            :zenith_angle_deg,
        ),
        exported_integration =
        (),
        public_advanced =
        (:allocate_command_workspace, :tomographic_commands!, :materialize_command_matrix,
            :masked_influence, :prepare_tomographic_commands, :prepare_tomographic_reconstruction),
        public_extension =
        (),
    ),
    Simulations = (
        exported_routine = (
            :SimulationOperation, :ScheduleLimits, :prepare_simulation, :next_event_time,
            :simulation_time, :step_event!, :run_until!, :reset_simulation!,
            :simulation_failure, :schedule_summary, :SimulationError,
        ),
        exported_integration = (),
        public_advanced = (:PreparedSimulation, :SimulationEvent, :SimulationFailure,
            :simulation_profile),
        public_extension = (:execute_event!, :finish_boundary!, :reset_simulation_state!,
            :simulation_workers),
    ),
    AlgorithmGraphs = (
        exported_routine =
        (
            :AlgorithmGraphDefinition, :AlgorithmGraphError, :AlgorithmLink,
            :AlgorithmNodeDefinition, :CapturedGraphExecution, :CapturedModelTimestamp,
            :DelayedAlgorithmLink, :FixedStepModelTimeDriver, :GraphInputDefinition,
            :GraphOutputDefinition, :GraphStepTicket, :GroupedStreamGraphExecution,
            :IntensityExposure, :PreparedExternalPupil,
            :ModelDuration, :ModelTimestamp, :PeriodicSchedule, :PreparedAlgorithmGraph,
            :PreparedBoundaryModelTimeDriver, :PreparedCapturedModelTimeDriver,
            :PreparedGraphCalibrationBoundary, :PreparedGraphHILBoundary,
            :StreamGraphExecution, :ThreadedGraphExecution, :adopt_hil_command!,
            :advance_model_time!, :algorithm_graph, :algorithm_node,
            :builtin_graph_node_types, :capture_model_time_origin, :capture_model_timestamp,
            :captured_graph_node_count, :ccd_acquisition_node,
            :cmos_acquisition_node, :deformable_mirror_surface_node, :delayed_link,
            :discard_hil_command!,
            :emccd_acquisition_node, :gaussian_mirror_node,
            :graph_execution_policy, :graph_failed, :graph_input, :graph_name, :graph_output,
            :graph_step_pending, :graph_step_sequence,
            :grid_gaussian_mirror_node,
            :ingaas_acquisition_node, :hgcdte_avalanche_acquisition_node,
            :pixel_mtf_node, :pixel_integration_node, :hil_boundary_status, :ideal_pupil_relay_node,
            :optical_train_node,
            :hil_command_buffer, :hil_frame_buffer, :link, :load_algorithm_graph,
            :modal_opd_expansion_node, :model_duration_seconds, :model_nanoseconds,
            :model_time_exhausted, :model_time_provenance, :model_time_seconds,
            :model_time_sequence, :model_time_uncertainty, :model_timestamp,
            :multilayer_atmosphere_opd_node, :spatial_ao_residual_node, :next_model_time_capture, :next_model_timestamp,
            :proper_optical_train_node_factory, :optical_sampling_m,
            :prepare_external_pupil, :step_external_pupil!, :reset_external_pupil!,
            :reset_intensity_exposure!, :integrate_intensity!,
            :prepare_algorithm_graph, :prepare_boundary_model_time_driver,
            :prepare_captured_model_time_driver, :prepare_graph_calibration_boundary,
            :prepare_graph_hil_boundary,
            :pupil_opd_composition_node, :pyramid_rate_node, :reset_graph!,
            :reset_hil_boundary!, :reset_model_time!, :schedule_period, :schedule_phase,
            :schedule_timestamp, :shack_hartmann_rate_node, :sparse_parameter, :step_graph!,
            :second_order_response_node,
            :step_graph_async!, :step_graph_at!, :step_hil_exposure!,
            :step_hil_exposure_at!, :step_hil_frame!, :step_hil_frame_at!,
            :adopt_hil_probe!, :wait_graph_step!,
        ),
        exported_integration =
        (),
        public_advanced =
        (
            :AbstractPreparedBorrowedFrameHILBoundary, :hil_frame_exposure_nanoseconds,
            :ThreadedNodeError, :profile_graph_costs, :graph_node_cost_key,
            :GraphCPUDiagnostics, :graph_execution_report, :graph_trace, :reset_graph_trace!,
            :graph_timeline, :write_graph_dot,
            :GraphCPUBudget, :tune_graph_cpu, :with_graph_budget, :replay_graph_cpu!,
            :copyto_graph_input!,
            :graph_input_contract, :graph_output_contract,
            :CCDAcquisitionNode, :CCDAcquisitionNodeConfig,
            :external_pupil_contract, :warmup_external_pupil!,
            :optical_execution_graph,
            :CMOSAcquisitionNode, :CMOSAcquisitionNodeConfig,
            :DeformableMirrorSurfaceNode, :DeformableMirrorSurfaceNodeConfig,
            :EMCCDAcquisitionNode, :EMCCDAcquisitionNodeConfig,
            :InGaAsAcquisitionNode, :InGaAsAcquisitionNodeConfig,
            :HgCdTeAvalancheAcquisitionNode, :HgCdTeAvalancheAcquisitionNodeConfig,
            :GaussianMirrorNode, :GaussianMirrorNodeConfig,
            :GridGaussianMirrorNode,
            :GridGaussianMirrorNodeConfig, :ModalOPDExpansionNode,
            :ModalOPDExpansionNodeConfig, :SecondOrderResponseNode, :SecondOrderResponseNodeConfig,
            :TemporalMirrorConfig, :mirror_tick_node,
            :MultiLayerAtmosphereOPDNode,
            :MultiLayerAtmosphereOPDNodeConfig, :SpatialAOResidualNode,
            :SpatialAOResidualNodeConfig, :PupilOPDCompositionNode,
            :PupilOPDCompositionNodeConfig, :PyramidRateNode, :PyramidRateNodeConfig,
            :PixelMTFNode, :PixelMTFNodeConfig,
            :PixelIntegrationNode, :PixelIntegrationNodeConfig,
            :ShackHartmannRateNode,
            :ShackHartmannRateNodeConfig, :prepared_graph_node,
            :prepare_differential_intensity, :differential_intensity!,
            :PreparedGraphOutputSnapshot, :prepare_graph_output_snapshot,
            :try_snapshot!, :poll_snapshot!,
            :snapshot_values, :snapshot_metadata, :release_snapshot!,
            :reset_snapshot!,
            :graph_node_configuration,
            :compose_proper_camera_graph,
            :compiled_optical_paths_node_factory,
        ),
        public_extension =
        (
            :GraphNodeCaptureSafe, :GraphNodeCaptureUnsupported, :enqueue_graph_node!,
            :graph_node_capture_capability, :graph_node_ports, :graph_port_contract,
            :graph_node_bindings, :optical_sampling_requires_step,
            :prepare_graph_node, :reset_graph_node!, :step_graph_node!,
        ),
    ),
)

@testset "Reviewed supported API allowlists" begin
    @test filter! === Base.filter!
    @test Calibration.CPUBuildBackend() isa Calibration.AbstractBuildBackend
    @test AdaptiveOpticsSim.Backends === Backends
    @test AdaptiveOpticsSim.Optics === Optics
    @test AdaptiveOpticsSim.Detectors === Detectors
    @test AdaptiveOpticsSim.Atmospheres === Atmospheres
    @test AdaptiveOpticsSim.AlgorithmGraphs === AlgorithmGraphs
    @test AdaptiveOpticsSim.Simulations === Simulations
    for (owner, contract) in pairs(REVIEWED_SUPPORTED_API)
        mod = owner === :AdaptiveOpticsSim ? AdaptiveOpticsSim :
            getfield(AdaptiveOpticsSim, owner)
        exported = vcat(collect(contract.exported_routine),
            collect(contract.exported_integration))
        qualified = vcat(collect(contract.public_advanced),
            collect(contract.public_extension))
        declared = vcat(exported, qualified)
        if mod in (Backends, Optics, Detectors, Atmospheres, WavefrontSensors, Tomography)
            misplaced = filter(declared) do name
                value = getfield(mod, name)
                # Atmospheres extends the optical propagation interface.
                expected = mod === Atmospheres && name === :propagate! ? Optics : mod
                (value isa Function || value isa Type) && parentmodule(value) !== expected
            end
            @test isempty(misplaced)
        end
        if mod in (WavefrontSensors, Tomography)
            @test isempty(filter(name -> isdefined(AdaptiveOpticsSim, name), declared))
        end
        for name in declared
            value = getfield(mod, name)
            if value isa Type && isabstracttype(value)
                @test startswith(string(name), "Abstract")
            elseif value isa Function
                @test occursin(r"^[a-z][a-z0-9_]*!?$", string(name))
            end
        end
        @test length(exported) == length(unique(exported))
        @test length(qualified) == length(unique(qualified))
        @test isempty(intersect(exported, qualified))
        @test Set(exported) == Set(filter(name ->
            name !== nameof(mod) && Base.isexported(mod, name),
            names(mod; all=true)))
        @test Set(qualified) == Set(filter(name ->
            Base.ispublic(mod, name) && !Base.isexported(mod, name),
            names(mod; all=true)))
    end
end

@testset "Retired root bindings" begin
    retired = (
        :Plant,
        :ProfileBundle,
        :Workspace,
        :ensure_psf_buffers!,
        :Telemetry,
        :TelemetryRow,
        :ClosedLoopTrace,
        :ClosedLoopTraceRow,
        :write_telemetry_csv,
        :Ensembles,
        :AbstractExecutionPolicy,
        :SequentialExecution,
        :ThreadedExecution,
        :BackendStreamExecution,
        :DeterministicExecution,
        :AcceleratedKernelsExecution,
        :DaggerExecution,
        :SimulationEnsemble,
        :run_ensemble!,
        :ensemble_members,
        :execution_policy,
        :ensemble_ownership_roots,
        :init_ensemble_scheduler,
        :execute_ensemble!,
        :init_execution_state,
        :Control,
        :RuntimeCommandLayout,
        :RuntimeCommandSegment,
        :CompositeControllableOptic,
        :update_command!,
        :AbstractControlSimulation,
        :AOSimulation,
        :ClosedLoopRuntime,
        :ControlLoopScenario,
        :CPUHILExecutionPlan,
        :DeviceResidentExecutionPlan,
        :RuntimeOutputRequirements,
        :SharedOpticalRuntime,
        :wfs_source,
        :science_source,
        :synchronize_runtime!,
        :plane_device,
        :AbstractPlaneDevice,
        :HostPlaneDevice,
        :AcceleratorPlaneDevice,
    )
    @test isempty(filter(name -> isdefined(AdaptiveOpticsSim, name), retired))
end

@testset "Qualified Zemax ghost inspection" begin
    for name in (:GhostCandidate, :ghost_candidates)
        @test Base.ispublic(Optics.Zemax, name)
        @test !Base.isexported(Optics.Zemax, name)
    end
end
