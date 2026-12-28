"""
    AlgorithmGraphs

Compose complete frames from scientific node adapters. GraphCore owns
the scheduler and the interfaces implemented by each adapter.
"""
module AlgorithmGraphs

include("core/core.jl")

# Keep the public API and all adapter methods on the scheduler's generics.
import .GraphCore:
    AlgorithmGraphError, AlgorithmNodeDefinition, AlgorithmGraphDefinition,
    AlgorithmLink, DelayedAlgorithmLink, GraphInputDefinition, GraphOutputDefinition,
    PreparedAlgorithmGraph, GraphStepTicket,
    StreamGraphExecution, GroupedStreamGraphExecution, CapturedGraphExecution,
    ThreadedGraphExecution, ThreadedNodeError,
    profile_graph_costs, graph_node_cost_key,
    GraphCPUDiagnostics, graph_execution_report, graph_trace, reset_graph_trace!,
    graph_timeline, write_graph_dot,
    GraphCPUBudget, tune_graph_cpu, with_graph_budget, replay_graph_cpu!,
    algorithm_node, algorithm_graph, graph_input, graph_output, link, delayed_link,
    sparse_parameter, graph_input_contract, graph_output_contract,
    prepare_algorithm_graph, prepared_graph_node, copyto_graph_input!,
    step_graph_async!, wait_graph_step!, step_graph!, reset_graph!,
    graph_name, graph_step_sequence, graph_step_pending, graph_failed,
    graph_execution_policy, captured_graph_node_count,
    graph_port_contract, graph_node_ports, prepare_graph_node, step_graph_node!,
    enqueue_graph_node!, reset_graph_node!, graph_node_capture_capability,
    GraphNodeCaptureSafe, GraphNodeCaptureUnsupported

# Internal contracts used by native nodes, boundaries and optional extensions.
import .GraphCore:
    AlgorithmPortReference, PreparedGraphNode, _GraphPortFormat,
    _boundary_name, _node_name, _node_type, _port_direction, _port_name, _port_role,
    _require_unique_names, _validate_link_binding, _prepare_output_nodes, _prepare_with_reuse,
    _requires_graph_capture, enqueue_captured_graph_node!,
    _preflight_captured_graph_node!, _enqueue_captured_graph_node_status!,
    _complete_captured_graph_node!, _reset_nodes!,
    _PreparedCapturedGraphExecution, _PreparedStreamGraphExecution,
    _PreparedGroupedStreamGraphExecution, _synchronize_graph!,
    _submit_graph_step!, _finish_pending_graph_step!, _step_graph!

using FixedSizeArrays: FixedSizeVector, FixedSizeVectorDefault, FixedSizeMatrixDefault
using KernelAbstractions
using SHA: sha256
import ..AdaptiveOpticsSim: AbstractAdaptiveOpticsSimError
import ..Backends
import ..Optics
import ..Backends:
    AbstractComputeDevice,
    AcceleratorComputeDevice,
    AcceleratorStyle,
    HostComputeDevice,
    ScalarCPUStyle,
    _prepare_graph_rng,
    _prepare_mul_coefficients,
    _launch_prepared_device_graph!,
    _reset_graph_rng!,
    _synchronize_context!,
    _synchronize_context_blocking!,
    _with_prepared_device_execution_context,
    allocate_device_array,
    compute_device,
    compute_device_backend,
    copyto_backend_async!,
    execution_style,
    launch_kernel!,
    launch_kernel_async!
import ..Calibration:
    ModalOPDExpansionPlan,
    combine_basis!
import ..Atmospheres
import ..Atmospheres:
    MultiLayerAtmosphereDefinition,
    SpatialAORejection,
    _prepare_spatial_ao_rejection,
    _apply_spatial_ao_rejection!,
    _enqueue_moving_screen_replay!,
    _preflight_atmosphere_replay_step,
    _prepare_moving_screen_replay,
    _render_atmosphere_async!,
    _reset_multilayer_atmosphere!,
    _reset_moving_screen_replay!,
    advance_by!,
    prepare_atmosphere_renderer,
    prepare_timed_atmosphere
import ..Optics:
    ActuatorGridTopology,
    influence_model,
    MetricCoordinates,
    IntegratedSpectralChannel,
    DenseInfluenceMatrix,
    CompositeDMActuatorModel,
    ClippedActuators,
    ActuatorHealthMap,
    AbstractDMActuatorModel,
    AngularCoordinates,
    CellIntegratedMeasure,
    DeformableMirror,
    GaussianInfluenceOperator,
    DetectorPlane,
    GaussianInfluenceWidth,
    IncoherentIntensityAddition,
    IntensityMap,
    LinearStaticActuators,
    MeasuredInfluenceFunctions,
    MonochromaticChannel,
    NormalizedPupilCoordinates,
    OpticalPlaneMetadata,
    PhotonRateNormalization,
    PupilFunction,
    SampledActuatorTopology,
    Source,
    TelescopeDefinition,
    _update_dm_surface_async!,
    actuator_model,
    command_storage,
    photon_irradiance,
    prepare_telescope,
    set_command!,
    surface_opd,
    update_surface!
import ..Detectors:
    CCDSensor,
    CMOSSensor,
    Detector,
    EMCCDSensor,
    GlobalShutter,
    AbstractNoiseModel,
    NoiseNone,
    NoisePhoton,
    NoisePhotonReadout,
    NoiseReadout,
    NullFrameResponse,
    SaturatingFrameNonlinearity,
    NullPersistence,
    NullFrameNonlinearity,
    InGaAsSensor,
    HgCdTeAvalancheArraySensor,
    ConditionalGammaAvalancheMultiplication,
    ClippedGaussianAvalancheMultiplicationApproximation,
    ExponentialPersistence,
    _complete_enqueued_detector_acquisition!,
    _copy_frame!,
    _enqueue_detector_acquisition!,
    _preflight_enqueued_detector_acquisition!,
    _supports_enqueued_detector_acquisition,
    capture!,
    acquisition_detector,
    acquisition_state,
    output_frame,
    prepare_detector_acquisition,
    reset_integration!
import ..WavefrontSensors:
    _pyramid_face_shifts_pixels,
    Diffractive,
    AbstractPyramidModulationPropagationStrategy,
    NoPreparedFourPupilLGS,
    PyramidModulationBatchWorkspace,
    PyramidOpticalFrontEnd,
    PyramidPupilTiltStrategy,
    _prepare_pyramid,
    ShackHartmannWFS,
    enqueue_wfs_optical_products!,
    form_wfs_optical_products!,
    prepare_wfs_optics,
    shack_hartmann_optics,
    photon_rate_map

include("model_time_values.jl")
include("model_time.jl")

include("nodes/layered_pupil.jl")
include("nodes/modal_opd.jl")
include("nodes/atmosphere.jl")
include("nodes/deformable_mirror.jl")
include("nodes/pupil_opd.jl")
include("nodes/wavefront_sensors.jl")
include("nodes/detectors.jl")
include("nodes/second_order_response_node.jl")
include("nodes/ingaas_detector_node.jl")
include("nodes/hgcdte_avalanche_detector_node.jl")
include("nodes/pixel_mtf_node.jl")
include("nodes/proper_node.jl")
include("nodes/ideal_pupil_relay.jl")
include("nodes/optical_train.jl")
include("nodes/pixel_integration_node.jl")
include("nodes/detector_frame_layout_node.jl")

include("node_defaults.jl")
include("configuration/graph_files.jl")
include("configuration/temporal_mirror.jl")
include("configuration/proper_camera_graph.jl")

include("boundaries/hil_boundary.jl")
include("boundaries/calibration_boundary.jl")
include("boundaries/output_snapshot.jl")
include("boundaries/external_pupil.jl")
include("boundaries/external_frame.jl")
include("boundaries/external_sample.jl")

include("api.jl")

end # module AlgorithmGraphs
