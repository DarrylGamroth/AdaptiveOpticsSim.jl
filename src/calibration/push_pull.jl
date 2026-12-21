"""
    PushPullObservations

One simulated response cycle and its matching AOC estimator. `responses`
has one row per exposure in signed order and one column per measurement.
`units` and `metadata` describe the WFS measurement. `plan` contains the
probe amplitudes in the mirror's precision. The cycle owns its response
storage and does not borrow the WFS buffer.
"""
struct PushPullObservations{
    R<:AbstractMatrix,
    P<:AdaptiveOpticsCalibration.AbstractCalibrationPlan,
    U,
    M<:WFSMeasurementMetadata,
}
    responses::R
    plan::P
    units::U
    metadata::M
end

const StructuredProbe = Union{ProbeBases.ZonalPushPull,ProbeBases.HadamardPushPull}

_probe_methods(::ProbeBases.ZonalPushPull, a) =
    (ProbeBases.ZonalPushPull(a), InteractionMatrices.ZonalPushPull(a))
_probe_methods(::ProbeBases.HadamardPushPull, a) =
    (ProbeBases.HadamardPushPull(a), InteractionMatrices.HadamardPushPull(a))

# One caller-local buffer for staging modal commands. The immutable plan
# retains no measurement or mirror binding.
struct SignedCommands{P,M} <: AbstractCalibrationCommandPlan
    probes::P
    transform::M
end

calibration_command_count(plan::SignedCommands) = plan.probes.exposure_count
calibration_command_storage(plan::SignedCommands) = plan.transform

function stage_calibration_command!(coefs, plan::SignedCommands{P,Nothing}, k::Int,
        amplitude) where {P}
    return AdaptiveOpticsCalibration.process!(coefs, plan.probes, k)
end

_command_scratch(plan::SignedCommands{P,<:AbstractMatrix}, coefs) where {P} =
    similar(coefs, plan.probes.corrector_count)

function stage_calibration_command!(coefs, plan::SignedCommands, k::Int, amplitude,
        modal::AbstractVector)
    AdaptiveOpticsCalibration.process!(modal, plan.probes, k)
    mul!(coefs, plan.transform, modal)
    all(isfinite, coefs) || throw(InvalidConfiguration("nonfinite modal probe commands"))
    return coefs
end

function _signed_commands(probes, ::Nothing, coefs)
    probes.corrector_count == length(coefs) ||
        throw(DimensionMismatchError("probe width must match mirror commands"))
    return SignedCommands(probes, nothing)
end

function _signed_commands(probes, basis::ModalBasis, coefs)
    matrix = modal_to_command(basis)
    size(matrix) == (length(coefs), probes.corrector_count) ||
        throw(DimensionMismatchError("probe count must match the modal basis columns"))
    compute_device(matrix) == compute_device(coefs) && eltype(matrix) === eltype(coefs) ||
        throw(InvalidConfiguration("modal basis and mirror must share precision and device"))
    Base.mightalias(matrix, coefs) &&
        throw(InvalidConfiguration("modal transform must not alias mirror commands"))
    all(isfinite, matrix) || throw(InvalidConfiguration("modal basis must be finite"))
    return SignedCommands(probes, matrix)
end

_calibration_target(::ScalarCPUStyle, coefs, spec) = spec
_calibration_target(::AcceleratorStyle, coefs, spec) =
    AdaptiveOpticsCalibration.KernelExecution(spec, KernelAbstractions.get_backend(coefs))

"""
    push_pull_observations(measure!, dm, measurement, pupil, probe[, basis])

Acquire a cycle on the mirror device from an `AdaptiveOpticsCalibration.ProbeBases.ZonalPushPull`
or `HadamardPushPull` method. The optional `ModalBasis` maps probe coordinates
to mirror commands. Only one signed exposure is staged at a time. The probe supplies amplitudes, so the
acquisition multiplier is one. The mirror, pupil and measurement buffer
must have the same floating-point element type. The callback and restoration
follow `interaction_matrix(measure!, dm, measurement, pupil)`. Commands are
absolute perturbations around zero. Each exposure replaces the pupil OPD
with the mirror surface. The original mirror and pupil are restored afterward.

Pass the observations to `interaction_matrix` and check the returned AOC
product's status before using it for reconstruction.
"""
function push_pull_observations(measure!, dm::DeformableMirror,
    measurement::WFSMeasurement, pupil::PupilFunction, probe::StructuredProbe,
    basis::Union{Nothing,ModalBasis}=nothing)
    T = eltype(dm.state.coefs)
    Base.require_one_based_indexing(probe.amplitudes)
    backend(probe.amplitudes) isa CPUBackend ||
        throw(UnsupportedAlgorithm("probe specifications must use host storage"))
    generation, estimation = _probe_methods(probe, Vector{T}(probe.amplitudes))
    return _acquire_probes(measure!, dm, measurement, pupil, generation, estimation,
        nothing, basis)
end

"""
    push_pull_observations(measure!, dm, measurement, pupil, probe, geometry)

Acquire spatial sinusoidal probes in sine/cosine order. Each decoded column
is the response to one normalized direction per command unit. Supply positions,
frequencies and amplitudes in the mirror precision.
"""
function push_pull_observations(measure!, dm::DeformableMirror,
        measurement::WFSMeasurement, pupil::PupilFunction,
        probe::ProbeBases.SpatialSinusoidalPushPull,
        geometry::ProbeBases.SpatialSinusoidalSpecification)
    T = eltype(dm.state.coefs)
    eltype(probe.amplitudes) === eltype(geometry.actuator_positions) ===
        eltype(geometry.spatial_frequencies) === T ||
        throw(InvalidConfiguration("spatial probe precision must match the DM"))
    return _acquire_probes(measure!, dm, measurement, pupil, probe,
        InteractionMatrices.ZonalPushPull(probe.amplitudes), geometry, nothing)
end

function _acquire_probes(measure!, dm, measurement, pupil, generation, estimation,
        geometry, basis; decode=false)
    coefs = dm.state.coefs
    T = eltype(coefs)
    style = execution_style(coefs)
    count = _interaction_measurement_length(measurement, pupil)
    eltype(pupil.opd) === T && eltype(measurement_storage(measurement)) === T ||
        throw(InvalidConfiguration("mirror, pupil and WFS precision must match"))
    spec = InteractionMatrices.ResponseSpecification(count)
    probes = AdaptiveOpticsCalibration.prepare(ProbeBases.ProbeBlocks(generation),
        _calibration_target(style, coefs, geometry))
    commands = _signed_commands(probes, basis, coefs)
    if !isnothing(commands.transform)
        for source in (dm.state.opd, dm.state.actuator_coefs, pupil.opd)
            Base.mightalias(commands.transform, source) &&
                throw(InvalidConfiguration("modal transform aliases mutable optical storage"))
        end
    end
    if decode
        plan = AdaptiveOpticsCalibration.prepare(InteractionMatrices.PairwiseDecode(estimation),
            (spec, coefs))
        # Validate measurement and command bindings without an exposure table.
        validate_interaction_matrix_output(nothing, dm, measurement, pupil, commands)
        return _acquisition_cycle(measure!, dm, measurement, pupil, commands, one(T), true) do read!
            AdaptiveOpticsCalibration.process(plan, read!)
        end
    end
    plan = AdaptiveOpticsCalibration.prepare(estimation, _calibration_target(style, coefs, spec))
    out = similar(pupil.opd, count, probes.exposure_count)
    raw = _fill_interaction_matrix!(measure!, out, dm, measurement, pupil, commands,
        one(T); restore_measurement=true)
    # Acquisition stores exposures as columns. AOC processes exposure rows.
    return PushPullObservations(transpose(raw.matrix), plan,
        measurement_units(measurement), measurement_metadata(measurement))
end

"""
    interaction_matrix(observations::PushPullObservations)

Estimate the measurement-by-coordinate derivative with the prepared AOC
plan. Require the status
`AdaptiveOpticsCalibration.InteractionMatrices.StructuredValid`
before reading the matrix with
`AdaptiveOpticsCalibration.InteractionMatrices.interaction_matrix(result)`.
"""
function interaction_matrix(observations::PushPullObservations)
    return AdaptiveOpticsCalibration.process(observations.plan, observations.responses)
end

"""
    prepare_projected_reconstruction(observations, covariance, nuisance;
        valid, rtol, folded=false, command_modes=nothing, calibration_slopes=nothing)

Decode signed observations and prepare an AOC projected action on their backend.
Supply host covariance in squared measurement units, nuisance directions and
a Boolean mask in WFS order. Give exactly one command basis in the probed
coordinates or its unsuppressed sensor responses. Folding removes that span
from the returned correction. A modal acquisition yields modal coefficients.

Preparation copies the decoded device derivative to the host for the fit.
Use AOC `process!` with a residual measurement vector in the original units.
The caller owns reference subtraction, command sign and feedback.
"""
function prepare_projected_reconstruction(observations::PushPullObservations,
        covariance, nuisance; valid, rtol, folded=false, command_modes=nothing,
        calibration_slopes=nothing)
    product = interaction_matrix(observations)
    product.status === InteractionMatrices.StructuredValid ||
        throw(InvalidConfiguration("invalid projected calibration response: $(product.status)"))
    response = InteractionMatrices.interaction_matrix(product)
    host = prepare_build_matrix(default_runtime_calibration_build_backend(response), response)
    inputs = _AOC_RECONSTRUCTORS.ProjectedReconstructorInputs(host, covariance, nuisance;
        valid, command_modes, calibration_slopes)
    method = _AOC_RECONSTRUCTORS.ProjectedAction(; rtol, folded)
    return AdaptiveOpticsCalibration.prepare(method, (inputs, response))
end

"""
    interaction_matrix(measure!, dm, measurement, pupil, probe[, basis])

Decode a signed zonal or Hadamard cycle directly into an AOC derivative
product. Only two response vectors are staged. The physical state is
restored on all exits. Use push_pull_observations for exposure replay.
"""
function interaction_matrix(measure!, dm::DeformableMirror, measurement::WFSMeasurement,
        pupil::PupilFunction, probe::StructuredProbe, basis::Union{Nothing,ModalBasis}=nothing)
    T = eltype(dm.state.coefs)
    Base.require_one_based_indexing(probe.amplitudes)
    backend(probe.amplitudes) isa CPUBackend ||
        throw(UnsupportedAlgorithm("probe specifications must use host storage"))
    generation, estimation = _probe_methods(probe, Vector{T}(probe.amplitudes))
    return _acquire_probes(measure!, dm, measurement, pupil, generation, estimation,
        nothing, basis; decode=true)
end

"""
    prepare_influence_correction(dm, commands, wavefronts; rtol, max_rank, local_correction=nothing)

Fit a bounded empirical residual to measured OPD columns in metres after
applying the nominal mirror and optional local influence correction. Supply
command columns and wavefronts in the mirror precision and storage backend.
Returns an AOC forward action with an adjoint. The mirror geometry and local
map are borrowed read-only. Validate on independent commands before use.
"""
function prepare_influence_correction(dm::DeformableMirror, commands::AbstractMatrix,
        wavefronts::AbstractMatrix; rtol, max_rank, local_correction=nothing)
    R = AdaptiveOpticsCalibration.Reconstructors
    A = dm.state.modes
    for array in (commands, wavefronts)
        compute_device(array) == compute_device(dm.state.coefs) ||
            throw(InvalidConfiguration("calibration device mismatch"))
    end
    method = R.EmpiricalCorrection(; rtol, max_rank)
    plan = AdaptiveOpticsCalibration.prepare(method, (A, local_correction))
    fitted = AdaptiveOpticsCalibration.process(plan, (commands, wavefronts))
    return AdaptiveOpticsCalibration.prepare(R.ResidualAction(), fitted)
end

"""
    prepare_projected_reconstruction(response, variances, nuisance, trial;
        valid, rtol, scale=nothing, folded=false, command_modes=nothing, block_size=1)

Use backend arrays and a real response operator in measurement-by-command
order. Supply the unsuppressed whitened spectral scale for a restricted
trial. See AOC ProjectedTrial for rank and coupling diagnostics.
"""
function prepare_projected_reconstruction(response::AbstractMatrix, variances::AbstractVector,
        nuisance::AbstractMatrix, trial::AbstractMatrix; valid, rtol, scale=nothing,
        folded=false, command_modes=nothing, block_size=1)
    R = _AOC_RECONSTRUCTORS
    options = block_size == 1 ? (;) : (; block_size)
    spec = R.ProjectedTrial(response, variances, nuisance, trial;
        valid, scale, command_modes, options...)
    return AdaptiveOpticsCalibration.prepare(R.ProjectedAction(; rtol, folded), spec)
end
