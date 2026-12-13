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
    P<:Union{InteractionMatrices.ZonalPushPullPlan,InteractionMatrices.HadamardPushPullPlan},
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

_mirror_probes(::Nothing, commands) = transpose(commands)
function _mirror_probes(basis::ModalBasis, commands)
    matrix = modal_to_command(basis)
    backend(matrix) isa CPUBackend ||
        throw(UnsupportedAlgorithm("push–pull acquisition requires a CPU modal basis"))
    size(matrix, 2) == size(commands, 2) ||
        throw(DimensionMismatchError("probe count must match the modal basis columns"))
    eltype(matrix) === eltype(commands) ||
        throw(InvalidConfiguration("modal basis and mirror precision must match"))
    all(isfinite, matrix) || throw(InvalidConfiguration("modal basis must be finite"))
    probes = matrix * transpose(commands)
    all(isfinite, probes) || throw(InvalidConfiguration("nonfinite modal probe commands"))
    return probes
end

"""
    push_pull_observations(measure!, dm, measurement, pupil, probe[, basis])

Acquire a CPU cycle from an `AdaptiveOpticsCalibration.ProbeBases.ZonalPushPull`
or `HadamardPushPull` method. The optional `ModalBasis` maps probe coordinates
to mirror commands. The probe already supplies signed amplitudes, so the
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
    backend(dm.state.coefs) isa CPUBackend && backend(probe.amplitudes) isa CPUBackend &&
        backend(pupil.opd) isa CPUBackend ||
        throw(UnsupportedAlgorithm("push–pull acquisition requires CPU storage"))
    T = eltype(dm.state.coefs)
    Base.require_one_based_indexing(probe.amplitudes)
    amplitudes = Vector{T}(probe.amplitudes)
    generation, estimation = _probe_methods(probe, amplitudes)
    count = _interaction_measurement_length(measurement, pupil)
    eltype(pupil.opd) === T && eltype(measurement_storage(measurement)) === T ||
        throw(InvalidConfiguration("mirror, pupil and WFS precision must match"))
    plan = AdaptiveOpticsCalibration.prepare(estimation,
        InteractionMatrices.ResponseSpecification(count))
    sequence = AdaptiveOpticsCalibration.process(
        AdaptiveOpticsCalibration.prepare(generation), nothing)
    commands = _mirror_probes(basis, ProbeBases.probe_commands(sequence))
    raw = interaction_matrix(measure!, dm, measurement, pupil, commands; amplitude=one(T))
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
