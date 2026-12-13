"""
Physical meaning of one real modal coefficient at the selected input plane.
OPD and normal-incidence mirror displacement are metres, phase is radians,
amplitude is a fractional change, and field modes are additive complex cell
amplitudes. Supplied mode shapes are never rescaled or reordered.
"""
@enum FieldPerturbation begin
    OPDPerturbation
    SurfaceDisplacement
    PhasePerturbation
    FractionalAmplitude
    AdditiveField
end

"""Complex reference field and tangent columns in column-major sample order."""
struct FieldResponse{I,F,G}
    input_metadata::I
    perturbation::FieldPerturbation
    reference::F
    response::G
end

struct _FieldDerivative{F,M,O,S}
    incident::F
    model::M
    reference::O
    perturbation::FieldPerturbation
    factor::S
    tangent::F
    output::O
end

function _perturbation_factor(kind, λ, ::Type{T}) where {T}
    kind == PhasePerturbation && return Complex{T}(im)
    kind == OPDPerturbation && return Complex{T}(0, 2π / λ)
    kind == SurfaceDisplacement && return Complex{T}(0, 4π / λ)
    return one(Complex{T})
end

"""
    prepare_field_response(field, model, perturbation)

Freeze the operating field at a selected plane and propagate it through a
complex-linear suffix. The suffix must have fixed optical coefficients and
no intensity conversion, normalization by live power or state evolution.
For a perturbation at an interior plane propagate the prefix first and pass
its output here. Use one owner per wavelength. Calls share the model's scratch.

Use [`field_response!`](@ref) to propagate directions without assembling a
matrix, or [`linearize`](@ref) to assemble a small sampled basis.
"""
function prepare_field_response(field::ElectricField, model::AbstractPropagationModel,
        perturbation::FieldPerturbation)
    _require_model_match(field, model)
    return _prepare_field_response(field, model, propagation_output_metadata(model), perturbation)
end

function _prepare_field_response(field, model, output_metadata, perturbation)
    λ = electric_field_wavelength(field.metadata.spectral)
    k = _perturbation_factor(perturbation, λ, real(eltype(field.values)))
    isfinite(k) || throw(InvalidConfiguration("phase scale exceeds field precision"))
    return _with_compute_device(field.metadata.device) do
        incident = ElectricField(field.metadata, copy(field.values))
        tangent = ElectricField(field.metadata, similar(incident.values))
        reference = _allocate_propagation_output(field, output_metadata)
        output = _allocate_propagation_output(field, output_metadata)
        propagate!(reference, incident, model)
        _FieldDerivative(incident, model, reference, perturbation, k, tangent, output)
    end
end

function _check_field_modes(owner, modes)
    Base.require_one_based_indexing(modes)
    a = owner.incident
    size(modes, 1) == length(a.values) && size(modes, 2) > 0 ||
        throw(DimensionMismatchError("mode columns must span the selected input plane"))
    T = real(eltype(a.values))
    (eltype(modes) === T || (owner.perturbation == AdditiveField &&
        eltype(modes) === Complex{T})) ||
        throw(InvalidConfiguration("incompatible precision or complex mode for a real perturbation"))
    compute_device(modes) == a.metadata.device ||
        throw(InvalidConfiguration("modes and field must share a device"))
end

"""
    field_response!(out, owner, direction)

Write Gc for the supplied *sampled* direction (one matrix on the incident
grid). For a DM use its realized OPD change with `OPDPerturbation`.
The complex output is a derivative, without the reference field.
"""
function field_response!(out::ElectricField, owner::_FieldDerivative, direction::AbstractMatrix)
    size(direction) == size(owner.incident.values) ||
        throw(DimensionMismatchError("direction must match the selected plane"))
    _check_field_modes(owner, reshape(direction, :, 1))
    out.metadata == owner.reference.metadata ||
        throw(InvalidConfiguration("derivative output has incompatible optical metadata"))
    any(a -> Base.mightalias(out.values, a.values),
        (owner.incident, owner.reference, owner.tangent)) &&
        throw(InvalidConfiguration("directional output must not change the reference or tangent"))
    return _propagate_direction!(out, owner, direction)
end

function _propagate_direction!(out, owner, direction)
    a, du = owner.incident.values, owner.tangent.values
    if owner.perturbation == AdditiveField
        du .= direction
    else
        # Apply the scale after the spatial mode. For OPD, dE = F(i k A m).
        du .= (a .* direction) .* owner.factor
    end
    return propagate!(out, owner.tangent, owner.model)
end

"""
    linearize(owner, modes; max_bytes=typemax(Int))
    linearize(owner, dm; max_bytes=typemax(Int))

Return a [`FieldResponse`](@ref) with one column per supplied mode. Each
input column contains the vectorized mode in the incident plane. The dense
response requires `sizeof(complex sample) * npixels * nmodes` bytes, checked
against `max_bytes` before allocation. For a DM, columns differentiate with
respect to **applied** actuator coefficients via the actuator-to-OPD matrix.
Nonlinear actuator limits must be accounted for before using these columns.
"""
function linearize(owner::_FieldDerivative, modes::AbstractMatrix; max_bytes=typemax(Int))
    _check_field_modes(owner, modes)
    out = owner.output.values
    bytes = Base.checked_mul(sizeof(out), size(modes, 2))
    bytes <= max_bytes || throw(InvalidConfiguration(
        "response needs $bytes bytes; use field_response! for one direction at a time"))
    G = similar(out, length(out), size(modes, 2))
    for j in axes(modes, 2)
        m = reshape(view(modes, :, j), size(owner.incident.values))
        _propagate_direction!(owner.output, owner, m)
        copyto!(view(G, :, j), vec(out))
    end
    synchronize_backend!(execution_style(G))
    return FieldResponse(owner.incident.metadata, owner.perturbation, owner.reference, G)
end

function linearize(owner::_FieldDerivative, dm::DeformableMirror; kwargs...)
    owner.perturbation == OPDPerturbation || throw(InvalidConfiguration(
        "the DM influence matrix maps applied coefficients directly to OPD"))
    size(surface_opd(dm)) == size(owner.incident.values) ||
        throw(DimensionMismatchError("DM and incident grid sizes must agree"))
    return linearize(owner, sampled_influence_matrix(dm); kwargs...)
end

"""
    intensity_jacobian!(J, response)

Write the derivative of cell intensity for real coefficients,
`J[p,j] = 2 real(conj(E₀[p]) G[p,j])`. It vanishes at a perfect null even
when the leading intensity change `abs2(G*c)` is nonzero.
"""
function intensity_jacobian!(J::AbstractMatrix, response::FieldResponse)
    G, E = response.response, vec(response.reference.values)
    Base.require_one_based_indexing(J)
    size(J) == size(G) || throw(DimensionMismatchError("Jacobian size must match the field response"))
    eltype(J) === real(eltype(G)) && compute_device(J) == compute_device(G) ||
        throw(InvalidConfiguration("Jacobian precision and device must match the field"))
    (Base.mightalias(J, G) || Base.mightalias(J, E)) &&
        throw(InvalidConfiguration("Jacobian must be separate from the field response"))
    @. J = 2 * real(conj(E) * G)
    synchronize_backend!(execution_style(J))
    return J
end
