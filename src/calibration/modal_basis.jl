#
# Modal basis construction
#
# This file builds the command-basis operators used for modal calibration and
# control.
#
# Supported constructions:
# - `InfluenceFunctionEigenbasis`: delegated sampled influence-function Gram
#   eigenbasis from AdaptiveOpticsCalibration
# - `KarhunenLoeveBasis`: finite-DM atmospheric covariance eigenbasis delegated
#   to AdaptiveOpticsCalibration after AOS constructs the physical covariance
#
# The resulting `M2C` operator maps modal coefficients to actuator commands,
# while `basis` stores the corresponding OPD modes on the pupil grid.
#
const _AOC_MODAL_BASES = AdaptiveOpticsCalibration.ModalBases

"""
    ModalBasis

Bundle the command-space and pupil-space representation of a modal basis.

- `M2C` maps modal coefficients to DM commands
- `basis` stores the corresponding basis vectors in flattened pupil form
- `projector` is an optional inverse/projection operator back into modal space
"""
struct ModalBasis{T<:AbstractFloat,
    M<:AbstractMatrix{T},
    B<:AbstractMatrix{T},
    P<:AbstractMatrix{T}}
    M2C::M
    basis::B
    projector::Union{Nothing,P}
end

function ModalBasis(
    modal_to_command::M,
    basis::B,
    ::Nothing,
) where {T<:AbstractFloat,M<:AbstractMatrix{T},B<:AbstractMatrix{T}}
    return ModalBasis{T,M,B,M}(modal_to_command, basis, nothing)
end

@inline modal_to_command(basis::ModalBasis) = basis.M2C
@inline sampled_basis(basis::ModalBasis) = basis.basis
@inline modal_projector(basis::ModalBasis) = basis.projector

function dm_basis(dm::DeformableMirror, tel::Telescope)
    n = tel.params.resolution
    n_modes = size(dm.state.modes, 2)
    return reshape(sampled_influence_matrix(dm), n, n, n_modes)
end

_command_modes(M::AbstractMatrix, V::AbstractMatrix) = M * V

function _command_modes(M::Union{Optics.GaussianInfluenceOperator{T},Optics.MeasuredMap{T}},
        V::AbstractMatrix{T}) where {T}
    Base.require_one_based_indexing(V)
    size(V, 1) == size(M, 2) ||
        throw(DimensionMismatchError("modal transform must match mirror coordinates"))
    modes = similar(M, T, (size(M, 1), size(V, 2)))
    for k in axes(V, 2)
        mul!(view(modes, :, k), M, view(V, :, k))
    end
    return modes
end

"""
    basis_from_m2c(dm, tel, M2C)

Apply the mirror influences to each mode-to-command column and return a cube with two
telescope sampling axes and one mode axis.
"""
function basis_from_m2c(dm::DeformableMirror, tel::Telescope, M2C::AbstractMatrix)
    n = tel.params.resolution
    basis_mat = _command_modes(dm.state.modes, M2C)
    return reshape(basis_mat, n, n, size(M2C, 2))
end

"""
    basis_projector(basis; method=..., build_backend=...)

Construct a projector from sampled basis vectors back into modal coefficients.

The configured Calibration method owns the inverse construction and its
rank-deficiency behavior. The accepted product is materialized on the selected
runtime backend.
"""
function basis_projector(basis::AbstractMatrix{T};
    method::_AOC_RECONSTRUCTORS.AbstractSVDInverse=
        _default_svd_inverse_method(T),
    build_backend::AbstractBuildBackend=
        default_runtime_calibration_build_backend(basis),
) where {T<:AbstractFloat}
    product = _prepare_svd_reconstructor(basis, method)
    return materialize_runtime_build_result(
        build_backend,
        basis,
        _AOC_RECONSTRUCTORS.reconstructor(product),
    )
end

function _modal_basis_projector(
    ::_AOC_MODAL_BASES.AbstractModalBasisMethod,
    basis::AbstractMatrix,
    ::Telescope,
)
    return basis_projector(basis)
end

function _modal_basis_projector(
    ::KarhunenLoeveBasis,
    basis::AbstractMatrix{T},
    tel::Telescope,
) where {T<:AbstractFloat}
    host_basis = prepare_build_matrix(CPUBuildBackend(), basis)
    support = vec(Array(pupil_mask(tel)))
    support_count = count(support)
    support_count > 0 || throw(InvalidConfiguration("pupil support must be nonempty"))
    weight = inv(T(support_count))
    host_projector = Matrix{T}(undef, size(host_basis, 2), size(host_basis, 1))
    @inbounds for sample in axes(host_basis, 1), mode in axes(host_basis, 2)
        host_projector[mode, sample] = support[sample] ?
            host_basis[sample, mode] * weight : zero(T)
    end
    return materialize_runtime_build_result(
        default_runtime_calibration_build_backend(basis),
        basis,
        host_projector,
    )
end

@inline _default_modal_mode_count(
    ::_AOC_MODAL_BASES.AbstractModalBasisMethod,
    dm::DeformableMirror,
) = size(dm.state.modes, 2)

@inline function _default_modal_mode_count(
    method::KarhunenLoeveBasis,
    dm::DeformableMirror,
)
    corrector_count = size(dm.state.modes, 2)
    return method.remove_piston ? max(corrector_count - 1, 1) : corrector_count
end

@inline _resolve_modal_mode_count(
    method::_AOC_MODAL_BASES.AbstractModalBasisMethod,
    dm::DeformableMirror,
    ::Nothing,
) = _default_modal_mode_count(method, dm)

@inline _resolve_modal_mode_count(
    ::_AOC_MODAL_BASES.AbstractModalBasisMethod,
    ::DeformableMirror,
    n_modes::Int,
) = n_modes

"""
    projected_atmospheric_opd_covariance(sampled_influences, pupil_support,
                                         resolution, sampling_m, atmosphere)

Construct the corrector-coordinate atmospheric OPD covariance used by the
finite-DM Karhunen–Loève calibration. The normalized pupil-supported influence
functions are transformed on a doubled periodic spectral grid. The von Kármán
phase spectrum uses cycles per metre and is converted to OPD at the
atmosphere's reference wavelength before frequency-cell quadrature.
"""
function projected_atmospheric_opd_covariance(
    sampled_influences::AbstractMatrix{T},
    pupil_support::AbstractVector{Bool},
    resolution::Int,
    sampling_m::T,
    atm::AbstractAtmosphere,
) where {T<:AbstractFloat}
    Base.require_one_based_indexing(sampled_influences, pupil_support)
    sample_count = Base.Checked.checked_mul(resolution, resolution)
    size(sampled_influences, 1) == sample_count || throw(DimensionMismatchError(
        "sampled influences must have one row per pupil-grid sample",
    ))
    length(pupil_support) == sample_count || throw(DimensionMismatchError(
        "pupil support must have one entry per pupil-grid sample",
    ))
    support_count = count(pupil_support)
    support_count > 0 || throw(InvalidConfiguration("pupil support must be nonempty"))
    isfinite(sampling_m) && sampling_m > zero(T) || throw(InvalidConfiguration(
        "pupil sampling must be positive and finite",
    ))
    all(isfinite, sampled_influences) || throw(InvalidConfiguration(
        "sampled influences must contain only finite values",
    ))

    corrector_count = size(sampled_influences, 2)
    spectral_resolution = Base.Checked.checked_mul(2, resolution)
    opd_psd = _opd_spectrum(resolution, sampling_m, atm)

    # Apply Fᴴ diag(PSD) F one input column at a time. The normalized
    # inverse transform needs the grid area to recover the adjoint of F.
    buffer = zeros(Complex{T}, spectral_resolution, spectral_resolution)
    fft_plan = plan_fft_backend!(buffer)
    inverse_plan = plan_ifft_backend!(buffer)
    support_weight = inv(T(support_count))
    offset = (spectral_resolution - resolution) ÷ 2
    frequency_step = inv(T(spectral_resolution) * sampling_m)
    scale = support_weight * T(length(buffer)) * frequency_step^2
    filtered = zeros(T, sample_count)
    covariance = Matrix{T}(undef, corrector_count, corrector_count)
    for k in 1:corrector_count
        fill!(buffer, zero(Complex{T}))
        for j in 1:resolution, i in 1:resolution
            r = (j - 1) * resolution + i
            if pupil_support[r]
                buffer[offset + i, offset + j] = support_weight * sampled_influences[r, k]
            end
        end
        execute_fft_plan!(buffer, fft_plan)
        buffer .*= opd_psd
        execute_fft_plan!(buffer, inverse_plan)
        for j in 1:resolution, i in 1:resolution
            r = (j - 1) * resolution + i
            filtered[r] = pupil_support[r] ? scale * real(buffer[offset + i, offset + j]) : zero(T)
        end
        mul!(view(covariance, :, k), adjoint(sampled_influences), filtered)
    end
    @inbounds for column in axes(covariance, 2)
        for row in 1:column
            value = (covariance[row, column] + covariance[column, row]) / T(2)
            covariance[row, column] = value
            covariance[column, row] = value
        end
    end
    return covariance
end

function atmospheric_spectrum_parameters(atm::KolmogorovAtmosphere)
    return atm.params.r0, atm.params.L0, atm.params.reference_wavelength_m
end

function atmospheric_spectrum_parameters(atm::MultiLayerAtmosphere)
    return atm.params.r0, atm.params.L0, atm.params.reference_wavelength_m
end

function atmospheric_spectrum_parameters(atm::AbstractAtmosphere)
    throw(InvalidConfiguration(
        "atmospheric spectrum parameters are not defined for $(typeof(atm))",
    ))
end

"""
    modal_basis(dm, tel; ...)

Build the modal command basis used by AO calibration and control.

This returns both the modal-to-command operator and the sampled pupil-space
basis, with an optional projector back into modal coordinates.
"""
function modal_basis(dm::DeformableMirror, tel::Telescope;
    n_modes::Union{Nothing,Int}=nothing,
    projector::Bool=true,
    method::_AOC_MODAL_BASES.AbstractModalBasisMethod=
        _AOC_MODAL_BASES.InfluenceFunctionEigenbasis(),
    atm::Union{Nothing,AbstractAtmosphere}=nothing)
    resolved_mode_count = _resolve_modal_mode_count(method, dm, n_modes)
    M2C, basis = modal_basis_components(
        method,
        dm,
        tel,
        atm;
        n_modes=resolved_mode_count,
    )
    basis_mat = reshape(basis, :, size(basis, 3))
    proj = projector ? _modal_basis_projector(method, basis_mat, tel) : nothing
    return ModalBasis(M2C, basis_mat, proj)
end

function _materialize_modal_basis(product, sampled_influences::AbstractMatrix,
    tel::Telescope, n_modes::Int)
    build_backend = default_runtime_calibration_build_backend(sampled_influences)
    modal_to_command = materialize_runtime_build_result(
        build_backend,
        sampled_influences,
        _AOC_MODAL_BASES.modal_to_command(product),
    )
    sampled_modes = materialize_runtime_build_result(
        build_backend,
        sampled_influences,
        _AOC_MODAL_BASES.sampled_modes(product),
    )
    basis = reshape(
        sampled_modes,
        tel.params.resolution,
        tel.params.resolution,
        n_modes,
    )
    return modal_to_command, basis
end

# Host cold solve. Gaussian indexing uses the retained host geometry, even
# for a device mirror. Only selected modes and the command transform return
# to the mirror backend.
_host_influences(M::Optics.GaussianInfluenceOperator) = M
_host_influences(M::Optics.MeasuredMap) = Array(M)
_host_influences(M::AbstractMatrix) = prepare_build_matrix(CPUBuildBackend(), M)

function modal_basis_components(
    method::_AOC_MODAL_BASES.InfluenceFunctionEigenbasis,
    dm::DeformableMirror,
    tel::Telescope,
    ::Union{Nothing,AbstractAtmosphere};
    n_modes::Int,
)
    sampled_influences = dm.state.modes
    T = eltype(sampled_influences)
    host_influences = _host_influences(sampled_influences)
    support = vec(Array(pupil_mask(tel)))
    specification = _AOC_MODAL_BASES.SampledInfluenceBasisSpecification(
        size(host_influences, 1),
        size(host_influences, 2),
        n_modes,
        support,
        T,
    )
    plan = AdaptiveOpticsCalibration.prepare(method, specification)
    product = AdaptiveOpticsCalibration.process(plan, host_influences)
    return _materialize_modal_basis(product, dm.state.opd, tel, n_modes)
end

function modal_basis_components(method::KarhunenLoeveBasis, dm::DeformableMirror,
    tel::Telescope, ::Nothing;
    n_modes::Int)
    throw(InvalidConfiguration("KarhunenLoeveBasis requires an atmosphere"))
end

function modal_basis_components(method::KarhunenLoeveBasis, dm::DeformableMirror,
    tel::Telescope, atm::AbstractAtmosphere;
    n_modes::Int)
    sampled_influences = dm.state.modes
    host_influences = _host_influences(sampled_influences)
    support = vec(Array(pupil_mask(tel)))
    sampling_x, sampling_y = tel.aperture.sampling_m
    sampling_x == sampling_y || throw(InvalidConfiguration(
        "Karhunen–Loève spectral covariance requires square pupil sampling",
    ))
    projected_covariance = projected_atmospheric_opd_covariance(
        host_influences,
        support,
        tel.params.resolution,
        eltype(host_influences)(sampling_x),
        atm,
    )
    specification = _AOC_MODAL_BASES.KarhunenLoeveBasisSpecification(
        size(host_influences, 1),
        size(host_influences, 2),
        n_modes,
        support,
        eltype(host_influences),
    )
    plan = AdaptiveOpticsCalibration.prepare(method, specification)
    product = AdaptiveOpticsCalibration.process(
        plan,
        _AOC_MODAL_BASES.KarhunenLoeveBasisInputs(
            host_influences,
            projected_covariance,
        ),
    )
    return _materialize_modal_basis(product, dm.state.opd, tel, n_modes)
end

function _opd_spectrum(resolution, sampling_m::T, atm) where {T}
    spectral_resolution = Base.Checked.checked_mul(2, resolution)
    freqs = Vector{T}(undef, spectral_resolution)
    fftfreq!(freqs, spectral_resolution; d=sampling_m)
    radial_frequency = Matrix{T}(undef, spectral_resolution, spectral_resolution)
    @inbounds for column in 1:spectral_resolution, row in 1:spectral_resolution
        radial_frequency[row, column] = hypot(freqs[row], freqs[column])
    end
    r0, L0, reference_wavelength_m = atmospheric_spectrum_parameters(atm)
    opd_scale = (T(reference_wavelength_m) / T(2π))^2
    opd_psd = phase_spectrum(radial_frequency, T(r0), T(L0))
    opd_psd .*= opd_scale
    return opd_psd
end

"""
    partial_kl_basis(dm, tel, atm, seed; n_modes, rtol, max_iterations, block_size=1)

Find leading piston-free finite-mirror modes with a caller-supplied block
of starting command columns on the mirror device. Use independent starting
directions and oversample clustered modes. Return the AOC partial KL
product, including a synthesis plan, command columns, host variances and
residual. The spectral density is prepared on CPU. FFTs and large actions
use the mirror device, with reduced Ritz solves on CPU.
"""
function partial_kl_basis(dm::DeformableMirror, tel::Telescope, atm::AbstractAtmosphere,
        seed::AbstractMatrix{T}; n_modes, rtol, max_iterations, block_size::Int=1) where {T<:AbstractFloat}
    M = dm.state.modes
    n = tel.params.resolution
    sampling_x, sampling_y = tel.aperture.sampling_m
    sampling_x == sampling_y && sampling_x > 0 ||
        throw(InvalidConfiguration("KL requires positive square pupil sampling"))
    eltype(M) === T && compute_device(seed) == compute_device(dm.state.coefs) ||
        throw(InvalidConfiguration("KL seed must match mirror precision and device"))
    mask = similar(seed, Bool, n*n)
    copyto!(mask, vec(Array(pupil_mask(tel))))
    options = block_size == 1 ? (;) : (; block_size)
    method = _AOC_MODAL_BASES.PartialKL(n_modes; rtol, max_iterations, options...)
    plan = AdaptiveOpticsCalibration.prepare(method, (M, mask))
    psd = _opd_spectrum(n, T(sampling_x), atm)
    spectral = similar(seed, T, size(psd))
    copyto!(spectral, psd)
    width = min(block_size, size(seed, 2))
    width > 0 || throw(InvalidConfiguration("empty KL seed"))
    buffer = similar(seed, Complex{T}, 2n, 2n, width)
    forward = _plan_workspace_fft!(plan_fft_backend!, buffer, (1, 2))
    backward = _plan_workspace_fft!(plan_ifft_backend!, buffer, (1, 2))
    region = (div(n, 2) + 1):(div(n, 2) + n)
    scale = T(4n^2) * inv(T(2n) * T(sampling_x))^2
    function covariance!(out, x)
        fill!(buffer, zero(Complex{T}))
        k = size(x, 2)
        interior = view(buffer, region, region, 1:k)
        interior .= reshape(x, n, n, k)
        execute_fft_plan!(buffer, forward)
        buffer .*= spectral
        execute_fft_plan!(buffer, backward)
        reshape(out, n, n, k) .= scale .* real.(interior)
        return out
    end
    return AdaptiveOpticsCalibration.process(plan, (covariance!, seed))
end
