# AOC owns the linear algebra. Build geometry and noise conventions on the
# host once, then place coefficients on the requested execution backend.
function _model_projection(wfs::LGSWFSParams{T}, asterism::LGSAsterismParams) where {T}
    single, mask = sparse_gradient_matrix(valid_lenslet_support(wfs); over_sampling=2)
    gradient = SparseMatrixCSC{T,Int}(single)
    return blockdiag(ntuple(_ -> gradient, asterism.n_lgs)...), mask
end

_tomography_target(::Union{NativeBuildBackend,CPUBuildBackend}, spec) = spec
function _tomography_target(::GPUArrayBuildBackend{B}, spec) where {B}
    sample = _backend_array(B, eltype(spec.projection), 0)
    return AdaptiveOpticsCalibration.KernelExecution(spec, KernelAbstractions.get_backend(sample))
end

function _prepare_covariance_action(P, mask, atmosphere::TomographyAtmosphereParams{T},
        asterism::LGSAsterismParams{T}, wfs::LGSWFSParams{T}, tomography::TomographyParams{T},
        noise_model, scale, rtol, max_iterations, build_backend, radial_samples, fft_covariance, preconditioner_block, fit_action) where {T}
    _require_aoc_von_karman_precision(T)
    size(mask, 1) == size(mask, 2) || throw(DimensionMismatchError("grid mask must be square"))
    positions = findall(vec(mask))
    isempty(positions) && throw(InvalidConfiguration("empty tomography grid"))
    asterism.n_lgs > 0 || throw(InvalidConfiguration("at least one guide source required"))
    guide, fit = _cross_covariance_coordinates(atmosphere, asterism, wfs,
        tomography, size(mask, 1), positions)
    domain = AdaptiveOpticsCalibration.Tomography
    geometry = domain.VonKarmanCrossCovarianceSpecification(guide, fit,
        _fried_parameter(atmosphere), atmosphere.L0, atmosphere.fractional_cn2)
    variances(signal) = diag(tomography_noise_covariance(NativeBuildBackend(), noise_model, signal))
    spec = domain.VonKarmanTomographySpecification(geometry, P, variances;
        fit_weights=_equal_fit_source_weights(tomography), output_scale=scale)
    method = if fft_covariance || preconditioner_block != 1 || fit_action !== :direct
        domain.VonKarmanTomography(; rtol, max_iterations, radial_samples, preconditioner_block, fit_action,
            grid_mask=fft_covariance ? mask : nothing)
    elseif radial_samples === 0
        domain.VonKarmanTomography(; rtol, max_iterations)
    else
        domain.VonKarmanTomography(; rtol, max_iterations, radial_samples)
    end
    plan = AdaptiveOpticsCalibration.prepare(method, _tomography_target(build_backend, spec))
    return (; plan, grid_mask=copy(mask))
end

"""
    prepare_tomographic_reconstruction(ModelBasedTomography(), atmosphere,
        asterism, wfs, tomography; rtol, max_iterations, noise_model, build_backend)
    prepare_tomographic_reconstruction(InteractionMatrixTomography(), P, grid_mask,
        atmosphere, asterism, wfs, tomography; rtol, max_iterations, noise_model, build_backend)

Prepare an AOC matrix-free solve and return `(; plan, grid_mask)`. The mask
is in host column-major pupil order. Apply AOC `process` or `process!` to a
measurement vector on the selected backend. The result contains `estimate`,
`iterations` and `relative_residual`. An unconverged solve throws. Set radial_samples ≥ 2 for tabulated
intermediate products with direct residual verification. Alternatively set
fft_covariance=true for padded convolution on a common guide lattice. Use
the direct path for differing rotations or unequal layer sample increments.
preconditioner_block sets the number of contiguous measurement rows per
Jacobi block and defaults to one.

The model accepts simulation slopes (x then y per guide) and produces masked
wavefront samples in metres. A supplied host projection maps guide phase
columns to measurement rows and retains the unscaled fit convention of the
measured dense builder. Supply host noise parameters in the same order and
precision. Preparation stores the projection, geometry and vectors. Neither
method constructs a covariance array, command matrix or DM fitting product.
"""
function prepare_tomographic_reconstruction(::ModelBasedTomography,
        atmosphere::TomographyAtmosphereParams{T}, asterism::LGSAsterismParams{T},
        wfs::LGSWFSParams{T}, tomography::TomographyParams{T};
        rtol, max_iterations, noise_model::AbstractTomographyNoiseModel=RelativeSignalNoise(0.1),
        build_backend::AbstractBuildBackend=NativeBuildBackend(), radial_samples=0,
        fft_covariance::Bool=false, preconditioner_block::Integer=1, fit_action::Symbol=:direct) where {T}
    asterism.n_lgs > 0 || throw(InvalidConfiguration("at least one guide source required"))
    P, mask = _model_projection(wfs, asterism)
    return _prepare_covariance_action(P, mask, atmosphere, asterism, wfs, tomography,
        noise_model, asterism.wavelength_m / T(2), rtol, max_iterations, build_backend, radial_samples, fft_covariance, preconditioner_block, fit_action)
end

function prepare_tomographic_reconstruction(::InteractionMatrixTomography,
        P::AbstractMatrix{T}, grid_mask::AbstractMatrix{Bool},
        atmosphere::TomographyAtmosphereParams{T}, asterism::LGSAsterismParams{T},
        wfs::LGSWFSParams{T}, tomography::TomographyParams{T};
        rtol, max_iterations, α::Real=10,
        noise_model::AbstractTomographyNoiseModel=RelativeSignalNoise(1e-3 * α),
        build_backend::AbstractBuildBackend=NativeBuildBackend(), radial_samples=0,
        fft_covariance::Bool=false, preconditioner_block::Integer=1, fit_action::Symbol=:direct) where {T}
    return _prepare_covariance_action(P, grid_mask, atmosphere, asterism, wfs, tomography,
        noise_model, one(T), rtol, max_iterations, build_backend, radial_samples, fft_covariance, preconditioner_block, fit_action)
end
