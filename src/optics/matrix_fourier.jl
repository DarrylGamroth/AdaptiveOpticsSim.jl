"""
    MatrixFourierPlan(input; dimensions, sampling, center=(0, 0))

Plan Fraunhofer propagation from a metric electric field or its metadata to
a rectangular angular grid. Tuples are in array-axis order. `sampling` and
`center` are the angular steps and midpoint in radians in the input's oriented
axes. Field samples are cell amplitudes. No power is restored after a crop.

Use `prepare_optical_train(field, plan)` or `MatrixFourierPropagation(field, plan)`.
The adjoint of the prepared stage shares its single-writer scratch.
"""
struct MatrixFourierPlan{I,O,L,R} <: AbstractPropagationPlan
    input_metadata::I
    output_metadata::O
    left::L
    right::R
end

MatrixFourierPlan(field::ElectricField; kwargs...) = MatrixFourierPlan(field.metadata; kwargs...)

function MatrixFourierPlan(input::OpticalPlaneMetadata; dimensions::NTuple{2,Int},
        sampling::Tuple{Real,Real}, center::Tuple{Real,Real}=(0, 0))
    require_metric_coordinates(input; label="matrix Fourier input")
    _require_cell_integrated_field(input.spatial_measure)
    _require_coherent_field(input.coherence)
    input.numeric_type <: Complex{<:AbstractFloat} ||
        throw(InvalidConfiguration("matrix Fourier propagation requires a complex field"))
    all(>(0), (input.dimensions..., dimensions...)) ||
        throw(InvalidConfiguration("matrix Fourier grids must be nonempty"))
    λ = electric_field_wavelength(input.spectral)
    P = promote_type(Float64, typeof(λ), eltype(input.sampling),
        map(typeof, sampling)..., map(typeof, center)...)
    pitch = P.(sampling)
    origin = centered_grid_origin(dimensions, pitch) .+ P.(center)
    output = _plane_metadata(FocalPlane(), dimensions, input.numeric_type, input.backend,
        input.device; coordinate_domain=AngularCoordinates(), sampling=pitch, origin,
        input.orientation, input.spectral, input.normalization, input.spatial_measure,
        input.coherence)
    left = _fourier_storage(input.device, _fourier_axis(input, output, P(λ), 1))
    right = _fourier_axis(input, output, P(λ), 2)
    return MatrixFourierPlan(input, output, left, _fourier_storage(input.device, permutedims(right)))
end

# E = K₁ A K₂ᵀ. A cell amplitude is the field density times √area.
# The same orientation on both grids cancels each axis sign in x⋅θ.
function _fourier_axis(input, output, λ::P, d) where {P}
    dx, du = P(input.sampling[d]), output.sampling[d]
    scale = sqrt(dx * du / λ)
    K = Matrix{input.numeric_type}(undef, output.dimensions[d], input.dimensions[d])
    for j in axes(K, 2), i in axes(K, 1)
        x = P(input.origin[d]) + (j - 1) * dx
        θ = output.origin[d] + (i - 1) * du
        K[i, j] = scale * cispi(-2 * x * θ / λ)
    end
    return K
end

_fourier_storage(::HostComputeDevice, K) = K
function _fourier_storage(device, K)
    return _with_compute_device(device) do
        out = allocate_array(compute_device_backend(device), eltype(K), size(K)...)
        copyto!(out, K)
    end
end

"""Prepared separable Fourier quadrature. Call `propagate!` with this stage or its adjoint."""
struct MatrixFourierPropagation{P<:MatrixFourierPlan,W<:AbstractMatrix,C} <: AbstractPropagationModel
    plan::P
    workspace::W
    coefficients::C
end

function MatrixFourierPropagation(field::ElectricField, plan::MatrixFourierPlan)
    _require_plan_match(field, plan)
    work = _with_compute_device(field.metadata.device) do
        similar(field.values, size(plan.left, 1), size(plan.right, 1))
    end
    return MatrixFourierPropagation(plan, work, _prepare_optical_mul(work))
end

_prepare_optical_stage(field, plan::MatrixFourierPlan) = MatrixFourierPropagation(field, plan)

function Base.adjoint(model::MatrixFourierPropagation)
    p = model.plan
    # Materializing conj(K₂) during every reverse pass would add a full matrix copy.
    rev = MatrixFourierPlan(p.output_metadata, p.input_metadata, p.left', p.right')
    return MatrixFourierPropagation(rev, transpose(model.workspace), model.coefficients)
end

function propagate!(out::AbstractMatrix{Complex{T}}, field::ElectricField,
        model::MatrixFourierPropagation) where {T<:AbstractFloat}
    p = _require_model_match(field, model).plan
    _require_propagation_array_contract(out, p.output_metadata, "matrix Fourier output")
    Base.require_one_based_indexing(field.values, out)
    Base.mightalias(field.values, model.workspace) &&
        throw(InvalidConfiguration("Fourier input must be separate from scratch"))
    any(a -> Base.mightalias(out, a), (p.left, p.right, model.workspace)) &&
        throw(InvalidConfiguration("Fourier output must not overwrite coefficients or scratch"))
    return _with_optical_device(p.left) do
        _enqueue_fourier!(out, field.values, model)
        synchronize_backend!(execution_style(out))
        out
    end
end

# Called only within an established execution context with validated bindings.
function _enqueue_fourier!(out, input, model)
    p = model.plan
    _fourier_product!(out, p.left, input, p.right, model.workspace, model.coefficients)
end

function _fourier_product!(out, left, input, right, tmp, coefficients)
    _enqueue_mul!(tmp, left, input, coefficients)
    _enqueue_mul!(out, tmp, right, coefficients)
end

# Reverse the order of the products to reuse the forward scratch and keep
# the BLAS destination contiguous on every backend.
function _fourier_product!(out, left, input, right, tmp::Transpose, coefficients)
    _enqueue_mul!(parent(tmp), input, right, coefficients)
    _enqueue_mul!(out, left, parent(tmp), coefficients)
end
