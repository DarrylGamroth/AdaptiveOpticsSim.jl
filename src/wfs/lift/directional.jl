# The cropped field uses a unitary 2-D transform FFT/N. Its adjoint
# zero-fills the same crop before N*IFFT. The centering ramp is already
# included in the frozen pupil derivative.
struct FourierDerivative{T,P<:AbstractMatrix{Complex{T}},F,B,I,R}
    pupil::P
    focal::F
    basis::B
    indices::I
    crop::R
    oversampling::Int
    padding::Int
end

function _freeze_derivative(forward, coefficients::AbstractVector{T}, modes) where {T}
    model = LiFTForwardModel(forward)
    return _freeze_derivative(model, coefficients, modes, PhaseRetrieval.allocate_model_workspace(model))
end

function _freeze_derivative(model::LiFTForwardModel, coefficients::AbstractVector{T},
        modes, w) where {T}
    p = model.plan
    p.mapping isa LiFTIdentityMapping && isnothing(p.object_kernel) ||
        throw(UnsupportedAlgorithm("directional propagation requires an unmapped point source"))
    modes isa Vector{Int} && !isempty(modes) && allunique(modes) &&
        all(i -> i in eachindex(coefficients), modes) || throw(InvalidConfiguration("invalid mode order"))
    typeof(coefficients) === typeof(similar(p.pupil_amplitude, 0)) &&
        compute_device(coefficients) == compute_device(p.pupil_amplitude) && all(isfinite, coefficients) ||
        throw(InvalidConfiguration("invalid operating point"))
    rate = PhaseRetrieval.allocate_photon_rate(model)
    PhaseRetrieval.predict_photon_rate!(rate, model, w, coefficients)
    ws = w.forward
    n = size(p.pupil_mask, 1)
    N = size(ws.propagation.pupil_field, 1)
    offset = div(N - n, 2)
    region = (offset+1):(offset+n)
    pupil = copy(view(ws.propagation.pupil_field, region, region))
    pupil .*= Complex{T}(0, T(2π) / p.wavelength_m)
    focal = copy(ws.focal_buffer)
    crop = _lift_focal_region(N, size(focal, 1))
    indices = similar(coefficients, Int, length(modes))
    copyto!(indices, modes)
    basis = p.basis isa AbstractArray{T,3} ? reshape(p.basis, n*n, :) : p.basis
    frozen = FourierDerivative{T,typeof(pupil),typeof(focal),typeof(basis),typeof(indices),
        typeof(crop)}(pupil, focal, basis, indices, crop, lift_oversampling(p.zero_padding), N)
    return frozen, rate
end

# The map is instantiated once per numerical workspace by the AOC solver.
struct FourierMap{T,F,K,W} <: AbstractMatrix{T}
    model::F
    kind::K
    work::W
end

function _fourier_map(f::FourierDerivative{T}, kind) where {T}
    buffer = similar(f.pupil, f.padding, f.padding)
    work = (; buffer, fft=_plan_workspace_fft!(plan_fft_backend!, buffer),
        inverse=_plan_workspace_fft!(plan_ifft_backend!, buffer),
        modes=similar(f.pupil, T, size(f.basis, 2)), opd=similar(f.pupil, T),
        pixels=similar(f.focal, T), synthesis=_modal_work(f.basis),
        analysis=_modal_work(adjoint(f.basis)))
    return FourierMap{T,typeof(f),typeof(kind),typeof(work)}(f, kind, work)
end

_output_count(f, ::Val{:field}) = 2 * length(f.focal)
_output_count(f, ::Val{:rate}) = div(length(f.focal), f.oversampling^2)
Base.size(A::FourierMap) = (_output_count(A.model, A.kind), length(A.model.indices))
Base.dataids(A::FourierMap) = (Base.dataids(A.model.basis)..., Base.dataids(A.model.pupil)...,
    Base.dataids(A.model.focal)..., Base.dataids(A.model.indices)...)

function _optical_output!(out, f, w, field, ::Val{:field})
    n = length(field)
    view(out, 1:n) .= real.(vec(field))
    view(out, n+1:2n) .= imag.(vec(field))
end

function _optical_output!(out, f, w, field, ::Val{:rate})
    @. w.pixels = 2 * real(conj(f.focal) * field)
    n = div(size(field, 1), f.oversampling)
    bin2d!(reshape(out, n, n), w.pixels, f.oversampling)
end

function _optical_input!(field, f, y, ::Val{:field})
    n = length(field)
    vec(field) .= complex.(view(y, 1:n), view(y, n+1:2n))
end

function _optical_input!(field, f, y, ::Val{:rate})
    b = f.oversampling
    n = div(size(field, 1), b)
    for i in 1:b, j in 1:b
        view(field, i:b:size(field, 1), j:b:size(field, 2)) .= reshape(y, n, n)
    end
    @. field *= 2 * f.focal
end

function _pupil_view(f, buffer)
    n = size(f.pupil, 1)
    first = div(f.padding - n, 2) + 1
    return view(buffer, first:first+n-1, first:first+n-1)
end

function LinearAlgebra.mul!(y::AbstractVector{T}, A::FourierMap{T}, x::AbstractVector{T}) where {T}
    f, w = A.model, A.work
    size(A) == (length(y), length(x)) || throw(DimensionMismatchError("direction size"))
    fill!(w.modes, zero(T))
    view(w.modes, f.indices) .= x
    _modal_apply!(vec(w.opd), f.basis, w.modes, w.synthesis)
    fill!(w.buffer, zero(Complex{T}))
    _pupil_view(f, w.buffer) .= f.pupil .* w.opd
    execute_fft_plan!(w.buffer, w.fft)
    field = view(w.buffer, f.crop, f.crop)
    field ./= T(f.padding)
    _optical_output!(y, f, w, field, A.kind)
    return y
end

function LinearAlgebra.mul!(x::AbstractVector{T}, At::Adjoint{T,<:FourierMap{T}},
        y::AbstractVector{T}) where {T}
    A = parent(At)
    f, w = A.model, A.work
    size(A) == (length(y), length(x)) || throw(DimensionMismatchError("adjoint size"))
    fill!(w.buffer, zero(Complex{T}))
    _optical_input!(view(w.buffer, f.crop, f.crop), f, y, A.kind)
    execute_fft_plan!(w.buffer, w.inverse)
    pupil = _pupil_view(f, w.buffer)
    @. w.opd = T(f.padding) * real(conj(f.pupil) * pupil)
    _modal_apply!(w.modes, adjoint(f.basis), vec(w.opd), w.analysis)
    x .= view(w.modes, f.indices)
    return x
end

"""
    prepare_field_control(forward, coefficients, modes, target, weights, command_weights;
        regularization, rtol, max_iterations)

Prepare unconstrained EFC for an unmapped monochromatic point source using
the complex focal grid before intensity binning. target and weights match
that grid. Process the measured complex field with AOC and apply the
selected metre increments externally. Reprepare for a new operating point.
"""
function prepare_field_control(forward::PreparedLiFTForward, coefficients, modes,
        target, weights, command_weights; regularization, rtol, max_iterations)
    f, _ = _freeze_derivative(forward, coefficients, modes)
    size(target) == size(f.focal) && length(command_weights) == length(modes) ||
        throw(DimensionMismatchError("field control dimensions"))
    typeof(target) === typeof(f.focal) &&
        all(x -> compute_device(x) == forward.device, (target, weights, command_weights)) ||
        throw(InvalidConfiguration("field control device or precision mismatch"))
    method = AdaptiveOpticsCalibration.FocalPlaneWavefrontControl.DirectionalEFC(;
        regularization, rtol, max_iterations)
    return AdaptiveOpticsCalibration.prepare(method,
        (() -> _fourier_map(f, Val(:field)), target, weights, command_weights))
end

"""
    prepare_directional_lift(forward, initial, modes, variance; kwargs...)

Prepare nonlinear physical-rate LiFT for an unmapped monochromatic point
source. Supply fixed photon-rate variance and selected metre coefficients.
Pass the stopping and damping keywords of AOC DirectionalLiFT. Each workspace
owns a model workspace and reusable forward and inverse Fourier plans.
"""
function prepare_directional_lift(forward::PreparedLiFTForward, initial, modes,
        variance; kwargs...)
    model = LiFTForwardModel(forward)
    p = model.plan
    p.mapping isa LiFTIdentityMapping && isnothing(p.object_kernel) ||
        throw(UnsupportedAlgorithm("directional propagation requires an unmapped point source"))
    eltype(initial) === eltype(variance) === eltype(p.pupil_amplitude) &&
        axes(variance) == PhaseRetrieval.observation_axes(model) &&
        length(initial) == PhaseRetrieval.coefficient_count(model) &&
        compute_device(initial) == compute_device(variance) == forward.device ||
        throw(DimensionMismatchError("directional model storage"))
    start, order = copy(initial), copy(modes)
    function builder()
        work = PhaseRetrieval.allocate_model_workspace(model)
        f, _ = _freeze_derivative(model, start, order, work)
        T = eltype(start)
        function refresh!(rate, coefficients)
            PhaseRetrieval.predict_photon_rate!(rate, model, work, coefficients)
            pupil = _pupil_view(f, work.forward.propagation.pupil_field)
            f.pupil .= pupil .* Complex{T}(0, T(2π) / p.wavelength_m)
            copyto!(f.focal, work.forward.focal_buffer)
            return rate
        end
        return _fourier_map(f, Val(:rate)), refresh!
    end
    return AdaptiveOpticsCalibration.prepare(PhaseRetrieval.DirectionalLiFT(; kwargs...),
        (builder, start, order, variance))
end
