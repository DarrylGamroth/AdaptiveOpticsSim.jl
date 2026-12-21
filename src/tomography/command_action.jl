# The sampled reference enumerates x fastest, then y. The pupil mask
# selects those same linear indices, even on rotated, asymmetric pupils.
struct MaskedInfluence{T,V,I} <: AbstractMatrix{T}
    cx::V
    cy::V
    rows::I
    resolution::Int
    lobes::NTuple{4,T}
end

Base.size(M::MaskedInfluence) = (length(M.rows), length(M.cx))
Base.dataids(M::MaskedInfluence) =
    (Base.dataids(M.cx)..., Base.dataids(M.cy)..., Base.dataids(M.rows)...)
Base.similar(M::MaskedInfluence, ::Type{T}, dims::Dims) where {T} = similar(M.cx, T, dims)

@inline function _influence(i, j, cx, cy, rows, n, lobes)
    a, b, u, v = lobes
    r = @inbounds rows[i] - 1
    dx = rem(r, n) - @inbounds(cx[j])
    dy = div(r, n) - @inbounds(cy[j])
    r2 = dx * dx + dy * dy
    return a * exp(-r2 / u) + b * exp(-r2 / v)
end

function Base.getindex(M::MaskedInfluence, i::Int, j::Int)
    @boundscheck checkbounds(M, i, j)
    return _influence(i, j, M.cx, M.cy, M.rows, M.resolution, M.lobes)
end

@inline function _mirror_row(i, x, cx, cy, rows, n, lobes, transpose_map)
    value = zero(eltype(x))
    @inbounds for j in 1:length(x)
        r, k = transpose_map ? (j, i) : (i, j)
        value += _influence(r, k, cx, cy, rows, n, lobes) * x[j]
    end
    return value
end

@kernel function _mirror_fit_kernel!(out, x, cx, cy, rows, n, lobes, transpose_map)
    i = @index(Global, Linear)
    @inbounds out[i] = _mirror_row(i, x, cx, cy, rows, n, lobes, transpose_map)
end

function _apply_mirror!(::ScalarCPUStyle, out, M, x, transposed)
    for i in eachindex(out)
        out[i] = _mirror_row(i, x, M.cx, M.cy, M.rows, M.resolution, M.lobes, transposed)
    end
end
function _apply_mirror!(style::AcceleratorStyle, out, M, x, transposed)
    launch_kernel!(style, _mirror_fit_kernel!, out, x, M.cx, M.cy, M.rows,
        M.resolution, M.lobes, transposed; ndrange=length(out))
end

function _mirror_mul!(out, M, x, transposed)
    Base.require_one_based_indexing(out, x)
    size(M) == (transposed ? (length(x), length(out)) : (length(out), length(x))) ||
        throw(DimensionMismatchError("mirror vector dimensions"))
    compute_device(out) == compute_device(x) == compute_device(M.cx) ||
        throw(InvalidConfiguration("mirror device mismatch"))
    (Base.mightalias(out, M) || Base.mightalias(out, x)) &&
        throw(InvalidConfiguration("aliased mirror output"))
    _apply_mirror!(execution_style(out), out, M, x, transposed)
    return out
end

LinearAlgebra.mul!(out::AbstractVector{T}, M::MaskedInfluence{T}, x::AbstractVector{T}) where {T} =
    _mirror_mul!(out, M, x, false)
LinearAlgebra.mul!(out::AbstractVector{T}, A::Adjoint{T,<:MaskedInfluence{T}}, x::AbstractVector{T}) where {T} =
    _mirror_mul!(out, parent(A), x, true)

"""
    masked_influence(dm, mask; build_backend, w1, w2, sigma1, sigma2, stretch_factor)

Prepare a double-Gaussian mirror operator in the sampled fitting convention.
The square host mask selects column-major pupil rows. Store only the two
lobe parameters, actuator centers and row indices. Apply either direction
with mul! on the selected device.
"""
function masked_influence(dm::TomographyDMParams{T}, mask::AbstractMatrix{Bool};
        build_backend=NativeBuildBackend(), w1=2, w2=-1, sigma1=1, sigma2=1.7,
        stretch_factor=1.03) where {T}
    execution_style(mask) isa ScalarCPUStyle || throw(InvalidConfiguration("expected host mask"))
    n = size(mask, 1)
    n == size(mask, 2) && any(mask) || throw(InvalidConfiguration("invalid fitting mask"))
    support = dm_valid_support(dm)
    minimum(size(support)) > 1 && any(support) ||
        throw(InvalidConfiguration("invalid actuator support"))
    centers = _map_actuators_to_grid(_extract_actuator_coordinates(support),
        size(support), (n, n); stretch_factor=T(stretch_factor))
    u, v = T(2)*T(sigma1)^2, T(2)*T(sigma2)^2
    lobes = (T(w1)/(T(2π)*T(sigma1)^2), T(w2)/(T(2π)*T(sigma2)^2), u, v)
    all(isfinite, lobes) && sigma1 > 0 && sigma2 > 0 && all(c -> all(isfinite, c), centers) ||
        throw(InvalidConfiguration("invalid mirror geometry"))
    return MaskedInfluence(materialize_build(build_backend, last.(centers)),
        materialize_build(build_backend, first.(centers)),
        materialize_build(build_backend, findall(vec(mask))), n, lobes)
end

struct TomographicCommandAction{P,F,I,T}
    tomography::P
    fitting::F
    permutation::I
    scale::T
end

"""
    prepare_tomographic_commands(prepared, dm, wfs, fit; slope_order, scaling_factor,
        build_backend, kwargs...)

Compose the model-based WP6 preparation with an AOC IterativeFit. Call the
result on a slope vector to obtain commands and both solver diagnostics.
The ordering matches assemble_reconstructor_and_fitting for all guide
channels. Apply the negative command scale once, after fitting in metres.
Additional keywords configure masked_influence.
"""
function prepare_tomographic_commands(prepared, dm::TomographyDMParams{T}, wfs,
        fit;
        slope_order::AbstractSlopeOrder=SimulationSlopes(), scaling_factor=1.65e7,
        build_backend=NativeBuildBackend(), kwargs...) where {T}
    M = masked_influence(dm, prepared.grid_mask; build_backend, kwargs...)
    plan = prepared.plan
    compute_device(M.cx) == compute_device(plan.variance) ||
        throw(InvalidConfiguration("tomographic fit device mismatch"))
    m = length(plan.variance)
    n = n_valid_subapertures(wfs)
    n > 0 && m % (2n) == 0 || throw(InvalidConfiguration("invalid slope dimensions"))
    order = prepare_slope_order(slope_order, reshape(collect(1:m), 1, :), n;
        n_channels=div(m, 2n))
    permutation = materialize_build(build_backend, invperm(vec(order)))
    isfinite(T(scaling_factor)) || throw(InvalidConfiguration("invalid command scale"))
    fitting = AdaptiveOpticsCalibration.prepare(fit, (M, M.cx))
    return TomographicCommandAction(plan, fitting, permutation, T(scaling_factor))
end

struct CommandWorkspace{A,V,P,F,W,S}
    owner::A
    ordered::V
    phase::P
    fit::F
    tomography::W
    fitting::S
    commands::V
end

"""Allocate independent ordered slopes, solver products and scratch for one command action."""
function allocate_command_workspace(a::TomographicCommandAction)
    C = AdaptiveOpticsCalibration
    phase = C.allocate_result(a.tomography)
    fit = C.allocate_result(a.fitting)
    return CommandWorkspace(a, similar(a.tomography.variance), phase, fit,
        C.allocate_workspace(a.tomography), C.allocate_workspace(a.fitting), similar(fit.commands))
end

"""
    tomographic_commands!(work, action, slopes)

Overwrite and return the workspace command vector. The workspace owns both
solver estimates and diagnostics. Supply disjoint slopes on the action device.
"""
function tomographic_commands!(w::CommandWorkspace, a::TomographicCommandAction, slopes::AbstractVector)
    w.owner === a || throw(InvalidConfiguration("wrong command workspace"))
    length(slopes) == length(a.permutation) || throw(DimensionMismatchError("slope count"))
    Base.require_one_based_indexing(slopes)
    compute_device(slopes) == compute_device(a.permutation) && eltype(slopes) === typeof(a.scale) ||
        throw(InvalidConfiguration("slope representation mismatch"))
    fourier = hasproperty(w.tomography, :fft) ?
        (w.tomography.fft.input, w.tomography.fft.output) : ()
    any(v -> v isa AbstractArray && Base.mightalias(slopes, v),
        (w.ordered, w.phase.estimate, w.fit.commands, w.commands, values(w.fitting)...,
            values(w.tomography)..., fourier...)) &&
        throw(InvalidConfiguration("slopes overlap command scratch"))
    w.ordered .= view(slopes, a.permutation)
    AdaptiveOpticsCalibration.process!(w.phase, w.tomography, a.tomography, w.ordered)
    AdaptiveOpticsCalibration.process!(w.fit, w.fitting, a.fitting, w.phase.estimate)
    w.commands .= (-a.scale) .* w.fit.commands
    all(isfinite, w.commands) || throw(InvalidConfiguration("nonfinite command"))
    return w.commands
end

function (a::TomographicCommandAction)(slopes::AbstractVector)
    w = allocate_command_workspace(a)
    tomographic_commands!(w, a, slopes)
    return (; w.commands, w.phase, w.fit)
end

"""
    materialize_command_matrix(action)

Fit a dense command matrix one ordered slope impulse at a time. Iterative
stopping makes this an approximation. Check held-out slopes before reuse.
"""
function materialize_command_matrix(a::TomographicCommandAction)
    w = allocate_command_workspace(a)
    slopes = similar(w.ordered)
    matrix = similar(slopes, length(w.commands), length(slopes))
    for i in eachindex(slopes)
        fill!(slopes, zero(eltype(slopes)))
        view(slopes, i:i) .= one(eltype(slopes))
        copyto!(view(matrix, :, i), tomographic_commands!(w, a, slopes))
    end
    return matrix
end
