function _measured_influence_integer(value::Integer, name)
    1 <= value <= typemax(Int) ||
        throw(InvalidConfiguration("$name must be a bounded positive integer"))
    return Int(value)
end
_measured_influence_integer(value, name) =
    throw(InvalidConfiguration("$name must be an integer"))
_measured_influence_integer(value::Bool, name) =
    throw(InvalidConfiguration("$name must not be Bool"))

function _measured_influence_number(value::Real, name)
    isfinite(value) || throw(InvalidConfiguration("$name must be finite"))
    number = Float64(value)
    isfinite(number) ||
        throw(InvalidConfiguration("$name must be representable as finite Float64"))
    return number
end
_measured_influence_number(value, name) =
    throw(InvalidConfiguration("$name must be real"))
_measured_influence_number(value::Bool, name) =
    throw(InvalidConfiguration("$name must not be Bool"))

function _measured_influence_tuple(value::Union{Tuple,AbstractVector}, count, convert, name)
    length(value) == count ||
        throw(DimensionMismatchError("$name must have $count elements"))
    return Tuple(convert(element, name) for element in value)
end
_measured_influence_tuple(value, count, convert, name) =
    throw(InvalidConfiguration("$name must be a tuple or vector"))

function _influence_interval(position, extent)
    1 <= position <= extent || throw(InvalidConfiguration(
        "influence sampling domain does not cover the full target pupil square"))
    # At the final sample use the last interval with weight one.
    lower = min(floor(Int, position), extent - 1)
    return lower, position - lower
end

@inline function _sample_influence(samples, column, row, plane)
    x, u = column
    y, v = row
    # Interpolate down each source column, then across, with Float64 weights.
    left = (1 - v) * samples[x, y, plane] + v * samples[x, y + 1, plane]
    right = (1 - v) * samples[x + 1, y, plane] + v * samples[x + 1, y + 1, plane]
    return (1 - u) * left + u * right
end

"""
    resample_measured_influences(samples; grid_shape, sample_origin, sample_pitch,
        pupil_resolution, actuator_pitch_pupil_radius, command_indices,
        opd_scale_m, reference_command_m)

Resample decoded measured influence functions onto a square pupil. `samples`
is a one-based, host-accessible Float32 or Float64 cube with logical axes
`(source column, source row, influence plane)`; views are supported. `grid_shape`
is the mirror's `(columns, rows)`. `sample_origin` and positive `sample_pitch`
locate samples in that source grid. `actuator_pitch_pupil_radius` is the positive
actuator pitch divided by pupil radius. Only identity pupil registration is
represented by this separable operation.

The pupil's first array axis increases in x and its second increases in y;
source columns increase rightward and source rows downward. Bilinear sampling
must cover the full pupil square, without extrapolation, aperture masking,
normalization, or an added reflection factor. `command_indices` maps each plane
to a unique physical-command column and must permute `1:size(samples, 3)`.

Multiply sampled values by `opd_scale_m / reference_command_m`, where
`opd_scale_m` is positive metres per stored sample unit and the finite nonzero signed
`reference_command_m` is the measured command in metres. The ratio's sign is
preserved. Return a dense `Matrix{Float32}` of dimensionless OPD response per
command, with column-major pupil samples in each column. Nonfinite Float32
results are rejected. This cold host operation performs no file decoding or
artifact admission.
"""
function resample_measured_influences(samples::AbstractArray{<:Union{Float32,Float64},3};
        kwargs...)
    coordinates, resolution, commands, scale = _influence_sampling(samples; kwargs...)
    count = size(samples, 3)
    column_samples, row_samples = coordinates
    modes = Matrix{Float32}(undef, resolution * resolution, count)
    for (plane, command) in pairs(commands)
        for j in 1:resolution, i in 1:resolution
            sample = _sample_influence(samples, column_samples[i], row_samples[j], plane)
            value = Float32(sample * scale)
            isfinite(value) || throw(InvalidConfiguration(
                "resampled influence response must remain finite Float32"))
            modes[i+(j-1)*resolution, command] = value
        end
    end
    return modes
end

resample_measured_influences(samples; kwargs...) = throw(InvalidConfiguration(
    "measured influence samples must be a Float32 or Float64 three-dimensional array"))

function _influence_sampling(
    samples::AbstractArray{<:Union{Float32,Float64},3};
    grid_shape, sample_origin, sample_pitch, pupil_resolution,
    actuator_pitch_pupil_radius, command_indices, opd_scale_m, reference_command_m,
)
    all(axis -> axis == Base.OneTo(length(axis)), axes(samples)) ||
        throw(InvalidConfiguration("measured influence samples must use one-based axes"))
    size(samples, 1) >= 2 && size(samples, 2) >= 2 && size(samples, 3) > 0 ||
        throw(DimensionMismatchError("measured influences require two spatial samples per axis and at least one plane"))
    columns, rows = _measured_influence_tuple(
        grid_shape, 2, _measured_influence_integer, "grid_shape")
    origin = _measured_influence_tuple(
        sample_origin, 2, _measured_influence_number, "sample_origin")
    pitch = _measured_influence_tuple(
        sample_pitch, 2, _measured_influence_number, "sample_pitch")
    all(>(0), pitch) || throw(InvalidConfiguration("sample_pitch must be positive"))
    resolution = _measured_influence_integer(pupil_resolution, "pupil_resolution")
    actuator_pitch = _measured_influence_number(
        actuator_pitch_pupil_radius, "actuator_pitch_pupil_radius")
    actuator_pitch > 0 ||
        throw(InvalidConfiguration("actuator_pitch_pupil_radius must be positive"))
    count = size(samples, 3)
    commands = _measured_influence_tuple(
        command_indices, count, _measured_influence_integer, "command_indices")
    Set(commands) == Set(1:count) ||
        throw(InvalidConfiguration("command_indices must permute the physical commands"))
    opd_scale = _measured_influence_number(opd_scale_m, "opd_scale_m")
    opd_scale > 0 || throw(InvalidConfiguration("opd_scale_m must be positive"))
    reference = _measured_influence_number(reference_command_m, "reference_command_m")
    !iszero(reference) || throw(InvalidConfiguration("reference_command_m must be nonzero"))
    scale = opd_scale / reference
    isfinite(scale) && !iszero(scale) ||
        throw(InvalidConfiguration("influence OPD conversion must be finite and nonzero"))
    resolution <= typemax(Int) ÷ resolution ÷ count ÷ sizeof(Float32) ||
        throw(InvalidConfiguration("measured influence output exceeds machine array bounds"))
    half = resolution / 2
    coordinates = ntuple(2) do axis
        centre = (axis == 1 ? columns : rows) / 2 + 0.5
        direction = axis == 1 ? 1 : -1
        map(1:resolution) do i
            radius = (i - (resolution + 1) / 2) / half
            source = centre + direction * radius / actuator_pitch
            position = (source - origin[axis]) / pitch[axis] + 1
            _influence_interval(position, size(samples, axis))
        end
    end
    return coordinates, resolution, commands, scale
end

struct MeasuredMap{T,A<:AbstractMatrix{T}} <: AbstractMatrix{T}
    samples::A
    columns::A
    rows::A
    source::A
    intermediate::A
end

Base.size(M::MeasuredMap) = (size(M.columns, 1)^2, size(M.samples, 2))
Base.similar(M::MeasuredMap, ::Type{T}, dims::Dims) where {T} = similar(M.samples, T, dims)
Base.dataids(M::MeasuredMap) = (Base.dataids(M.samples)..., Base.dataids(M.columns)...,
    Base.dataids(M.rows)..., Base.dataids(M.source)..., Base.dataids(M.intermediate)...)
execution_style(M::MeasuredMap) = execution_style(M.samples)
compute_device(M::MeasuredMap) = compute_device(M.samples)
backend(M::MeasuredMap) = backend(M.samples)

function _measured_map(samples, columns, rows)
    source = similar(samples, size(columns, 2), size(rows, 2))
    intermediate = similar(samples, size(columns, 1), size(rows, 2))
    return MeasuredMap(samples, columns, rows, source, intermediate)
end

"""
    prepare_measured_influences(samples, prototype; kwargs...)

Use the same host sampling geometry and signed conversion as
resample_measured_influences. Store scaled source planes in physical command
order and two one-dimensional interpolation matrices on the prototype device
in its precision. Apply with mul! or the adjoint. This single-writer operator
owns reusable scratch. Prepare one per concurrent user. A mirror snapshots
the operator when supplied through MeasuredInfluenceFunctions.
"""
function prepare_measured_influences(samples::AbstractArray{<:Union{Float32,Float64},3},
        prototype::AbstractArray{T}; kwargs...) where {T<:Union{Float32,Float64}}
    coords, n, commands, scale = _influence_sampling(samples; kwargs...)
    place(a) = copyto!(similar(prototype, T, size(a)), a)
    planes = Matrix{T}(undef, size(samples, 1) * size(samples, 2), length(commands))
    for (k, command) in pairs(commands)
        view(planes, :, command) .= scale .* vec(view(samples, :, :, k))
    end
    all(isfinite, planes) || throw(InvalidConfiguration("nonfinite scaled influence"))
    axes_maps = ntuple(2) do axis
        R = zeros(T, n, size(samples, axis))
        for (i, (j, u)) in pairs(coords[axis])
            R[i, j], R[i, j+1] = T(1 - u), T(u)
        end
        place(R)
    end
    return _measured_map(place(planes), axes_maps...)
end

function _check_measured(y, M, x, dims)
    Base.require_one_based_indexing(y, x)
    dims == (length(y), length(x)) || throw(DimensionMismatchError("measured influence size"))
    compute_device(y) == compute_device(x) == compute_device(M) ||
        throw(InvalidConfiguration("measured influence device mismatch"))
    (Base.mightalias(x, y) || Base.mightalias(M, y) || Base.mightalias(M, x)) &&
        throw(InvalidConfiguration("measured influence overlap"))
end

function LinearAlgebra.mul!(y::AbstractVector{T}, M::MeasuredMap{T},
        x::AbstractVector{T}) where {T}
    _check_measured(y, M, x, size(M))
    n = size(M.columns, 1)
    mul!(vec(M.source), M.samples, x)
    mul!(M.intermediate, M.columns, M.source)
    mul!(reshape(y, n, n), M.intermediate, adjoint(M.rows))
    return y
end

function LinearAlgebra.mul!(x::AbstractVector{T}, At::Adjoint{T,<:MeasuredMap{T}},
        y::AbstractVector{T}) where {T}
    M = parent(At)
    _check_measured(x, M, y, size(At))
    n = size(M.columns, 1)
    mul!(M.intermediate, reshape(y, n, n), M.rows)
    mul!(M.source, adjoint(M.columns), M.intermediate)
    return mul!(x, adjoint(M.samples), vec(M.source))
end

MeasuredInfluenceFunctions(M::MeasuredMap; metadata=(;)) =
    MeasuredInfluenceFunctions(M, metadata)

function _snapshot_dm_influence_modes(M::MeasuredMap, ::Type{T}, backend,
        dimensions::Tuple{Int,Int}) where {T<:AbstractFloat}
    snapshot(a) = _snapshot_dm_influence_modes(a, T, backend, size(a))
    return _measured_map(snapshot(M.samples), snapshot(M.columns), snapshot(M.rows))
end

_sampled_influence_matrix(::MeasuredMap, dm::DeformableMirror) = materialize_influence_matrix(dm)

function _materialize_influence_matrix(M::MeasuredMap, prototype::AbstractMatrix)
    result = similar(prototype, eltype(M), size(M))
    for j in axes(result, 2)
        _mode_column(view(result, :, j), M, j)
    end
    return result
end

_mul_dm_surface_async!(output, M::MeasuredMap, coefficients, multiplication) =
    mul!(output, M, coefficients)

Base.Array(M::MeasuredMap) = Array(_materialize_influence_matrix(M, M.samples))

_column_workspace(style, M::MeasuredMap) = similar(M.samples, size(M, 1))

function _mode_column(column::AbstractVector, M::MeasuredMap, j)
    n = size(M.columns, 1)
    mul!(M.intermediate, M.columns, reshape(view(M.samples, :, j), size(M.source)))
    mul!(reshape(column, n, n), M.intermediate, adjoint(M.rows))
    return column
end
