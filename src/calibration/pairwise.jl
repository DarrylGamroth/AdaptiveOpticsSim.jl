"""
    PairwiseObservations

Calibrated intensity and realized command matrices with one column per
probe pair, plus the realized operating command. Commands are absolute
in the actuator basis and units used by the simulation.
"""
struct PairwiseObservations{T<:AbstractFloat}
    baseline::Vector{T}
    restored_command::Vector{T}
    positive_command::Matrix{T}
    negative_command::Matrix{T}
    positive_intensity::Matrix{T}
    negative_intensity::Matrix{T}
end

"""
    pairwise_observations(expose!, apply!, baseline, positive, negative; samples)

Acquire signed focal-plane probes in a simulation. Columns of `positive`
and `negative` are requested **increments** in one actuator basis, which
can span several mirrors. `apply!(command)` adopts an absolute request and
returns the applied command. `expose!(out)` fills a host vector with one
calibrated exposure at that setting. The caller controls acquisition timing,
pixel selection, spectral ordering and noise. Keep the scene fixed over a pair.

The original baseline request is reapplied on exit, including after an error.
The returned `restored_command` records the actual setting after that request.
It may differ from `baseline` when the mirror is still settling. Detector and
mirror dynamics are never rewound.
Estimate the complex offsets from each realized command minus the returned
baseline. Use AOC for estimation and control.
"""
function pairwise_observations(expose!, apply!, baseline::Vector{T},
        positive::Matrix{T}, negative::Matrix{T}; samples::Int) where {T<:AbstractFloat}
    size(positive) == size(negative) && size(positive, 1) == length(baseline) ||
        throw(DimensionMismatchError("one signed probe pair required per column"))
    samples > 0 && !isempty(positive) ||
        throw(InvalidConfiguration("probe acquisition requires samples, commands and pairs"))
    all(isfinite, baseline) && all(isfinite, positive) && all(isfinite, negative) ||
        throw(InvalidConfiguration("focal probe commands must be finite"))
    n = size(positive, 2)
    result = PairwiseObservations(similar(baseline), similar(baseline),
        similar(positive), similar(negative),
        Matrix{T}(undef, samples, n), Matrix{T}(undef, samples, n))
    _acquire_pairs!(Returns(nothing), expose!, apply!, baseline, positive, negative,
        result.baseline, result.restored_command, result.positive_command,
        result.negative_command, result.positive_intensity, result.negative_intensity)
    return result
end

function _apply_probe!(dest, apply!, request)
    all(isfinite, request) || throw(InvalidConfiguration("absolute probe request overflowed"))
    actual = apply!(request)
    axes(actual) == axes(dest) && eltype(actual) === eltype(dest) ||
        throw(DimensionMismatchError("realized commands must match the requested basis and precision"))
    copyto!(dest, actual)
    all(isfinite, dest) || throw(InvalidConfiguration("realized probe setting must be finite"))
    return dest
end

_probe_slot(a::AbstractVector, j) = a
_probe_slot(a::AbstractMatrix, j) = view(a, :, j)

"""
    stream_pairwise!(consume!, expose!, apply!, baseline, positive, negative; samples)

Acquire signed increments as in pairwise_observations. Call
consume!(j, realized_base, plus_command, minus_command, plus_image, minus_image)
once per pair with borrowed read-only vectors on the command device.
Copy any values needed after return. Return the realized restored command.
The baseline request is reapplied even if exposure or consumption fails.
"""
function stream_pairwise!(consume!, expose!, apply!, baseline::AbstractVector{T},
        positive::AbstractMatrix{T}, negative::AbstractMatrix{T}; samples::Int) where {T<:AbstractFloat}
    Base.require_one_based_indexing(baseline, positive, negative)
    size(positive) == size(negative) && size(positive, 1) == length(baseline) ||
        throw(DimensionMismatchError("signed probe dimensions"))
    samples > 0 && !isempty(positive) && all(isfinite, baseline) &&
        all(isfinite, positive) && all(isfinite, negative) ||
        throw(InvalidConfiguration("invalid probe stream"))
    return _acquire_pairs!(consume!, expose!, apply!, baseline, positive, negative,
        similar(baseline), similar(baseline), similar(baseline), similar(baseline),
        similar(baseline, samples), similar(baseline, samples))
end

function _acquire_pairs!(consume!, expose!, apply!, baseline, positive, negative,
        base, restored, positive_command, negative_command, positive_intensity, negative_intensity)
    # Applying a probe can change a caller-supplied live command buffer.
    operating = copy(baseline)
    request = similar(operating)
    try
        _apply_probe!(base, apply!, copyto!(request, operating))
        for j in axes(positive, 2)
            for (increment, command, measurement) in (
                    (positive, positive_command, positive_intensity),
                    (negative, negative_command, negative_intensity))
                @views request .= operating .+ increment[:, j]
                _apply_probe!(_probe_slot(command, j), apply!, request)
                column = _probe_slot(measurement, j)
                fill!(column, eltype(column)(NaN))
                expose!(column)
                all(isfinite, column) ||
                    throw(InvalidConfiguration("incomplete or nonfinite probe exposure"))
            end
            consume!(j, base, _probe_slot(positive_command, j), _probe_slot(negative_command, j),
                _probe_slot(positive_intensity, j), _probe_slot(negative_intensity, j))
        end
    finally
        _apply_probe!(restored, apply!, copyto!(request, operating))
    end
    return restored
end
