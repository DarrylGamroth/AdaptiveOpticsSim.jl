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
    # Applying a probe can change a caller-supplied live command buffer.
    operating = copy(baseline)
    request = similar(operating)
    try
        _apply_probe!(result.baseline, apply!, copyto!(request, operating))
        for j in 1:n
            for (increment, command, measurement) in (
                    (positive, result.positive_command, result.positive_intensity),
                    (negative, result.negative_command, result.negative_intensity))
                @views request .= operating .+ increment[:, j]
                _apply_probe!(view(command, :, j), apply!, request)
                column = view(measurement, :, j)
                fill!(column, T(NaN))
                expose!(column)
                all(isfinite, column) ||
                    throw(InvalidConfiguration("incomplete or nonfinite probe exposure"))
            end
        end
    finally
        _apply_probe!(result.restored_command, apply!, copyto!(request, operating))
    end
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
