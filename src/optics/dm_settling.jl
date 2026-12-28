# Modes are directions in static influence-coefficient space. Keep this
# factorization thin so no actuator-by-actuator transition matrix is needed.
struct _SpatialMechanics{T,M}
    shapes::FixedSizeMatrixDefault{Float64}
    plans::FixedSizeVectorDefault{SecondOrderResponsePlan{Float64}}
    position::FixedSizeVectorDefault{Float64}
    velocity::FixedSizeVectorDefault{Float64}
    residual::FixedSizeVectorDefault{Float64}
    complement::M
    input::FixedSizeVectorDefault{T}
    output::FixedSizeVectorDefault{T}
end

function _settling_shape!(shapes, k, shape)
    shape isa AbstractVector{<:Real} && !(eltype(shape) <: Bool) ||
        throw(InvalidConfiguration("expected a real vector for each settling mode"))
    v = _response_parameters(shape, size(shapes, 1))
    scale = norm(v)
    isfinite(scale) && scale > 0 ||
        throw(InvalidConfiguration("settling modes must have finite, nonzero norm"))
    v ./= scale
    # Remove small calibration roundoff only. An oblique basis requires
    # a separate measurement of the analysis operator.
    for j in 1:(k-1)
        u = view(shapes, :, j)
        overlap = dot(u, v)
        abs(overlap) <= 1e-6 ||
            throw(InvalidConfiguration("settling mode shapes must be mutually orthogonal"))
        v .-= overlap .* u
    end
    shapes[:, k] .= v ./ norm(v)
    return nothing
end

function _prepare_settling(target, dt, frequency, damping, specs, gas, geometry)
    modes = _dm_terms(specs)
    if !isnothing(frequency) || !isnothing(damping) || !isnothing(geometry) || isempty(modes)
        damping = _loaded_damping(frequency, damping, gas, geometry)
    end
    isempty(modes) && return _prepare_mechanics(target, dt, frequency, damping)
    n, m = length(target), length(modes)
    m <= n || throw(InvalidConfiguration("too many independent settling modes"))
    shapes = Matrix{Float64}(undef, n, m)
    plans = Vector{SecondOrderResponsePlan{Float64}}(undef, m)
    for (k, mode) in enumerate(modes)
        fields = (:shape, :natural_frequency_hz, :damping_ratio)
        mode isa NamedTuple && all(f -> haskey(mode, f), fields) &&
            all(f -> f in fields || f === :gas_geometry, keys(mode)) &&
            mode.natural_frequency_hz isa Real && mode.damping_ratio isa Real ||
            throw(InvalidConfiguration("expected shape, natural_frequency_hz and damping_ratio"))
        _settling_shape!(shapes, k, mode.shape)
        ratio = _loaded_damping(mode.natural_frequency_hz, mode.damping_ratio, gas,
            get(mode, :gas_geometry, nothing))
        plans[k] = SecondOrderResponsePlan(; natural_frequency_hz=mode.natural_frequency_hz,
            damping_ratio=ratio, sample_period_s=dt, T=Float64)
    end
    residual = FixedSizeVectorDefault(zeros(n))
    complement = _prepare_mechanics(residual, dt, frequency, damping)
    return _SpatialMechanics(FixedSizeMatrixDefault(shapes), FixedSizeVectorDefault(plans),
        FixedSizeVectorDefault(zeros(m)), FixedSizeVectorDefault(zeros(m)), residual,
        complement, target, FixedSizeVectorDefault(zeros(eltype(target), n)))
end

_reset_mechanics!(::Nothing, input) = nothing
function _reset_mechanics!(r::PreparedSecondOrderResponse, input)
    reset_response!(r)
    copyto!(r.state.position, input)
    copyto!(r.output, input)
    return nothing
end

function _project_settling!(r, initialize)
    copyto!(r.residual, r.input)
    for k in eachindex(r.plans)
        amplitude = 0.0
        for i in eachindex(r.input)
            amplitude += r.shapes[i, k] * r.input[i]
        end
        for i in eachindex(r.residual)
            r.residual[i] -= amplitude * r.shapes[i, k]
        end
        if initialize
            r.position[k] = amplitude
            r.velocity[k] = 0
        else
            r.position[k], r.velocity[k] = _response_step(r.position[k],
                r.velocity[k], amplitude, r.plans[k].coefficients)
        end
    end
    return nothing
end

function _reset_mechanics!(r::_SpatialMechanics, input)
    _project_settling!(r, true)
    _reset_mechanics!(r.complement, r.residual)
    copyto!(r.output, input)
    return nothing
end

function advance_response!(r::_SpatialMechanics)
    _project_settling!(r, false)
    isnothing(r.complement) || advance_response!(r.complement)
    rest = isnothing(r.complement) ? r.residual : r.complement.output
    for i in eachindex(r.output)
        value = rest[i]
        for k in eachindex(r.position)
            value += r.shapes[i, k] * r.position[k]
        end
        r.output[i] = value
    end
    return r.output
end
