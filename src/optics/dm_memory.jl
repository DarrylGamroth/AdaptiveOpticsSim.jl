# The sampled drive and the light path can be Float32. Keep slow memories
# in Float64 even when a single tick is far shorter than their time scale.
struct _CreepMode
    rate::Float64
    fraction::FixedSizeVectorDefault{Float64}
end

struct _ThermalMode
    rate::Float64
    weights::FixedSizeVectorDefault{Float64}
    opd::FixedSizeMatrixDefault{Float64}
end

struct _MirrorMemory{C,H}
    creep::C
    thermal::H
    strokes::FixedSizeMatrixDefault{Float64}
    power::FixedSizeVectorDefault{Float64}
end

_dm_terms(term::NamedTuple) = (term,)
_dm_terms(terms::Tuple) = terms

function _relaxation_rate(dt, time_constant_s::Real)
    tau = Float64(time_constant_s)
    _positive_response_parameter(time_constant_s) && _positive_response_parameter(tau) ||
        throw(InvalidConfiguration("expected a positive finite time constant in seconds"))
    rate = -expm1(-dt/tau)
    rate > 0 || throw(InvalidConfiguration("unrepresentable DM relaxation rate"))
    return rate
end

function _response_parameters(v::AbstractVector{<:Real}, n)
    Base.require_one_based_indexing(v)
    execution_style(v) isa ScalarCPUStyle ||
        throw(UnsupportedAlgorithm("expected CPU response parameters"))
    length(v) == n || throw(DimensionMismatchError("expected one parameter per actuator"))
    return Vector{Float64}(v)
end

function _creep_mode(spec, dt, n)
    (; time_constant_s, fraction) = spec
    values = fraction isa Real ? fill(Float64(fraction), n) : _response_parameters(fraction, n)
    all(isfinite, values) || throw(InvalidConfiguration("nonfinite creep fraction"))
    return _CreepMode(_relaxation_rate(dt, time_constant_s), FixedSizeVectorDefault(values))
end

function _thermal_mode(spec, dt, n, dims)
    (; time_constant_s, power_weights, opd_per_power) = spec
    weights = _response_parameters(power_weights, n)
    all(>=(0), weights) && 0 < sum(weights) < Inf ||
        throw(InvalidConfiguration("expected nonnegative power weights with finite positive sum"))
    opd_per_power isa AbstractMatrix{<:Real} && size(opd_per_power) == dims ||
        throw(DimensionMismatchError("thermal OPD pattern must match the mirror surface"))
    Base.require_one_based_indexing(opd_per_power)
    execution_style(opd_per_power) isa ScalarCPUStyle ||
        throw(UnsupportedAlgorithm("expected a CPU thermal pattern"))
    pattern = Matrix{Float64}(opd_per_power)
    all(isfinite, pattern) || throw(InvalidConfiguration("nonfinite thermal OPD pattern"))
    return _ThermalMode(_relaxation_rate(dt, time_constant_s),
        FixedSizeVectorDefault(weights), FixedSizeMatrixDefault(pattern))
end

_prepare_dm_memory(::Tuple{}, ::Tuple{}, dt, n, dims) = nothing
function _prepare_dm_memory(creep, thermal, dt, n, dims)
    modes = map(spec -> _creep_mode(spec, dt, n), _dm_terms(creep))
    heat = map(spec -> _thermal_mode(spec, dt, n, dims), _dm_terms(thermal))
    return _MirrorMemory(modes, heat, FixedSizeMatrixDefault(zeros(n, length(modes))),
        FixedSizeVectorDefault(zeros(length(heat))))
end

@inline function _relax(x, target, rate)
    # A fully decayed history must not lose a small new target to cancellation.
    return rate == 1 ? target : muladd(rate, target - x, x)
end

_advance_memory!(::Nothing, drive, target, equilibrate) = nothing
function _advance_memory!(memory::_MirrorMemory, drive, target, equilibrate)
    for (k, mode) in pairs(memory.creep)
        rate = equilibrate ? 1.0 : mode.rate
        for i in eachindex(target)
            asymptote = mode.fraction[i] * target[i]
            memory.strokes[i, k] = _relax(memory.strokes[i, k], asymptote, rate)
        end
    end
    for (k, mode) in pairs(memory.thermal)
        input = 0.0
        for i in eachindex(drive)
            input += mode.weights[i] * abs2(Float64(drive[i]))
        end
        rate = equilibrate ? 1.0 : mode.rate
        memory.power[k] = _relax(memory.power[k], input, rate)
    end
    return nothing
end

_realize_stroke!(dest, ::Nothing, position) = copyto!(dest, position)
function _realize_stroke!(dest, memory::_MirrorMemory, position)
    for i in eachindex(dest, position)
        value = Float64(position[i])
        for k in axes(memory.strokes, 2)
            value += memory.strokes[i, k]
        end
        dest[i] = value
    end
    return dest
end

_add_thermal!(opd, ::Nothing) = opd
function _add_thermal!(opd, memory::_MirrorMemory)
    for (k, mode) in pairs(memory.thermal)
        amount = memory.power[k]
        for i in eachindex(opd, mode.opd)
            opd[i] = muladd(amount, mode.opd[i], Float64(opd[i]))
        end
    end
    return opd
end
